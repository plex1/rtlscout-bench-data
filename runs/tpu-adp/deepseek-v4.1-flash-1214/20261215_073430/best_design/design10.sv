// Variant 10: carry-save accumulator, behavioral signed multiply,
// per-row minimal widths, gated constant, no enable on accumulator regs.
module csa3 #(parameter W = 19) (
   input  [W-1:0] x,
   input  [W-1:0] y,
   input  [W-1:0] z,
   output [W-1:0] s,
   output [W-1:0] c
);
   wire [W-1:0] maj = (x & y) | (x & z) | (y & z);
   assign s = x ^ y ^ z;
   assign c = {maj[W-2:0], 1'b0};
endmodule

module wallace #(parameter W = 19, parameter NIN = 10) (
   input  [NIN*W-1:0] ops,
   output [W-1:0]     s,
   output [W-1:0]     c
);
   localparam NG   = NIN / 3;
   localparam NR   = NIN - 3*NG;
   localparam NOUT = 2*NG + NR;
   genvar g, r;
   generate
      if (NIN <= 2) begin : g_leaf
         if (NIN == 2) begin : g_two
            assign s = ops[0 +: W];
            assign c = ops[W +: W];
         end
         else begin : g_one
            assign s = ops[0 +: W];
            assign c = {W{1'b0}};
         end
      end
      else begin : g_step
         wire [NOUT*W-1:0] nxt;
         for (g = 0; g < NG; g = g + 1) begin : g_csa
            csa3 #(.W(W)) u_csa
              (.x(ops[(3*g+0)*W +: W]),
               .y(ops[(3*g+1)*W +: W]),
               .z(ops[(3*g+2)*W +: W]),
               .s(nxt[(2*g+0)*W +: W]),
               .c(nxt[(2*g+1)*W +: W]));
         end
         for (r = 0; r < NR; r = r + 1) begin : g_pass
            assign nxt[(2*NG+r)*W +: W] = ops[(3*NG+r)*W +: W];
         end
         wallace #(.W(W), .NIN(NOUT)) u_next (.ops(nxt), .s(s), .c(c));
      end
   endgenerate
endmodule

module pfx_add #(parameter W = 19) (
   input  [W-1:0] a,
   input  [W-1:0] b,
   output [W-1:0] s
);
   localparam M = $clog2(W);
   wire [W-1:0] pt = a ^ b;
   wire [(M+1)*W-1:0] G, P;
   assign G[W-1:0] = a & b;
   assign P[W-1:0] = a | b;
   genvar l, i;
   generate
      for (l = 1; l <= M; l = l + 1) begin : g_lvl
         for (i = 0; i < W; i = i + 1) begin : g_bit
            localparam integer half = 1 << (l-1);
            localparam integer blk  = 1 << l;
            if ((i % blk) < half) begin : g_pass
               assign G[l*W + i] = G[(l-1)*W + i];
               assign P[l*W + i] = P[(l-1)*W + i];
            end
            else begin : g_comb
               localparam integer jj = (i/blk)*blk + half - 1;
               assign G[l*W + i] = G[(l-1)*W + i] | (P[(l-1)*W + i] & G[(l-1)*W + jj]);
               assign P[l*W + i] = P[(l-1)*W + i] & P[(l-1)*W + jj];
            end
         end
      end
   endgenerate
   wire [W-1:0] go = G[M*W +: W];
   assign s = pt ^ {go[W-2:0], 1'b0};
endmodule

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input clk,
    input rst,
    input w_valid,
    input [N*DW-1:0] w_data,
    input a_valid,
    input [N*DW-1:0] a_data,
    output c_valid,
    output [N*ACCW-1:0] c_data
    );

   localparam LAT = 2*N - 1;
   localparam OW  = 19;
   localparam EW  = ACCW - OW;

   wire ld = w_valid;
   wire en = ~w_valid;

   wire [N*DW-1:0] wq [0:N-1];
   genvar i, j, k;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_wcol
         reg [N*DW-1:0] q;
         always @(posedge clk) begin
            if (ld) q <= {q[(N-1)*DW-1:0], w_data[j*DW +: DW]};
         end
         assign wq[j] = q;
      end
   endgenerate

   wire [N*DW-1:0] ah [0:N-1];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_arow
         localparam L = i + N;
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         reg  [(L-1)*DW-1:0] qr;
         always @(posedge clk) begin
            if (en) qr <= {qr[(L-2)*DW-1:0], din};
         end
         wire [L*DW-1:0] q = {qr, din};
         for (j = 0; j < N; j = j + 1) begin : g_tap
            assign ah[i][j*DW +: DW] = q[(i+j)*DW +: DW];
         end
      end
   endgenerate

   function automatic integer rw(input integer row);
      begin
         if (row == 0) rw = 16;
         else if (row <= 2) rw = 17;
         else if (row <= 6) rw = 18;
         else rw = 19;
      end
   endfunction

   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         localparam D = N - 1 - j;
         wire [OW-1:0] sr [0:N-1];
         wire [OW-1:0] cr [0:N-1];
         for (i = 0; i < N; i = i + 1) begin : g_pe
            localparam W  = rw(i);
            localparam WP = (i == 0) ? 0 : rw(i-1);
            wire signed [DW-1:0] av = ah[i][j*DW +: DW] & {DW{en}};
            wire signed [DW-1:0] wv = wq[j][i*DW +: DW];
            wire signed [2*DW-1:0] prod = av * wv;
            wire [W-1:0] prodx = {{(W-2*DW){prod[2*DW-1]}}, prod};
            wire [W-1:0] ns, nc;
            if (i == 0) begin : g_row0
               // row 0: value = prodx (no accumulator input)
               assign ns = prodx;
               assign nc = {W{1'b0}};
            end
            else begin : g_rown
               wire [W-1:0] sin = {{(W-WP){sr[i-1][WP-1]}}, sr[i-1][WP-1:0]};
               wire [W-1:0] cin = {{(W-WP){cr[i-1][WP-1]}}, cr[i-1][WP-1:0]};
               wire [3*W-1:0] ops;
               assign ops[0 +: W] = prodx;
               assign ops[W +: W] = sin;
               assign ops[2*W +: W] = cin;
               csa3 #(.W(W)) u_csa (.x(ops[0 +: W]), .y(ops[W +: W]),
                                    .z(ops[2*W +: W]), .s(ns), .c(nc));
            end
            reg [W-1:0] sreg;
            reg [W-2:0] creg;
            always @(posedge clk) begin
               sreg <= ns;
               creg <= nc[W-1:1];
            end
            assign sr[i] = {{(OW-W){sreg[W-1]}}, sreg};
            assign cr[i] = {{(OW-(W-1)){creg[W-2]}}, creg, 1'b0};
         end

         wire [OW-1:0] sum;
         pfx_add #(.W(OW)) u_add (.a(sr[N-1]), .b(cr[N-1]), .s(sum));

         if (D == 0) begin : g_nod
            assign c_data[j*ACCW +: ACCW] = {{EW{sum[OW-1]}}, sum};
         end
         else begin : g_deskew
            wire [OW-1:0] dq [0:D];
            assign dq[0] = sum;
            for (k = 0; k < D; k = k + 1) begin : g_stage
               reg [OW-1:0] r;
               always @(posedge clk) begin
                  if (en) r <= dq[k];
               end
               assign dq[k+1] = r;
            end
            assign c_data[j*ACCW +: ACCW] = {{EW{dq[D][OW-1]}}, dq[D]};
         end
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
