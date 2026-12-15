// Variant 7: carry-save accumulator, width 19 everywhere, no enable mux on
// accumulator registers (a-input gated with en so the tree re-reduces and
// preserves the value during weight load), carry-vector LSB dropped,
// parameterized greedy 3:2 reduction tree.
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

// Baugh-Wooley partial products (signed 8x8 -> value mod 2^W)
module bw_pp #(parameter W = 19) (
   input  [7:0]     av,
   input  [7:0]     wv,
   output [8*W-1:0] pp
);
   genvar gi, gb;
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_row
         wire [W-1:0] row;
         for (gb = 0; gb < W; gb = gb + 1) begin : g_bit
            if (gi < 7) begin
               if ((gb >= gi) && (gb <= gi + 6)) begin : g_a
                  assign row[gb] = av[gi] & wv[gb - gi];
               end
               else if (gb == gi + 7) begin : g_c
                  assign row[gb] = ~(av[gi] & wv[7]);
               end
               else begin : g_z
                  assign row[gb] = 1'b0;
               end
            end
            else begin
               if ((gb >= 7) && (gb <= 13)) begin : g_a
                  assign row[gb] = ~(av[7] & wv[gb - 7]);
               end
               else if (gb == 14) begin : g_t
                  assign row[gb] = av[7] & wv[7];
               end
               else begin : g_z
                  assign row[gb] = 1'b0;
               end
            end
         end
         // constant offset -2^15 + 2^8 folded into row 0: bits 8 and 15..W-1
         if (gi == 0) begin : g_const
            assign pp[0 +: 8]   = row[0 +: 8];
            assign pp[8]        = row[8] | 1'b1;
            if (W > 15) begin : g_mid
               assign pp[14:9]  = row[14:9];
               for (gb = 15; gb < W; gb = gb + 1) begin : g_hi
                  assign pp[gb] = row[gb] | 1'b1;
               end
            end
         end
         else begin : g_noconst
            assign pp[gi*W +: W] = row;
         end
      end
   endgenerate
endmodule

// Sklansky parallel-prefix adder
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
   localparam W   = 2*DW + 3;   // 19
   localparam EW  = ACCW - W;

   wire ld = w_valid;
   wire en = ~w_valid;

   // weight shift chains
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

   // activation skew + east pipeline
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

   // columns
   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         localparam D = N - 1 - j;
         wire [W-1:0] sr [0:N-1];
         wire [W-1:0] cr [0:N-1];
         for (i = 0; i < N; i = i + 1) begin : g_pe
            // gate activation with en: zero product during weight load so the
            // accumulator value is preserved without an enable mux
            wire [DW-1:0] avg = ah[i][j*DW +: DW] & {DW{en}};
            wire [8*W-1:0] pp;
            bw_pp #(.W(W)) u_pp (.av(avg), .wv(wq[j][i*DW +: DW]), .pp(pp));
            wire [W-1:0] ns, nc;
            if (i == 0) begin : g_row0
               wallace #(.W(W), .NIN(8)) u_w (.ops(pp), .s(ns), .c(nc));
            end
            else begin : g_rown
               wire [10*W-1:0] ops;
               assign ops[0 +: 8*W] = pp;
               assign ops[8*W +: W] = sr[i-1];
               assign ops[9*W +: W] = cr[i-1];
               wallace #(.W(W), .NIN(10)) u_w (.ops(ops), .s(ns), .c(nc));
            end
            reg [W-1:0] sreg;
            reg [W-2:0] creg;
            always @(posedge clk) begin
               sreg <= ns;
               creg <= nc[W-1:1];
            end
            assign sr[i] = sreg;
            assign cr[i] = {creg, 1'b0};
         end

         wire [W-1:0] sum;
         pfx_add #(.W(W)) u_add (.a(sr[N-1]), .b(cr[N-1]), .s(sum));

         if (D == 0) begin : g_nod
            assign c_data[j*ACCW +: ACCW] = {{EW{sum[W-1]}}, sum};
         end
         else begin : g_deskew
            wire [W-1:0] dq [0:D];
            assign dq[0] = sum;
            for (k = 0; k < D; k = k + 1) begin : g_stage
               reg [W-1:0] r;
               always @(posedge clk) begin
                  if (en) r <= dq[k];
               end
               assign dq[k+1] = r;
            end
            assign c_data[j*ACCW +: ACCW] = {{EW{dq[D][W-1]}}, dq[D]};
         end
      end
   endgenerate

   // valid pipeline
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
