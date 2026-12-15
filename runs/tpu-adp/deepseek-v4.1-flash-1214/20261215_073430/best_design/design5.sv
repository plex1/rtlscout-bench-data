// Variant 5: carry-save accumulator (CSA) per PE + Baugh-Wooley partial
// product tree + Sklansky prefix adder at the column bottom.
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

module pe_csa #(parameter W = 19) (
   input          clk,
   input          en,
   input  [7:0]   av,
   input  [7:0]   wv,
   input  [W-1:0] s_in,
   input  [W-1:0] c_in,
   output [W-1:0] s_r,
   output [W-1:0] c_r
);
   // ---- Baugh-Wooley partial product rows (signed 8x8 -> value mod 2^W) ----
   wire [W-1:0] pp [0:7];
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
         assign pp[gi] = row;
      end
   endgenerate

   // constant offset: -2^15 + 2^8  (mod 2^W) -> bits 8 and 15..W-1
   wire [W-1:0] cmask;
   generate
      for (gb = 0; gb < W; gb = gb + 1) begin : g_cm
         if ((gb == 8) || (gb >= 15)) begin : g_one
            assign cmask[gb] = 1'b1;
         end
         else begin : g_zero
            assign cmask[gb] = 1'b0;
         end
      end
   endgenerate
   wire [W-1:0] p0 = pp[0] | cmask;

   // ---- 3:2 reduction tree: 10 operands -> 2 ----
   wire [W-1:0] a1s, a1c, b1s, b1c, c1s, c1c;
   wire [W-1:0] a2s, a2c, b2s, b2c;
   wire [W-1:0] a3s, a3c;
   wire [W-1:0] a4s, a4c;
   wire [W-1:0] sn, cn;

   csa3 #(.W(W)) u1 (.x(p0),    .y(pp[1]), .z(pp[2]), .s(a1s), .c(a1c));
   csa3 #(.W(W)) u2 (.x(pp[3]), .y(pp[4]), .z(pp[5]), .s(b1s), .c(b1c));
   csa3 #(.W(W)) u3 (.x(pp[6]), .y(pp[7]), .z(s_in),  .s(c1s), .c(c1c));
   csa3 #(.W(W)) u4 (.x(a1s),   .y(a1c),   .z(b1s),   .s(a2s), .c(a2c));
   csa3 #(.W(W)) u5 (.x(b1c),   .y(c1s),   .z(c1c),   .s(b2s), .c(b2c));
   csa3 #(.W(W)) u6 (.x(a2s),   .y(a2c),   .z(b2s),   .s(a3s), .c(a3c));
   csa3 #(.W(W)) u7 (.x(a3s),   .y(a3c),   .z(b2c),   .s(a4s), .c(a4c));
   csa3 #(.W(W)) u8 (.x(a4s),   .y(a4c),   .z(c_in),  .s(sn),  .c(cn));

   reg [W-1:0] sr, cr;
   always @(posedge clk) begin
      if (en) begin
         sr <= sn;
         cr <= cn;
      end
   end
   assign s_r = sr;
   assign c_r = cr;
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

   // columns: CSA accumulate + final prefix add + de-skew
   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         localparam D = N - 1 - j;
         wire [W-1:0] sr [0:N-1];
         wire [W-1:0] cr [0:N-1];
         for (i = 0; i < N; i = i + 1) begin : g_pe
            wire [W-1:0] sin, cin;
            if (i == 0) begin : g_z
               assign sin = {W{1'b0}};
               assign cin = {W{1'b0}};
            end
            else begin : g_c
               assign sin = sr[i-1];
               assign cin = cr[i-1];
            end
            pe_csa #(.W(W)) u_pe
              (.clk(clk), .en(en),
               .av(ah[i][j*DW +: DW]),
               .wv(wq[j][i*DW +: DW]),
               .s_in(sin), .c_in(cin),
               .s_r(sr[i]), .c_r(cr[i]));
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
