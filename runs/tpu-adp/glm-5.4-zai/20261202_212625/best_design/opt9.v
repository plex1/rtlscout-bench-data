// Weight-stationary systolic matmul tile (TPU MXU style) - v9.
//
// Two ideas vs. the reference:
//  1) Product retiming: each PE registers its own product and the accumulation
//     happens one row south, so the multiplier no longer feeds a wide adder.
//  2) The product is kept as two half-width chunks,
//         a*w = q0 + (q1 << 4),  q0 = a[3:0]*w (unsigned), q1 = a[7:4]*w (signed)
//     computed by two small multipliers in parallel (much shorter critical path
//     than one 8x8 array multiply), and folded into a carry-save accumulator.
// Partial sums stay in (sum, carry) redundant form; one 19-bit adder per column
// resolves the final result (max |sum of 8 products| = 2^17 -> 19 bits signed).
module csa
  #(parameter W = 19)
   (
    input  wire [W-1:0] a,
    input  wire [W-1:0] b,
    input  wire [W-1:0] c,
    output wire [W-1:0] s,
    output wire [W-1:0] co
    );
   assign s  = a ^ b ^ c;
   assign co = (a & b) | (a & c) | (b & c);
endmodule

// Sklansky parallel-prefix adder
module sky_add
  #(parameter W = 19)
   (
    input  wire [W-1:0] a,
    input  wire [W-1:0] b,
    output wire [W-1:0] s
    );

   localparam M = $clog2(W);

   wire [W-1:0] g = a & b;
   wire [W-1:0] p = a ^ b;

   wire [(M+1)*W-1:0] GT;
   wire [(M+1)*W-1:0] PT;

   assign GT[W-1:0] = g;
   assign PT[W-1:0] = p;

   genvar l, k, i;
   generate
      for (l = 1; l <= M; l = l + 1) begin : lv
         for (k = 0; k < (1 << (M-l)); k = k + 1) begin : gp
            for (i = 0; i < (1 << (l-1)); i = i + 1) begin : bt
               if (k*(1<<l) + i < W) begin : wh
                  assign GT[l*W + k*(1<<l) + i] = GT[(l-1)*W + k*(1<<l) + i];
                  assign PT[l*W + k*(1<<l) + i] = PT[(l-1)*W + k*(1<<l) + i];
               end
               if (k*(1<<l) + (1<<(l-1)) + i < W) begin : bk
                  assign GT[l*W + k*(1<<l) + (1<<(l-1)) + i] =
                    GT[(l-1)*W + k*(1<<l) + (1<<(l-1)) + i] |
                    (PT[(l-1)*W + k*(1<<l) + (1<<(l-1)) + i] &
                     GT[(l-1)*W + k*(1<<l) + (1<<(l-1)) - 1]);
                  assign PT[l*W + k*(1<<l) + (1<<(l-1)) + i] =
                    PT[(l-1)*W + k*(1<<l) + (1<<(l-1)) + i] &
                    PT[(l-1)*W + k*(1<<l) + (1<<(l-1)) - 1];
               end
            end
         end
      end
   endgenerate

   wire [W-1:0] GO = GT[M*W +: W];

   assign s = p ^ {GO[W-2:0], 1'b0};

endmodule

module tpu_pe
  #(parameter DW     = 8,
    parameter W      = 19,
    parameter MODE   = 2,   // 0 = row 0, 1 = row 1, 2 = accumulate
    parameter HAS_AE = 1)
   (
    input		    clk,
    input		    ld,
    input		    en,
    input [DW-1:0]	    w_north,
    input [DW-1:0]	    a_west,
    input [W-1:0]	    s_north,
    input [W-1:0]	    c_north,
    input [11:0]	    q0_north,
    input [11:0]	    q1_north,
    output [DW-1:0]	    w_south,
    output [DW-1:0]	    a_east,
    output [W-1:0]	    s_south,
    output [W-1:0]	    c_south,
    output reg [11:0]	    q0_south,
    output reg [11:0]	    q1_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   // two half-width multipliers, in parallel
   wire signed [12:0] q0f = $signed({1'b0, a_west[3:0]}) * $signed(w);
   wire signed [11:0] q1f = $signed(a_west[7:4]) * $signed(w);
   wire [11:0] q0 = q0f[11:0];
   wire [11:0] q1 = q1f;

   // sign extended, aligned chunk inputs from the row above
   wire [W-1:0] q0e = {{(W-12){q0_north[11]}}, q0_north};
   wire [W-1:0] q1e = {{(W-16){q1_north[11]}}, q1_north, 4'b0};

   generate
      if (MODE == 2) begin : g_add
         wire [W-1:0] s1  = s_north ^ c_north ^ q0e;
         wire [W-1:0] c1  = (s_north & c_north) | (s_north & q0e) | (c_north & q0e);
         wire [W-1:0] c1s = {c1[W-2:0], 1'b0};
         wire [W-1:0] s2  = s1 ^ c1s ^ q1e;
         wire [W-1:0] c2  = (s1 & c1s) | (s1 & q1e) | (c1s & q1e);
         reg [W-1:0] sr, cr;
         always @(posedge clk) begin
            if (en) begin
               sr <= s2;
               cr <= {c2[W-2:0], 1'b0};
            end
         end
         assign s_south = sr;
         assign c_south = cr;
      end
      else if (MODE == 1) begin : g_r1
         // accumulator still empty: carry-save form of one product
         wire [W-1:0] s1 = q0e ^ q1e;
         wire [W-1:0] c1 = q0e & q1e;
         reg [W-1:0] sr, cr;
         always @(posedge clk) begin
            if (en) begin
               sr <= s1;
               cr <= {c1[W-2:0], 1'b0};
            end
         end
         assign s_south = sr;
         assign c_south = cr;
      end
      else begin : g_r0
         assign s_south = {W{1'b0}};
         assign c_south = {W{1'b0}};
      end
   endgenerate

   generate
      if (HAS_AE) begin : g_ae
         reg [DW-1:0] ae;
         always @(posedge clk)
           if (en)
             ae <= a_west;
         assign a_east = ae;
      end
      else begin : g_nae
         assign a_east = {DW{1'b0}};
      end
   endgenerate

   always @(posedge clk) begin
      if (ld)
        w <= w_north;
      if (en) begin
         q0_south <= q0;
         q1_south <= q1;
      end
   end

endmodule

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter W  = 19)
   (
    input		    clk,
    input		    ld,
    input		    en,
    input [N*DW-1:0]	    w_top,
    input [N*DW-1:0]	    a_left,
    output [N*W-1:0]	    c_bot
    );

   wire [DW-1:0]    a_h  [0:N-1][0:N];
   wire [W-1:0]     s_v  [0:N][0:N-1];
   wire [W-1:0]     c_v  [0:N][0:N-1];
   wire [11:0]      q0_v [0:N][0:N-1];
   wire [11:0]      q1_v [0:N][0:N-1];
   wire [DW-1:0]    w_v  [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign s_v[0][j]  = {W{1'b0}};
         assign c_v[0][j]  = {W{1'b0}};
         assign q0_v[0][j] = 12'd0;
         assign q1_v[0][j] = 12'd0;
         assign w_v[0][j]  = w_top[j*DW +: DW];

         // column output: fold in the last row's registered product
         wire [W-1:0] q0e = {{(W-12){q0_v[N][j][11]}}, q0_v[N][j]};
         wire [W-1:0] q1e = {{(W-16){q1_v[N][j][11]}}, q1_v[N][j], 4'b0};
         wire [W-1:0] s1, c1, s2, c2;
         csa #(.W(W)) u_c1
           (.a(s_v[N][j]), .b(c_v[N][j]), .c(q0e), .s(s1), .co(c1));
         wire [W-1:0] c1s = {c1[W-2:0], 1'b0};
         csa #(.W(W)) u_c2
           (.a(s1), .b(c1s), .c(q1e), .s(s2), .co(c2));
         wire [W-1:0] sum;
         sky_add #(.W(W)) u_add
           (.a(s2), .b({c2[W-2:0], 1'b0}), .s(sum));
         assign c_bot[j*W +: W] = sum;
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe
              #(.DW(DW), .W(W),
                .MODE(i == 0 ? 0 : (i == 1 ? 1 : 2)),
                .HAS_AE(j != N-1))
              u_pe
              (.clk        (clk),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .s_north    (s_v[i][j]),
               .c_north    (c_v[i][j]),
               .q0_north   (q0_v[i][j]),
               .q1_north   (q1_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .s_south    (s_v[i+1][j]),
               .c_south    (c_v[i+1][j]),
               .q0_south   (q0_v[i+1][j]),
               .q1_south   (q1_v[i+1][j]));
         end
      end
   endgenerate

endmodule

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input		    clk,
    input		    rst,
    input		    w_valid,
    input [N*DW-1:0]	    w_data,
    input		    a_valid,
    input [N*DW-1:0]	    a_data,
    output		    c_valid,
    output [N*ACCW-1:0]    c_data
    );

   localparam LAT  = 2*N - 1;
   localparam W    = 19;
   localparam EXT  = ACCW - W;

   wire	ld = w_valid;
   wire	en = ~w_valid;

   // input skew
   wire [N*DW-1:0] a_left;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_data[i*DW +: DW] & {DW{a_valid}};
         if (i == 0) begin : g_skew0
            assign a_left[i*DW +: DW] = din;
         end
         else begin : g_skewn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1)
                    sr[k] <= sr[k-1];
               end
            end
            assign a_left[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   wire [N*W-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .W(W)) u_array
     (.clk(clk), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .c_bot(c_bot));

   // output de-skew
   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [W-1:0] cin = c_bot[j*W +: W];
         if (D == 0) begin : g_deskew0
            assign c_data[j*ACCW +: ACCW] = {{EXT{cin[W-1]}}, cin};
         end
         else begin : g_deskewn
            reg [W-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] = {{EXT{dr[D-1][W-1]}}, dr[D-1]};
         end
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)
        vpipe <= {LAT{1'b0}};
      else if (en)
        vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
