// Weight-stationary systolic matmul tile (TPU MXU style) - v14.
//
// Product retiming (as v8) but the 8x8 multiply is split into two parallel
// 4x8 multipliers whose 12-bit results are registered separately:
//    a*w = q0 + (q1 << 4),  q0 = a[3:0]*w (unsigned x signed, 12b)
//                          q1 = a[7:4]*w (signed x signed,   12b)
// The accumulate stage (one row south) is a 3-operand add implemented as a
// carry-save adder followed by ONE carry-propagate adder, so both per-cycle
// paths are short:
//    FF -> 4x8 multiply  -> FF        (multiply stage)
//    FF -> CSA -> 18b CPA -> FF       (accumulate stage)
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

module sky_add
  #(parameter W = 18)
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
    parameter AW     = 18,
    parameter MODE   = 2,   // 0 = row 0, 1 = row 1, 2 = accumulate
    parameter HAS_AE = 1)
   (
    input		    clk,
    input		    ld,
    input		    en,
    input [DW-1:0]	    w_north,
    input [DW-1:0]	    a_west,
    input [AW-1:0]	    acc_north,
    input [11:0]	    q0_north,
    input [11:0]	    q1_north,
    output [DW-1:0]	    w_south,
    output [DW-1:0]	    a_east,
    output [AW-1:0]	    acc_south,
    output reg [11:0]	    q0_south,
    output reg [11:0]	    q1_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   // two parallel 4x8 multipliers
   wire signed [11:0] q0 = $signed({1'b0, a_west[3:0]}) * $signed(w);
   wire signed [11:0] q1 = $signed(a_west[7:4]) * $signed(w);

   // aligned, sign-extended chunks from the row above
   wire [AW-1:0] q0e = {{(AW-12){q0_north[11]}}, q0_north};
   wire [AW-1:0] q1e = {{(AW-16){q1_north[11]}}, q1_north, 4'b0};

   generate
      if (MODE == 2) begin : g_add
         wire [AW-1:0] cs, cc;
         csa #(.W(AW)) u_csa (.a(acc_north), .b(q0e), .c(q1e), .s(cs), .co(cc));
         wire [AW-1:0] sum;
         sky_add #(.W(AW)) u_add (.a(cs), .b({cc[AW-2:0], 1'b0}), .s(sum));
         reg [AW-1:0] acc;
         always @(posedge clk)
           if (en)
             acc <= sum;
         assign acc_south = acc;
      end
      else if (MODE == 1) begin : g_r1
         // only one product so far: 16 bits are enough
         wire [15:0] pr = q0e[15:0] + q1e[15:0];
         reg [AW-1:0] acc;
         always @(posedge clk)
           if (en)
             acc <= {{(AW-16){pr[15]}}, pr};
         assign acc_south = acc;
      end
      else begin : g_r0
         assign acc_south = {AW{1'b0}};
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
    parameter AW = 18)
   (
    input		    clk,
    input		    ld,
    input		    en,
    input [N*DW-1:0]	    w_top,
    input [N*DW-1:0]	    a_left,
    output [N*19-1:0]	    c_bot
    );

   wire [DW-1:0]    a_h   [0:N-1][0:N];
   wire [AW-1:0]    acc_v [0:N][0:N-1];
   wire [11:0]      q0_v  [0:N][0:N-1];
   wire [11:0]      q1_v  [0:N][0:N-1];
   wire [DW-1:0]    w_v   [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign acc_v[0][j] = {AW{1'b0}};
         assign q0_v[0][j]  = 12'd0;
         assign q1_v[0][j]  = 12'd0;
         assign w_v[0][j]   = w_top[j*DW +: DW];

         // fold in the last row's registered product chunks
         wire [18:0] q0e9 = {{(19-12){q0_v[N][j][11]}}, q0_v[N][j]};
         wire [18:0] q1e9 = {{(19-16){q1_v[N][j][11]}}, q1_v[N][j], 4'b0};
         wire [18:0] cs, cc, sum9;
         csa #(.W(19)) u_csa
           (.a({acc_v[N][j][AW-1], acc_v[N][j]}), .b(q0e9), .c(q1e9),
            .s(cs), .co(cc));
         sky_add #(.W(19)) u_add (.a(cs), .b({cc[17:0], 1'b0}), .s(sum9));
         assign c_bot[j*19 +: 19] = sum9;
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe
              #(.DW(DW), .AW(AW),
                .MODE(i == 0 ? 0 : (i == 1 ? 1 : 2)),
                .HAS_AE(j != N-1))
              u_pe
              (.clk        (clk),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .acc_north  (acc_v[i][j]),
               .q0_north   (q0_v[i][j]),
               .q1_north   (q1_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .acc_south  (acc_v[i+1][j]),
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

   localparam LAT   = 2*N - 1;
   localparam EXT   = ACCW - 19;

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

   wire [N*19-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW)) u_array
     (.clk(clk), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .c_bot(c_bot));

   // output de-skew
   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [18:0] cin = c_bot[j*19 +: 19];
         if (D == 0) begin : g_deskew0
            assign c_data[j*ACCW +: ACCW] = {{EXT{cin[18]}}, cin};
         end
         else begin : g_deskewn
            reg [18:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] = {{EXT{dr[D-1][18]}}, dr[D-1]};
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
