//#############################################################################
// TPU: 18-bit modular internal accumulation with output range fixup.
//
// The exact sum of 8 signed 8x8 products lies in [-130048, +131072].  Modulo
// 2^18 the only ambiguous encoding is +131072 -> 18'h20000 (all other values
// map uniquely, and -131072 is unreachable).  The output stage detects this
// single code and emits the correct 19-bit-sign-extended value.
//#############################################################################

module tpu_pe
  #(parameter DW = 8,
    parameter ACCW = 18)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [11:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [ACCW-1:0]	  psum_s_north,
    input [ACCW-1:0]	  psum_c_north,
    output [11:0]	  w_south,
    output reg [DW-1:0]	  a_east,
    output reg [ACCW-1:0] psum_s_south,
    output reg [ACCW-1:0] psum_c_south
    );

   reg [11:0] bd;
   assign w_south = bd;

   wire [ACCW-1:0] brow [0:3];
   wire [3:0]      bneg;
   genvar g;
   generate
      for (g = 0; g < 4; g = g + 1) begin : g_booth
         wire neg = bd[3*g+2];
         wire two = bd[3*g+1];
         wire one = bd[3*g+0];
         wire [DW:0] mag = one ? {a_west[DW-1], a_west} :
                           two ? {a_west, 1'b0} : {(DW+1){1'b0}};
         wire [DW:0] low = neg ? ~mag : mag;
         wire s = low[DW];
         assign brow[g] = ({9'b0, low} << (2*g)) |
                          ({17'b0, ~s} << (2*g+9));
         assign bneg[g] = neg;
      end
   endgenerate

   wire [ACCW-1:0] corr = {{(ACCW-7){1'b0}},
                           bneg[3], 1'b0, bneg[2], 1'b0, bneg[1], 1'b0, bneg[0]};

   function [ACCW-1:0] maj3;
      input [ACCW-1:0] x, y, z;
      begin maj3 = (x & y) | (x & z) | (y & z); end
   endfunction

   wire [ACCW-1:0] m1 = maj3(brow[0], brow[1], brow[2]);
   wire [ACCW-1:0] s1 = brow[0] ^ brow[1] ^ brow[2];
   wire [ACCW-1:0] c1 = {m1[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m2 = maj3(brow[3], psum_s_north, psum_c_north);
   wire [ACCW-1:0] s2 = brow[3] ^ psum_s_north ^ psum_c_north;
   wire [ACCW-1:0] c2 = {m2[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m3 = maj3(s1, c1, s2);
   wire [ACCW-1:0] s3 = s1 ^ c1 ^ s2;
   wire [ACCW-1:0] c3 = {m3[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m4 = maj3(s3, c3, c2);
   wire [ACCW-1:0] s4 = s3 ^ c3 ^ c2;
   wire [ACCW-1:0] c4 = {m4[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m5 = maj3(s4, c4, corr);
   wire [ACCW-1:0] s5 = s4 ^ c4 ^ corr;
   wire [ACCW-1:0] c5 = {m5[ACCW-2:0], 1'b0};

   always @(posedge clk) begin
      if (ld)
        bd <= w_north;
   end

   always @(posedge clk) begin
      if (en) begin
         a_east      <= a_west;
         psum_s_south <= s5;
         psum_c_south <= c5;
      end
   end

endmodule

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 18)
   (
    input		clk,
    input		rst,
    input		ld,
    input		en,
    input [N*DW-1:0]	w_top,
    input [N*DW-1:0]	a_left,
    output [N*ACCW-1:0]	c_bot
    );

   wire [DW-1:0]   a_h    [0:N-1][0:N];
   wire [ACCW-1:0] psum_s [0:N][0:N-1];
   wire [ACCW-1:0] psum_c [0:N][0:N-1];
   wire [11:0]     w_v    [0:N][0:N-1];

   genvar		   i, j, g;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         for (g = 0; g < 4; g = g + 1) begin : g_dec
            wire [DW-1:0] wj = w_top[j*DW +: DW];
            wire b2 = wj[2*g+1];
            wire b1 = wj[2*g];
            wire b0 = (g == 0) ? 1'b0 : wj[2*g-1];
            assign w_v[0][j][3*g+0] = b1 ^ b0;
            assign w_v[0][j][3*g+1] = ~(b1 ^ b0) & (b2 ^ b1);
            assign w_v[0][j][3*g+2] = b2 & ~(b1 & b0);
         end
         assign psum_s[0][j] = 18'h2B000;
         assign psum_c[0][j] = {ACCW{1'b0}};
         assign c_bot[j*ACCW +: ACCW] = psum_s[N][j] + psum_c[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .ACCW(ACCW)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .psum_s_north (psum_s[i][j]),
               .psum_c_north (psum_c[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .psum_s_south (psum_s[i+1][j]),
               .psum_c_south (psum_c[i+1][j]));
         end
      end
   endgenerate

endmodule

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32,
    parameter ACCW_I = 18)
   (
    input		clk,
    input		rst,
    input		w_valid,
    input [N*DW-1:0]	w_data,
    input		a_valid,
    input [N*DW-1:0]	a_data,
    output		c_valid,
    output [N*ACCW-1:0]	c_data
    );

   localparam LAT = 2*N - 1;

   wire	      ld = w_valid;
   wire	      en = ~w_valid;

   wire [N*DW-1:0] a_left;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din =
		       a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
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

   wire [N*ACCW_I-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .ACCW(ACCW_I)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .c_bot(c_bot));

   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [ACCW_I-1:0] cin = c_bot[j*ACCW_I +: ACCW_I];
         wire [ACCW_I-1:0] cout;
         if (D == 0) begin : g_deskew0
            assign cout = cin;
         end
         else begin : g_deskewn
            reg [ACCW_I-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign cout = dr[D-1];
         end
         // +131072 encodes as 18'h20000; all other 18-bit codes map
         // uniquely.  Suppress sign extension only for that one code.
         wire low_nz = |cout[ACCW_I-2:0];
         assign c_data[j*ACCW +: ACCW] =
                {{(ACCW-ACCW_I){cout[ACCW_I-1] & low_nz}}, cout};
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
