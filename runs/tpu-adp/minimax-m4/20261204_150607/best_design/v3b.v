//#############################################################################
// V3b: carry-save systolic array with a stored radix-8 Booth encoded weight.
//
//  * The stationary weight is stored in Booth-radix-8 encoded form (11 bits),
//    so the encoder delay is off the critical path.  Each PE forms only 3
//    partial-product rows instead of 8 (Baugh-Wooley).
//  * 3 rows + correction bits + incoming carry-save pair -> max column height
//    6, compressed by a 6:2 compressor = 5 XOR2 delays (vs 10 in v2).
//  * Sign-extension constants are folded into a sparse correction row
//    (they depend on the sign of each Booth row value, i.e. m[msb]^neg).
//  * The final CPA sits outside the array (registered for columns 0..6,
//    combinational into the output port for column 7).
//#############################################################################

module tpu_enc (input [7:0] w, output [10:0] e);
   // d0 = -4w2 + 2w1 + w0
   wire m0 = ~w[1] & ~w[0];
   wire m1 = ~w[1] &  w[0];
   wire m2 =  w[1] & ~w[0];
   wire m3 =  w[1] &  w[0];
   wire one0  = m1 | m3;
   wire two0  = m2;
   wire four0 = w[2] & m0;
   wire neg0  = w[2];

   // d1 = -4w5 + 2w4 + w3 + w2 ; t = 2w4+w3+w2 in 0..4
   wire t0 = ~w[4] & ~w[3] & ~w[2];
   wire t1 = ~w[4] & (w[3] ^ w[2]);
   wire t2 = (w[4] & ~w[3] & ~w[2]) | (~w[4] & w[3] & w[2]);
   wire t3 =  w[4] & (w[3] ^ w[2]);
   wire t4 =  w[4] &  w[3] &  w[2];
   wire one1  = t1 | t3;
   wire two1  = (~w[5] & (t2 | t3)) | (w[5] & (t1 | t2));
   wire four1 = (~w[5] & t4) | (w[5] & t0);
   wire neg1  = w[5] & ~t4;

   // d2 = -2w7 + w6 + w5
   wire one2  = w[6] ^ w[5];
   wire two2  = (~w[7] & w[6] & w[5]) | (w[7] & ~w[6] & ~w[5]);
   wire neg2  = w[7] & ~(w[6] & w[5]);

   assign e = {neg2, two2, one2, neg1, four1, two1, one1, neg0, four0, two0, one0};
endmodule

// 6:2 column compressor: x1..x6 + cin -> s + 2*(cout + carry)
module tpu_c62 (input x1, input x2, input x3, input x4, input x5, input x6,
                input cin, output s, output carry, output cout);
   wire s1 = x1 ^ x2 ^ x3;
   wire c1 = (x1 & x2) | (x1 & x3) | (x2 & x3);
   wire s2 = x4 ^ x5 ^ x6;
   wire c2 = (x4 & x5) | (x4 & x6) | (x5 & x6);
   wire p  = s1 ^ c1;
   wire q  = s2 ^ c2;
   wire t  = p ^ q;
   wire u  = p ^ s2;
   assign s     = t ^ cin;
   assign cout  = (s1 & c1) | (s1 & s2) | (c1 & s2);
   assign carry = (c2 & cin) | (c2 & u) | (cin & u);
endmodule

module tpu_pe
  #(parameter DW = 8, parameter W = 19)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [10:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [W-1:0]	  s_north,
    input [W-1:0]	  c_north,
    output [10:0]	  w_south,
    output [DW-1:0]	  a_east,
    output [W-1:0]	  s_south,
    output [W-1:0]	  c_south
    );

   reg [10:0] w;
   assign w_south = w;
   always @(posedge clk) begin
      if (rst)         w <= 11'b0;
      else if (ld)     w <= w_north;
   end

   reg [DW-1:0] a_r;
   assign a_east = a_r;
   always @(posedge clk) if (en) a_r <= a_west;

   wire one0 = w[0], two0 = w[1], four0 = w[2], neg0 = w[3];
   wire one1 = w[4], two1 = w[5], four1 = w[6], neg1 = w[7];
   wire one2 = w[8], two2 = w[9], neg2 = w[10];

   wire [9:0] ae = {{2{a_r[7]}}, a_r};
   wire [9:0] a2 = {a_r[7], a_r, 1'b0};
   wire [9:0] a4 = {a_r[7], a_r[7], a_r, 2'b0};
   wire [8:0] ae9 = {a_r[7], a_r};
   wire [8:0] a2_9 = {a_r, 1'b0};

   wire [9:0] m0 = ({10{one0}} & ae) | ({10{two0}} & a2) | ({10{four0}} & a4);
   wire [9:0] m1 = ({10{one1}} & ae) | ({10{two1}} & a2) | ({10{four1}} & a4);
   wire [8:0] m2 = ({9{one2}} & ae9) | ({9{two2}} & a2_9);

   wire [10:0] x0 = {m0[9] ^ neg0, m0 ^ {10{neg0}}};
   wire [10:0] x1 = {m1[9] ^ neg1, m1 ^ {10{neg1}}};
   wire [9:0]  x2 = {m2[8] ^ neg2, m2 ^ {9{neg2}}};

   wire s0 = x0[10], s1 = x1[10], s2 = x2[9];
   wire s01 = s0 ^ s1;
   wire s12 = s01 ^ s2;

   // sparse correction row: +1 for each negated row + sign-extension constants
   wire [W-1:0] E;
   assign E = {s12, s12, s12, s01, s0, s0, s0, s0, 4'b0000, neg2, 2'b00, neg1, 2'b00, neg0};

   // column bit matrix
   wire [5:0] cb [0:W-1];
   assign cb[0]  = {1'b0, 1'b0, c_north[0], s_north[0], E[0],  x0[0]};
   assign cb[1]  = {1'b0, 1'b0, 1'b0,       c_north[1], s_north[1], x0[1]};
   assign cb[2]  = {1'b0, 1'b0, 1'b0,       c_north[2], s_north[2], x0[2]};
   assign cb[3]  = {1'b0, c_north[3], s_north[3], E[3],  x1[0], x0[3]};
   assign cb[4]  = {1'b0, 1'b0, c_north[4], s_north[4], x1[1], x0[4]};
   assign cb[5]  = {1'b0, 1'b0, c_north[5], s_north[5], x1[2], x0[5]};
   assign cb[6]  = {c_north[6], s_north[6], E[6],  x2[0], x1[3], x0[6]};
   assign cb[7]  = {1'b0, c_north[7], s_north[7], x2[1], x1[4], x0[7]};
   assign cb[8]  = {1'b0, c_north[8], s_north[8], x2[2], x1[5], x0[8]};
   assign cb[9]  = {1'b0, c_north[9], s_north[9], x2[3], x1[6], x0[9]};
   assign cb[10] = {1'b0, c_north[10], s_north[10], x2[4], x1[7], x0[10]};
   assign cb[11] = {1'b0, c_north[11], s_north[11], E[11], x2[5], x1[8]};
   assign cb[12] = {1'b0, c_north[12], s_north[12], E[12], x2[6], x1[9]};
   assign cb[13] = {1'b0, c_north[13], s_north[13], E[13], x2[7], x1[10]};
   assign cb[14] = {1'b0, 1'b0, c_north[14], s_north[14], E[14], x2[8]};
   assign cb[15] = {1'b0, 1'b0, c_north[15], s_north[15], E[15], x2[9]};
   assign cb[16] = {1'b0, 1'b0, 1'b0,       c_north[16], s_north[16], E[16]};
   assign cb[17] = {1'b0, 1'b0, 1'b0,       c_north[17], s_north[17], E[17]};
   assign cb[18] = {1'b0, 1'b0, 1'b0,       c_north[18], s_north[18], E[18]};

   wire [W-1:0] S, C;
   wire [W-1:0] crk;
   wire [W-1:0] cot;
   genvar k;
   generate
      for (k = 0; k < W; k = k + 1) begin : g_c
         tpu_c62 u_c
           (.x1(cb[k][0]), .x2(cb[k][1]), .x3(cb[k][2]),
            .x4(cb[k][3]), .x5(cb[k][4]), .x6(cb[k][5]),
            .cin(k == 0 ? 1'b0 : cot[k-1]),
            .s(S[k]), .carry(crk[k]), .cout(cot[k]));
      end
   endgenerate

   assign C = {crk[W-2:0], 1'b0};

   reg [W-1:0] s_r, c_r;
   always @(posedge clk) if (en) begin
      s_r <= S;
      c_r <= C;
   end
   assign s_south = s_r;
   assign c_south = c_r;
endmodule

module tpu_array
  #(parameter N = 8, parameter DW = 8, parameter W = 19)
   (
    input		clk,
    input		rst,
    input		ld,
    input		en,
    input [N*DW-1:0]	w_top,
    input [N*DW-1:0]	a_left,
    output [N*W-1:0]	s_bot,
    output [N*W-1:0]	c_bot
    );

   wire [DW-1:0]   a_h [0:N-1][0:N];
   wire [W-1:0]    s_v [0:N][0:N-1];
   wire [W-1:0]    c_v [0:N][0:N-1];
   wire [10:0]     w_v [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign s_v[0][j] = {W{1'b0}};
         assign c_v[0][j] = {W{1'b0}};
         tpu_enc u_enc (.w(w_top[j*DW +: DW]), .e(w_v[0][j]));
         assign s_bot[j*W +: W] = s_v[N][j];
         assign c_bot[j*W +: W] = c_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .W(W)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .s_north    (s_v[i][j]),
               .c_north    (c_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .s_south    (s_v[i+1][j]),
               .c_south    (c_v[i+1][j]));
         end
      end
   endgenerate
endmodule

module tpu
  #(parameter N = 8, parameter DW = 8, parameter W = 19, parameter OUTW = 32)
   (
    input		clk,
    input		rst,
    input		w_valid,
    input [N*DW-1:0]	w_data,
    input		a_valid,
    input [N*DW-1:0]	a_data,
    output		c_valid,
    output [N*OUTW-1:0]	c_data
    );

   localparam LAT = 2*N - 1;

   wire	      ld = w_valid;
   wire	      en = ~w_valid;

   wire [N*DW-1:0] a_left;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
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

   wire [N*W-1:0] s_bot, c_bot;
   tpu_array #(.N(N), .DW(DW), .W(W)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .s_bot(s_bot), .c_bot(c_bot));

   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 2 - j;
         wire [W-1:0] cin = s_bot[j*W +: W] + c_bot[j*W +: W];
         if (D < 0) begin : g_deskew0
            assign c_data[j*OUTW +: OUTW] = {{(OUTW-W){cin[W-1]}}, cin};
         end
         else begin : g_deskewn
            reg [W-1:0] dr [0:D];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k <= D; k = k + 1)
                     dr[k] <= dr[k-1];
               end
            end
            wire [W-1:0] q = dr[D];
            assign c_data[j*OUTW +: OUTW] = {{(OUTW-W){q[W-1]}}, q};
         end
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)       vpipe <= {LAT{1'b0}};
      else if (en)   vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
