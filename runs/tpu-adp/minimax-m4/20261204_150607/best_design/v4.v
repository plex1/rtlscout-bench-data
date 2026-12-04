//#############################################################################
// V4: carry-save systolic array, single-stage PE, hand-built optimal compressor
// tree (8 XOR2 levels instead of Yosys's default 10).
//
//   10 rows (8 Baugh-Wooley pp rows + carry-save partial sum pair)
//     -> 2 x 4:2 compressor   (3 XOR2)
//     -> 2 x full adder       (2 XOR2)
//     -> 1 x 4:2 compressor   (3 XOR2)  = 8 XOR2 levels
//
//  * 19-bit partial sums (max |sum| = 8*128*128 = 2^17 needs 19 signed bits).
//  * Datapath registers carry no reset; only the weights and the valid pipe do.
//  * Final CPA outside the array: registered for columns 0..6, combinational
//    into the output port for column 7.
//#############################################################################

module tpu_fa #(parameter W = 19)
   (input [W-1:0] x, input [W-1:0] y, input [W-1:0] z,
    output [W-1:0] s, output [W-1:0] c);
   assign s = x ^ y ^ z;
   assign c = {(x[W-2:0] & y[W-2:0]) | (x[W-2:0] & z[W-2:0]) | (y[W-2:0] & z[W-2:0]), 1'b0};
endmodule

// 4:2 compressor: x1+x2+x3+x4+cin = sum + 2*(carry+cout), cout independent of cin
module tpu_42 #(parameter W = 19)
   (input [W-1:0] x1, input [W-1:0] x2, input [W-1:0] x3, input [W-1:0] x4,
    output [W-1:0] sum, output [W-1:0] carry, output [W-1:0] cout);
   wire [W-1:0] s1 = x1 ^ x2 ^ x3;
   wire [W-1:0] m1 = (x1 & x2) | (x1 & x3) | (x2 & x3);
   wire [W-1:0] co = {m1[W-2:0], 1'b0};              // cout: maj(x1,x2,x3)
   wire [W-1:0] ci = co;                            // cin from previous column
   assign sum   = s1 ^ x4 ^ ci;
   assign carry = {(s1[W-2:0] & x4[W-2:0]) | (s1[W-2:0] & ci[W-2:0]) | (x4[W-2:0] & ci[W-2:0]), 1'b0};
   assign cout  = co;
endmodule

module tpu_pe
  #(parameter DW = 8, parameter W = 19)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [DW-1:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [W-1:0]	  s_north,
    input [W-1:0]	  c_north,
    output [DW-1:0]	  w_south,
    output [DW-1:0]	  a_east,
    output [W-1:0]	  s_south,
    output [W-1:0]	  c_south
    );

   reg [DW-1:0] w;
   assign w_south = w;
   always @(posedge clk) begin
      if (rst)         w <= {DW{1'b0}};
      else if (ld)     w <= w_north;
   end

   reg [DW-1:0] a_r;
   assign a_east = a_r;
   always @(posedge clk) if (en) a_r <= a_west;

   // Baugh-Wooley partial products
   wire [DW-1:0] pp [0:DW-1];
   genvar gi, gj;
   generate
      for (gi = 0; gi < DW; gi = gi + 1) begin : g_pp
         for (gj = 0; gj < DW; gj = gj + 1) begin : g_b
            if ((gi == DW-1) ^ (gj == DW-1))
              assign pp[gi][gj] = ~(a_west[gi] & w[gj]);
            else
              assign pp[gi][gj] = a_west[gi] & w[gj];
         end
      end
   endgenerate

   // aligned rows; the correction constant 2^8+2^15+2^16+2^17+2^18 is folded in
   wire [W-1:0] r0 = {{(W-9){1'b0}}, 1'b1, pp[0]};
   wire [W-1:0] r1 = {{(W-10){1'b0}}, pp[1], 1'b0};
   wire [W-1:0] r2 = {{(W-11){1'b0}}, pp[2], 2'b0};
   wire [W-1:0] r3 = {{(W-12){1'b0}}, pp[3], 3'b0};
   wire [W-1:0] r4 = {{(W-13){1'b0}}, pp[4], 4'b0};
   wire [W-1:0] r5 = {{(W-14){1'b0}}, pp[5], 5'b0};
   wire [W-1:0] r6 = {{(W-15){1'b0}}, pp[6], 6'b0};
   wire [W-1:0] r7 = {{(W-15){1'b1}}, pp[7], 7'b0};

   wire [W-1:0] sa, ca, sb, cb, coa, cob;
   wire [W-1:0] sc, cc, sd, cd;
   wire [W-1:0] f0, f1, coe;

   tpu_42 #(W) u_a (.x1(r0), .x2(r1), .x3(r2), .x4(r3),
                    .sum(sa), .carry(ca), .cout(coa));
   tpu_42 #(W) u_b (.x1(r4), .x2(r5), .x3(r6), .x4(r7),
                    .sum(sb), .carry(cb), .cout(cob));
   tpu_fa #(W) u_c (.x(sa), .y(ca), .z(sb), .s(sc), .c(cc));
   tpu_fa #(W) u_d (.x(cb), .y(s_north), .z(c_north), .s(sd), .c(cd));
   tpu_42 #(W) u_e (.x1(sc), .x2(cc), .x3(sd), .x4(cd),
                    .sum(f0), .carry(f1), .cout(coe));

   reg [W-1:0] s_r, c_r;
   always @(posedge clk) if (en) begin
      s_r <= f0;
      c_r <= f1;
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
   wire [DW-1:0]   w_v [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign s_v[0][j] = {W{1'b0}};
         assign c_v[0][j] = {W{1'b0}};
         assign w_v[0][j] = w_top[j*DW +: DW];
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
