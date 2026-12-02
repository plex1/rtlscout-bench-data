//#############################################################################
// TPU MXU, N=8, DW=8.
//
// Architecture (identical timing to reference):
//   * product-registered PE (mult isolated from psum adder)
//   * radix-4 Booth 8x8 multiplier with carry-save reduction
//   * tapered partial-sum widths: row i needs 16+clog2(i+1) bits
//   * bottom row forms its output combinationally (LAST)
//#############################################################################

module mul8x8_booth
   (
    input  [7:0]  a,
    input  [7:0]  b,
    output [15:0] p
    );

   wire [15:0] ae = {{8{a[7]}}, a};

   wire [2:0] code0 = {b[1], b[0], 1'b0};
   wire [2:0] code1 = {b[3], b[2], b[1]};
   wire [2:0] code2 = {b[5], b[4], b[3]};
   wire [2:0] code3 = {b[7], b[6], b[5]};

   wire neg0 = code0[2] & ~(code0[1] & code0[0]);
   wire neg1 = code1[2] & ~(code1[1] & code1[0]);
   wire neg2 = code2[2] & ~(code2[1] & code2[0]);
   wire neg3 = code3[2] & ~(code3[1] & code3[0]);

   wire two0 = (code0 == 3'b011) | (code0 == 3'b100);
   wire two1 = (code1 == 3'b011) | (code1 == 3'b100);
   wire two2 = (code2 == 3'b011) | (code2 == 3'b100);
   wire two3 = (code3 == 3'b011) | (code3 == 3'b100);

   wire one0 = (code0 == 3'b001) | (code0 == 3'b010) |
               (code0 == 3'b101) | (code0 == 3'b110);
   wire one1 = (code1 == 3'b001) | (code1 == 3'b010) |
               (code1 == 3'b101) | (code1 == 3'b110);
   wire one2 = (code2 == 3'b001) | (code2 == 3'b010) |
               (code2 == 3'b101) | (code2 == 3'b110);
   wire one3 = (code3 == 3'b001) | (code3 == 3'b010) |
               (code3 == 3'b101) | (code3 == 3'b110);

   wire [15:0] ae2 = {ae[14:0], 1'b0};
   wire [15:0] mag0 = one0 ? ae : (two0 ? ae2 : 16'b0);
   wire [15:0] mag1 = one1 ? ae : (two1 ? ae2 : 16'b0);
   wire [15:0] mag2 = one2 ? ae : (two2 ? ae2 : 16'b0);
   wire [15:0] mag3 = one3 ? ae : (two3 ? ae2 : 16'b0);

   wire [15:0] x0 = mag0 ^ {16{neg0}};
   wire [15:0] x1 = mag1 ^ {16{neg1}};
   wire [15:0] x2 = mag2 ^ {16{neg2}};
   wire [15:0] x3 = mag3 ^ {16{neg3}};

   wire [15:0] pp0 = x0;
   wire [15:0] pp1 = x1 << 2;
   wire [15:0] pp2 = x2 << 4;
   wire [15:0] pp3 = x3 << 6;

   wire [15:0] corr = {9'b0, neg3, 1'b0, neg2, 1'b0, neg1, 1'b0, neg0};

   wire [15:0] s0 = pp0 ^ pp1 ^ pp2;
   wire [15:0] c0 = ((pp0 & pp1) | (pp0 & pp2) | (pp1 & pp2)) << 1;
   wire [15:0] s1 = s0 ^ c0 ^ pp3;
   wire [15:0] c1 = ((s0 & c0) | (s0 & pp3) | (c0 & pp3)) << 1;
   wire [15:0] s2 = s1 ^ c1 ^ corr;
   wire [15:0] c2 = ((s1 & c1) | (s1 & corr) | (c1 & corr)) << 1;

   assign p = s2 + c2;

endmodule
//#############################################################################

module tpu_pe
  #(parameter DW = 8,
    parameter PW = 19,
    parameter LAST = 0)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [DW-1:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [PW-1:0]	  psum_north,
    output [DW-1:0]	  w_south,
    output [DW-1:0]	  a_east,
    output [PW-1:0] psum_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   reg [DW-1:0] a_east_r;
   assign a_east = a_east_r;

   wire [15:0] prod;
   mul8x8_booth u_mul (.a(a_west), .b(w), .p(prod));

   reg [15:0] prod_reg;
   wire [PW-1:0] prod_ext = {{(PW-16){prod_reg[15]}}, prod_reg};

   reg [PW-1:0] psum_reg;
   wire [PW-1:0] psum_next = psum_north + prod_ext;

   always @(posedge clk) begin
      if (rst) begin
         w        <= {DW{1'b0}};
         a_east_r <= {DW{1'b0}};
         prod_reg <= 16'b0;
         psum_reg <= {PW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
            a_east_r <= a_west;
            prod_reg <= prod;
            psum_reg <= psum_next;
         end
      end
   end

   assign psum_south = LAST ? psum_next : psum_reg;

endmodule
//#############################################################################

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter PW = 19)
   (
    input	clk,
    input	rst,
    input	ld,
    input	en,
    input [N*DW-1:0]	w_top,
    input [N*DW-1:0]	a_left,
    output [N*PW-1:0]	c_bot
    );

   function integer rw;
      input integer idx;
      integer w;
      begin
         w = 16;
         while ((1 << (w-16)) < (idx+1))
           w = w + 1;
         if (w > PW) w = PW;
         rw = w;
      end
   endfunction

   wire [DW-1:0] a_h    [0:N-1][0:N];
   wire [PW-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0] w_v    [0:N][0:N-1];

   genvar i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign psum_v[0][j] = {PW{1'b0}};
         assign w_v[0][j]    = w_top[j*DW +: DW];
         assign c_bot[j*PW +: PW] = psum_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         localparam RPW = rw(i);
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            wire [RPW-1:0] ps_n = psum_v[i][j][RPW-1:0];
            wire [RPW-1:0] ps_s;
            tpu_pe #(.DW(DW), .PW(RPW), .LAST(i == N-1)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .psum_north (ps_n),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .psum_south (ps_s));
            if (RPW < PW) begin : g_sext
               assign psum_v[i+1][j] = {{(PW-RPW){ps_s[RPW-1]}}, ps_s};
            end
            else begin : g_full
               assign psum_v[i+1][j] = ps_s;
            end
         end
      end
   endgenerate

endmodule
//#############################################################################

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input	clk,
    input	rst,
    input	w_valid,
    input [N*DW-1:0]	w_data,
    input	a_valid,
    input [N*DW-1:0]	a_data,
    output		c_valid,
    output [N*ACCW-1:0]	c_data
    );

   localparam LAT = 2*N - 1;
   localparam PW = 19;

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
               if (rst) begin
                  for (k = 0; k < i; k = k + 1)
                    sr[k] <= {DW{1'b0}};
               end
               else if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1)
                    sr[k] <= sr[k-1];
               end
            end
            assign a_left[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   wire [N*PW-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .PW(PW)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .c_bot(c_bot));

   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [PW-1:0] cin = c_bot[j*PW +: PW];
         wire [PW-1:0] cout;
         if (D == 0) begin : g_deskew0
            assign cout = cin;
         end
         else begin : g_deskewn
            reg [PW-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < D; k = k + 1)
                    dr[k] <= {PW{1'b0}};
               end
               else if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign cout = dr[D-1];
         end
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-PW){cout[PW-1]}}, cout};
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