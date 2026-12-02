//#############################################################################
// TPU MXU, N=8, DW=8. Product-registered PE with radix-4 Booth multiplier.
//
// Weight is stationary, so Booth decode is cheap; the 8x8 product is formed
// from four radix-4 digits (0,+/-1,+/-2) instead of eight binary partial
// products, then registered. Vertical psums use 19-bit carry-propagate adds.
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

   //---------------------------------------------------------------------
   // Radix-4 Booth decode of the stationary weight (combinational from w)
   //---------------------------------------------------------------------
   wire signed [PW-1:0] a_ext = {{(PW-DW){a_west[DW-1]}}, a_west};

   wire [2:0] code0 = {w[1], w[0], 1'b0};
   wire [2:0] code1 = {w[3], w[2], w[1]};
   wire [2:0] code2 = {w[5], w[4], w[3]};
   wire [2:0] code3 = {w[7], w[6], w[5]};

   wire neg0 = code0[2] & ~(code0[1] & code0[0]);
   wire neg1 = code1[2] & ~(code1[1] & code1[0]);
   wire neg2 = code2[2] & ~(code2[1] & code2[0]);
   wire neg3 = code3[2] & ~(code3[1] & code3[0]);

   wire two0 = ~(code0[1] ^ code0[0]) & (code0[2] ^ code0[1]);
   wire two1 = ~(code1[1] ^ code1[0]) & (code1[2] ^ code1[1]);
   wire two2 = ~(code2[1] ^ code2[0]) & (code2[2] ^ code2[1]);
   wire two3 = ~(code3[1] ^ code3[0]) & (code3[2] ^ code3[1]);

   wire one0 = code0[1] ^ code0[0];
   wire one1 = code1[1] ^ code1[0];
   wire one2 = code2[1] ^ code2[0];
   wire one3 = code3[1] ^ code3[0];

   wire signed [PW-1:0] mag0 = two0 ? (a_ext <<< 1) : a_ext;
   wire signed [PW-1:0] mag1 = two1 ? (a_ext <<< 1) : a_ext;
   wire signed [PW-1:0] mag2 = two2 ? (a_ext <<< 1) : a_ext;
   wire signed [PW-1:0] mag3 = two3 ? (a_ext <<< 1) : a_ext;

   wire signed [PW-1:0] pp0 = (one0 | two0) ?
                              (neg0 ? -mag0 : mag0) : {PW{1'b0}};
   wire signed [PW-1:0] pp1 = (one1 | two1) ?
                              (neg1 ? -mag1 : mag1) : {PW{1'b0}};
   wire signed [PW-1:0] pp2 = (one2 | two2) ?
                              (neg2 ? -mag2 : mag2) : {PW{1'b0}};
   wire signed [PW-1:0] pp3 = (one3 | two3) ?
                              (neg3 ? -mag3 : mag3) : {PW{1'b0}};

   wire signed [PW-1:0] t0 = pp0;
   wire signed [PW-1:0] t1 = pp1 <<< 2;
   wire signed [PW-1:0] t2 = pp2 <<< 4;
   wire signed [PW-1:0] t3 = pp3 <<< 6;

   wire signed [PW-1:0] prod_full = (t0 + t1) + (t2 + t3);

   reg signed [2*DW-1:0] prod_reg;
   wire [PW-1:0] prod_ext = {{(PW-2*DW){prod_reg[2*DW-1]}}, prod_reg};

   reg [PW-1:0] psum_reg;
   wire [PW-1:0] psum_next = psum_north + prod_ext;

   always @(posedge clk) begin
      if (rst) begin
         w        <= {DW{1'b0}};
         a_east_r <= {DW{1'b0}};
         prod_reg <= {2*DW{1'b0}};
         psum_reg <= {PW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
            a_east_r <= a_west;
            prod_reg <= prod_full[2*DW-1:0];
            psum_reg <= psum_next;
         end
      end
   end

   // Bottom row: own product plus north psum combinationally, matching the
   // reference's registered-sum timing at the array output.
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
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .PW(PW), .LAST(i == N-1)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .psum_north (psum_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .psum_south (psum_v[i+1][j]));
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