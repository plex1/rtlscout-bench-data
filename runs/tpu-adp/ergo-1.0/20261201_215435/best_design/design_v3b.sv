//#############################################################################
// TPU MXU, N=8, DW=8. Carry-save partial sums with row-tapered widths.
// Row i accumulates at most i+1 products, so its exact signed width is
// 16 + clog2(i+1) (capped at 19). Outputs zero/sign-extended to 19 at bottom.
//#############################################################################

module tpu_pe
  #(parameter DW = 8,
    parameter PW = 19)   // this PE's partial-sum width
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [DW-1:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [PW-1:0]	  ps_north,
    input [PW-1:0]	  pc_north,
    output [DW-1:0]	  w_south,
    output reg [DW-1:0]	  a_east,
    output reg [PW-1:0] ps_south,
    output reg [PW-1:0] pc_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire signed [2*DW-1:0] prod = $signed(a_west) * $signed(w);
   wire [PW-1:0] pe = {{(PW-2*DW){prod[2*DW-1]}}, prod};

   wire [PW-1:0] s_next = ps_north ^ pc_north ^ pe;
   wire [PW-1:0] c_next = ((ps_north & pc_north) |
                           (ps_north & pe) |
                           (pc_north & pe)) << 1;

   always @(posedge clk) begin
      if (rst) begin
         w        <= {DW{1'b0}};
         a_east   <= {DW{1'b0}};
         ps_south <= {PW{1'b0}};
         pc_south <= {PW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
            a_east   <= a_west;
            ps_south <= s_next;
            pc_south <= c_next;
         end
      end
   end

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

   // per-row width: row i needs 16+clog2(i+1) bits (capped at PW)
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

   wire [DW-1:0] a_h [0:N-1][0:N];
   wire [PW-1:0] ps_v [0:N][0:N-1];
   wire [PW-1:0] pc_v [0:N][0:N-1];
   wire [DW-1:0] w_v  [0:N][0:N-1];

   genvar i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign ps_v[0][j] = {PW{1'b0}};
         assign pc_v[0][j] = {PW{1'b0}};
         assign w_v[0][j]  = w_top[j*DW +: DW];
         assign c_bot[j*PW +: PW] = ps_v[N][j] + pc_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            localparam RPW = rw(i);
            wire [RPW-1:0] ps_n = ps_v[i][j][RPW-1:0];
            wire [RPW-1:0] pc_n = pc_v[i][j][RPW-1:0];
            wire [RPW-1:0] ps_s;
            wire [RPW-1:0] pc_s;
            tpu_pe #(.DW(DW), .PW(RPW)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .ps_north   (ps_n),
               .pc_north   (pc_n),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .ps_south   (ps_s),
               .pc_south   (pc_s));
            if (RPW < PW) begin : g_sext
               assign ps_v[i+1][j] = {{(PW-RPW){ps_s[RPW-1]}}, ps_s};
               assign pc_v[i+1][j] = {{(PW-RPW){1'b0}}, pc_s};
            end
            else begin : g_full
               assign ps_v[i+1][j] = ps_s;
               assign pc_v[i+1][j] = pc_s;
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