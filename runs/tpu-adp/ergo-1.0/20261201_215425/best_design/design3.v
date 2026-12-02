//#############################################################################
// Weight-stationary systolic matmul tile, 8x8.
//
// Row-broadcast activations: row i's activation byte is delayed i+7 compute
// cycles and broadcast to all 8 columns, so every column produces C[m][j] on
// the same cycle (no output de-skew). Partial sums flow north->south through
// 8 registered rows. Internal accumulator is IW=19 bits (exact).
//#############################################################################

module tpu_pe
  #(parameter DW = 8,
    parameter IW = 19)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [DW-1:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [IW-1:0]	  psum_north,
    output [DW-1:0]	  w_south,
    output reg [IW-1:0] psum_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire [2*DW-1:0] prod = $signed(a_west) * $signed(w);

   always @(posedge clk) begin
      if (rst) begin
         w          <= {DW{1'b0}};
         psum_south <= {IW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en)
           psum_south <= psum_north +
                         {{(IW-2*DW){prod[2*DW-1]}}, prod};
      end
   end

endmodule

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter IW = 19)
   (
    input		clk,
    input		rst,
    input		ld,
    input		en,
    input [N*DW-1:0]	w_top,
    input [N*DW-1:0]	a_row,
    output [N*IW-1:0]	c_bot
    );

   wire [IW-1:0]   psum_v [0:N][0:N-1];
   wire [DW-1:0]   w_v    [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign psum_v[0][j] = {IW{1'b0}};
         assign w_v[0][j]    = w_top[j*DW +: DW];
         assign c_bot[j*IW +: IW] = psum_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .IW(IW)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_row[i*DW +: DW]),
               .psum_north (psum_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .psum_south (psum_v[i+1][j]));
         end
      end
   endgenerate

endmodule

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32,
    parameter IW = 19)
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

   // Row i activation delayed i+N-1 compute cycles, broadcast to all columns
   // of array row i. Column j therefore sees A[t-i-(N-1)][i], independent of
   // j, so all columns emit C[t-2(N-1)][*] together.
   wire [N*DW-1:0] a_row;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         localparam L = i + N - 1;
         wire [DW-1:0] din =
		       a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         reg [DW-1:0] sr [0:L-1];
         integer k;
         always @(posedge clk) begin
            if (rst) begin
               for (k = 0; k < L; k = k + 1)
                 sr[k] <= {DW{1'b0}};
            end
            else if (en) begin
               sr[0] <= din;
               for (k = 1; k < L; k = k + 1)
                 sr[k] <= sr[k-1];
            end
         end
         assign a_row[i*DW +: DW] = sr[L-1];
      end
   endgenerate

   wire [N*IW-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .IW(IW)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_row(a_row), .c_bot(c_bot));

   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_out
         wire [IW-1:0] dout = c_bot[j*IW +: IW];
         assign c_data[j*ACCW +: ACCW] =
                {{(ACCW-IW){dout[IW-1]}}, dout};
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