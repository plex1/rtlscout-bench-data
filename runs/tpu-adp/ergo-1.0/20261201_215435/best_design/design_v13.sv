//#############################################################################
// TPU MXU, N=8, DW=8. Broadcast-activation, aligned-column architecture.
//
// * Activations are skewed per row only (row i delayed i cycles) and
//   broadcast to all columns. Every PE in a row sees A[m][i] in the same
//   cycle, so all columns produce their results in the same cycle.
// * Partial sums flow north->south one registered hop per row; bottom row
//   forms its output combinationally (LAST) so the result emerges at P8.
// * A uniform 7-cycle output delay places results exactly at P15.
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
    input [DW-1:0]	  a_in,
    input [PW-1:0]	  psum_north,
    output [DW-1:0]	  w_south,
    output [PW-1:0] psum_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire signed [2*DW-1:0] prod = $signed(a_in) * $signed(w);
   reg signed [2*DW-1:0] prod_reg;
   wire [PW-1:0] prod_ext = {{(PW-2*DW){prod_reg[2*DW-1]}}, prod_reg};

   reg [PW-1:0] psum_reg;
   wire [PW-1:0] psum_next = psum_north + prod_ext;

   always @(posedge clk) begin
      if (rst) begin
         w        <= {DW{1'b0}};
         prod_reg <= {2*DW{1'b0}};
         psum_reg <= {PW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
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
    input [N*DW-1:0]	a_row,
    output [N*PW-1:0]	c_bot
    );

   wire [PW-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0] w_v   [0:N][0:N-1];

   genvar i, j;
   generate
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
               .a_in       (a_row[i*DW +: DW]),
               .psum_north (psum_v[i][j]),
               .w_south    (w_v[i+1][j]),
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
   localparam OUT_D = 7;

   wire	      ld = w_valid;
   wire	      en = ~w_valid;

   // Per-row skew (row i delayed i cycles), broadcast to all columns.
   wire [N*DW-1:0] a_row;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din =
		       a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_skew0
            assign a_row[i*DW +: DW] = din;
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
            assign a_row[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   wire [N*PW-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .PW(PW)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_row(a_row), .c_bot(c_bot));

   // Uniform output delay: all columns emerge together at P8; delay 7
   // cycles so c_data aligns with c_valid at P15.
   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_out
         reg [PW-1:0] pipe [0:OUT_D-1];
         integer k;
         always @(posedge clk) begin
            if (rst) begin
               for (k = 0; k < OUT_D; k = k + 1)
                 pipe[k] <= {PW{1'b0}};
            end
            else if (en) begin
               pipe[0] <= c_bot[j*PW +: PW];
               for (k = 1; k < OUT_D; k = k + 1)
                 pipe[k] <= pipe[k-1];
            end
         end
         wire [PW-1:0] cout = pipe[OUT_D-1];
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