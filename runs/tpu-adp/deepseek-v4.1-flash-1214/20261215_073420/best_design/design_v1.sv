//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle-accurate
// re-implementation.
//
// Key structural choices vs. the reference:
//  * accumulator narrowed to 19 bits (max |sum| = 8*128*128 = 131072), sign
//    extended to 32 bits only at the output.
//  * the A-row delay (needed so the result lands exactly 2N-1 cycles after the
//    row was accepted) is applied on the narrow 8-bit activation inputs, which
//    are broadcast to all columns, instead of on the wide 32-bit results
//    (no output de-skew network, no east-shift registers).
//#############################################################################
module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 19,
    parameter OW = 32)
   (
    input                    clk,
    input                    rst,
    input                    w_valid,
    input  [N*DW-1:0]        w_data,
    input                    a_valid,
    input  [N*DW-1:0]        a_data,
    output                   c_valid,
    output [N*OW-1:0]        c_data
    );

   localparam LAT = 2*N - 1;

   wire ld = w_valid;
   wire en = ~w_valid;

   genvar i, j;

   //##########################################################################
   // Weight shift chain (unchanged semantics): wchain[i][j] -> PE(i,j)
   //##########################################################################
   wire [DW-1:0] wchain [0:N][0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_wtop
         assign wchain[0][j] = w_data[j*DW +: DW];
      end
      for (i = 0; i < N; i = i + 1) begin : g_wrow
         for (j = 0; j < N; j = j + 1) begin : g_wcol
            reg [DW-1:0] w;
            always @(posedge clk) begin
               if (rst)      w <= {DW{1'b0}};
               else if (ld)  w <= wchain[i][j];
            end
            assign wchain[i+1][j] = w;
         end
      end
   endgenerate

   //##########################################################################
   // Activation delay: row i of A is delayed (N-1)+i compute cycles, then
   // broadcast to every column.  Zero is injected when a_valid is low.
   //##########################################################################
   wire [DW-1:0] a_row [0:N-1];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_askew
         localparam D = (N-1) + i;
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         reg  [DW-1:0] sr [0:D-1];
         integer k;
         always @(posedge clk) begin
            if (rst) begin
               for (k = 0; k < D; k = k + 1) sr[k] <= {DW{1'b0}};
            end
            else if (en) begin
               sr[0] <= din;
               for (k = 1; k < D; k = k + 1) sr[k] <= sr[k-1];
            end
         end
         assign a_row[i] = sr[D-1];
      end
   endgenerate

   //##########################################################################
   // Column accumulate chains (weight-stationary MAC, sum flows south).
   //##########################################################################
   wire [ACCW-1:0] psum [0:N][0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_ptop
         assign psum[0][j] = {ACCW{1'b0}};
      end
      for (i = 0; i < N; i = i + 1) begin : g_prow
         for (j = 0; j < N; j = j + 1) begin : g_pcol
            wire signed [DW-1:0]   av = a_row[i];
            wire signed [DW-1:0]   wv = wchain[i][j];
            wire signed [2*DW-1:0] prod = av * wv;
            reg  [ACCW-1:0]        ps;
            always @(posedge clk) begin
               if (rst)      ps <= {ACCW{1'b0}};
               else if (en)  ps <= $signed(psum[i][j]) +
                                   {{(ACCW-2*DW){prod[2*DW-1]}}, prod};
            end
            assign psum[i+1][j] = ps;
         end
      end
   endgenerate

   //##########################################################################
   // Output (sign extend to 32b) + valid pipeline.
   //##########################################################################
   generate
      for (j = 0; j < N; j = j + 1) begin : g_out
         assign c_data[j*OW +: OW] =
           {{(OW-ACCW){psum[N][j][ACCW-1]}}, psum[N][j]};
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)     vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
