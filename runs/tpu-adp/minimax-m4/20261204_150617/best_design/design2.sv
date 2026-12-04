// Weight-stationary matmul tile: faithful systolic array, optimized.
//
// Cycle-exact equivalent of the logikbench tpu. Optimizations:
//   * accumulator/psum width reduced 32 -> 19 bits.  Every column sum is a sum
//     of exactly 8 signed 8x8 products (range [-130048,131072]), which fits in
//     19-bit two's complement; the 32-bit output is a pure sign extension.
//   * datapath registers carry no reset (all are flushed by the stream before
//     the first c_valid); only the valid pipeline is reset.
module tpu
  (input          clk,
   input          rst,
   input          w_valid,
   input  [63:0]  w_data,
   input          a_valid,
   input  [63:0]  a_data,
   output         c_valid,
   output [255:0] c_data);

   localparam N    = 8;
   localparam DW   = 8;
   localparam ACCW = 19;

   wire en = ~w_valid;

   //------------------------------------------------------------------
   // Input skew: row i of the activation is delayed i compute cycles.
   //------------------------------------------------------------------
   wire [N*DW-1:0] a_left;
   genvar i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_s0
            assign a_left[i*DW +: DW] = din;
         end
         else begin : g_sn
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

   //------------------------------------------------------------------
   // Systolic mesh.
   //------------------------------------------------------------------
   wire [DW-1:0]   a_h  [0:N-1][0:N];
   wire [ACCW-1:0] psum [0:N][0:N-1];
   wire [DW-1:0]   wt   [0:N][0:N-1];

   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign psum[0][j] = {ACCW{1'b0}};
         assign wt[0][j]   = w_data[j*DW +: DW];
      end
      for (i = 0; i < N; i = i + 1) begin : g_row
         assign a_h[i][0] = a_left[i*DW +: DW];
         for (j = 0; j < N; j = j + 1) begin : g_pe
            reg [DW-1:0]   w;
            reg [DW-1:0]   a_q;
            reg [ACCW-1:0] p_q;

            wire signed [2*DW-1:0] prod = $signed(a_h[i][j]) * $signed(w);

            always @(posedge clk) begin
               if (w_valid)
                  w <= wt[i][j];
               if (en) begin
                  a_q <= a_h[i][j];
                  p_q <= psum[i][j] + {{(ACCW-2*DW){prod[2*DW-1]}}, prod};
               end
            end

            assign a_h[i][j+1]  = a_q;
            assign wt[i+1][j]   = w;
            assign psum[i+1][j] = p_q;
         end
      end
   endgenerate

   //------------------------------------------------------------------
   // Output de-skew + sign extension to 32 bits.
   //------------------------------------------------------------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         if (D == 0) begin : g_d0
            assign c_data[j*32 +: 32] = {{(32-ACCW){psum[N][j][ACCW-1]}}, psum[N][j]};
         end
         else begin : g_dn
            reg [ACCW-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= psum[N][j];
                  for (k = 1; k < D; k = k + 1)
                     dr[k] <= dr[k-1];
               end
            end
            wire [ACCW-1:0] o = dr[D-1];
            assign c_data[j*32 +: 32] = {{(32-ACCW){o[ACCW-1]}}, o};
         end
      end
   endgenerate

   //------------------------------------------------------------------
   // Valid pipeline.
   //------------------------------------------------------------------
   reg [14:0] vpipe;
   always @(posedge clk or posedge rst) begin
      if (rst)
         vpipe <= 15'b0;
      else if (en)
         vpipe <= {vpipe[13:0], a_valid};
   end
   assign c_valid = vpipe[14];

endmodule
