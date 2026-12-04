// Weight-stationary matmul tile: faithful systolic array, retimed.
//
// Same cycle-exact behavior as the logikbench tpu.  Optimizations:
//   * accumulator width reduced 32 -> 19 bits (sum of exactly 8 signed 8x8
//     products fits in 19-bit two's complement; output is a sign extension).
//   * multiplier isolated from the accumulator adder.  The activation value
//     that reaches PE(i,j) during cycle T is present at PE(i,j-1)'s a_q during
//     cycle T-1 (it is a shift register), so the product a*w is formed one cycle
//     early and registered; the psum stage is then a bare adder.  No latency
//     change: prod_q is valid exactly when a_h[i][j] is.
//   * datapath registers carry no reset (flushed before first c_valid).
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
   // din is the combinational (gated) activation; skew stages delay it.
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
   // Systolic mesh.  a_h[i][j] is the activation consumed by PE(i,j);
   // ap[i][j] is that same value one cycle earlier (multiplier input).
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

            if (j == 0) begin : g_west
               // west edge: activation is the live input, multiply and add in
               // the same cycle (there is no upstream register to borrow from)
               wire signed [2*DW-1:0] prod = $signed(a_h[i][0]) * $signed(w);
               always @(posedge clk) begin
                  if (w_valid)
                     w <= wt[i][j];
                  if (en) begin
                     a_q <= a_h[i][0];
                     p_q <= psum[i][j] + {{(ACCW-2*DW){prod[2*DW-1]}}, prod};
                  end
               end
            end
            else begin : g_inner
               // interior: the value that lands on a_h[i][j] next cycle is on
               // a_h[i][j-1] this cycle, so the product is formed a cycle early
               // and registered; the psum stage is then a bare adder.
               reg [2*DW-1:0] prod_q;
               wire signed [2*DW-1:0] prod = $signed(a_h[i][j-1]) * $signed(w);
               always @(posedge clk) begin
                  if (w_valid)
                     w <= wt[i][j];
                  if (en) begin
                     a_q    <= a_h[i][j];
                     prod_q <= prod;
                     p_q    <= psum[i][j] + {{(ACCW-2*DW){prod_q[2*DW-1]}}, prod_q};
                  end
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
