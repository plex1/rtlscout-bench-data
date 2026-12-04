// Weight-stationary matmul tile: faithful systolic array, carry-save psum,
// Booth radix-4 signed multiplier.
//
// Cycle-exact equivalent of the logikbench tpu.  Optimizations:
//   * accumulator width reduced 32 -> 19 bits (a column sum is exactly 8 signed
//     8x8 products, range [-130048,131072], which fits in 19-bit 2's complement;
//     the 32-bit output is a pure sign extension).  Every intermediate partial
//     sum also fits, so all arithmetic is exact mod 2^19.
//   * the per-PE accumulate is a 3:2 carry-save compress instead of a 19-bit
//     carry-propagate add; a single CPA is done once at the output, after the
//     de-skew chain.  Products are still formed in the consume cycle, so the
//     mid-drain weight-reload semantics are preserved bit-for-bit.
//   * the 8x8 signed product is a Booth radix-4 encoding (4 partial products)
//     folded into the same carry-save tree as the incoming partial sum.
//   * datapath registers carry no reset (flushed before the first c_valid).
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
   // Systolic mesh with carry-save partial sums (S,C).
   //------------------------------------------------------------------
   wire [DW-1:0]   a_h [0:N-1][0:N];
   wire [ACCW-1:0] ps  [0:N][0:N-1];
   wire [ACCW-1:0] pc  [0:N][0:N-1];
   wire [DW-1:0]   wt  [0:N][0:N-1];

   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign ps[0][j] = {ACCW{1'b0}};
         assign pc[0][j] = {ACCW{1'b0}};
         assign wt[0][j] = w_data[j*DW +: DW];
      end
      for (i = 0; i < N; i = i + 1) begin : g_row
         assign a_h[i][0] = a_left[i*DW +: DW];
         for (j = 0; j < N; j = j + 1) begin : g_pe
            reg [DW-1:0]   w;
            reg [DW-1:0]   a_q;
            reg [ACCW-1:0] s_q;
            reg [ACCW-1:0] c_q;

            // ---- Booth radix-4 recoding of the (stationary) weight ----
            // 4 groups: digit_g = -2*w[2g+1] + w[2g] + w[2g-1], w[-1]=0
            wire [8:0] wb = {w, 1'b0};
            wire [3:0] neg;
            wire [3:0] one;
            wire [3:0] two;
            for (genvar g = 0; g < 4; g = g + 1) begin : g_booth
               wire [2:0] grp = wb[2*g +: 3];
               assign one[g] = grp[1] ^ grp[0];
               assign two[g] = (grp[2] & ~grp[1] & ~grp[0]) | (~grp[2] & grp[1] & grp[0]);
               assign neg[g] = grp[2] & ~(grp[1] & grp[0]);
            end

            // ---- 4 Booth partial products (digit*4^g * a), mod 2^ACCW ----
            wire [ACCW-1:0] pp [0:3];
            for (genvar g = 0; g < 4; g = g + 1) begin : g_pp
               wire [ACCW-1:0] mag = one[g] ? {{(ACCW-DW){a_h[i][j][DW-1]}}, a_h[i][j]}
                                           : {ACCW{1'b0}};
               wire [ACCW-1:0] sh  = two[g] ? {{(ACCW-DW-1){a_h[i][j][DW-1]}}, a_h[i][j], 1'b0}
                                           : {ACCW{1'b0}};
               wire [ACCW-1:0] sum = mag | sh;             // 0, a, or 2a (exclusive)
               wire [ACCW-1:0] ppx = sum ^ {ACCW{neg[g]}};
               wire [ACCW-1:0] v   = ppx + {{(ACCW-1){1'b0}}, neg[g]};
               assign pp[g] = {v[ACCW-1-2*g:0], {(2*g){1'b0}}};
            end

            // ---- 6:2 compress of (north sum, north carry, 4 pps) ----
            wire [ACCW-1:0] x0 = ps[i][j];
            wire [ACCW-1:0] x1 = pc[i][j];
            wire [ACCW-1:0] m1 = (x0 & x1) | (x0 & pp[0]) | (x1 & pp[0]);
            wire [ACCW-1:0] l1s = x0 ^ x1 ^ pp[0];
            wire [ACCW-1:0] l1c = {m1[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m2 = (l1s & l1c) | (l1s & pp[1]) | (l1c & pp[1]);
            wire [ACCW-1:0] l2s = l1s ^ l1c ^ pp[1];
            wire [ACCW-1:0] l2c = {m2[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m3 = (l2s & l2c) | (l2s & pp[2]) | (l2c & pp[2]);
            wire [ACCW-1:0] l3s = l2s ^ l2c ^ pp[2];
            wire [ACCW-1:0] l3c = {m3[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m4 = (l3s & l3c) | (l3s & pp[3]) | (l3c & pp[3]);
            wire [ACCW-1:0] l4s = l3s ^ l3c ^ pp[3];
            wire [ACCW-1:0] l4c = {m4[ACCW-2:0], 1'b0};

            always @(posedge clk) begin
               if (w_valid)
                  w <= wt[i][j];
               if (en) begin
                  a_q <= a_h[i][j];
                  s_q <= l4s;
                  c_q <= l4c;
               end
            end

            assign a_h[i][j+1] = a_q;
            assign wt[i+1][j]  = w;
            assign ps[i+1][j]  = s_q;
            assign pc[i+1][j]  = c_q;
         end
      end
   endgenerate

   //------------------------------------------------------------------
   // Output de-skew, final carry-propagate add, sign extension to 32 bits.
   //------------------------------------------------------------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         if (D == 0) begin : g_d0
            wire [ACCW-1:0] r = ps[N][j] + pc[N][j];
            assign c_data[j*32 +: 32] = {{(32-ACCW){r[ACCW-1]}}, r};
         end
         else begin : g_dn
            reg [ACCW-1:0] ds [0:D-1];
            reg [ACCW-1:0] dc [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  ds[0] <= ps[N][j];
                  dc[0] <= pc[N][j];
                  for (k = 1; k < D; k = k + 1) begin
                     ds[k] <= ds[k-1];
                     dc[k] <= dc[k-1];
                  end
               end
            end
            wire [ACCW-1:0] r = ds[D-1] + dc[D-1];
            assign c_data[j*32 +: 32] = {{(32-ACCW){r[ACCW-1]}}, r};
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
