// Weight-stationary matmul tile: faithful systolic array, carry-save psum,
// Booth radix-4 with one-hot pre-absorbed digit selects.
//
// Cycle-exact equivalent of the logikbench tpu.  Optimizations:
//   * accumulator width reduced 32 -> 19 bits (a column sum is exactly 8 signed
//     8x8 products, range [-130048,131072], which fits in 19-bit 2's complement;
//     the 32-bit output is a pure sign extension).  Every intermediate partial
//     sum also fits, so all arithmetic is exact mod 2^19.
//   * the per-PE accumulate is a carry-save compress tree instead of a 19-bit
//     carry-propagate add; a single CPA is done once at the output, after the
//     de-skew chain.  Products are still formed in the consume cycle, so the
//     mid-drain weight-reload semantics are preserved bit-for-bit.
//   * the 8x8 signed product is Booth radix-4 (4 partial products).  Because the
//     weight is stationary, the recode is done once at weight-load time and
//     shifted down the column as part of the weight chain, off the critical
//     path.  Each digit is stored as a 4-bit one-hot select with the negation
//     already absorbed, so a partial-product bit is a single 4-input AND-OR.
//     The +1 corrections for complemented rows are injected as a tiny sparse
//     correction word rather than per-row incrementers.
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
   localparam BW   = 16;   // 4 Booth digits x {sel2n,sel2p,sel1n,sel1p}

   wire en = ~w_valid;

   //------------------------------------------------------------------
   // Booth radix-4 recode of one 8-bit signed weight into 4 one-hot digits.
   //   digit_g = -2*w[2g+1] + w[2g] + w[2g-1]   (w[-1] = 0)
   // per digit: {sel_2n, sel_2p, sel_1n, sel_1p}
   //------------------------------------------------------------------
   function [BW-1:0] booth;
      input [DW-1:0] x;
      reg [8:0] xb;
      reg [2:0] g;
      reg one, two, neg;
      integer q;
      begin
         xb = {x, 1'b0};
         booth = {BW{1'b0}};
         for (q = 0; q < 4; q = q + 1) begin
            g   = xb[2*q +: 3];
            one = g[1] ^ g[0];
            two = (g[2] & ~g[1] & ~g[0]) | (~g[2] & g[1] & g[0]);
            neg = g[2] & ~(g[1] & g[0]);
            booth[q*4 + 0] = one & ~neg;   // +a
            booth[q*4 + 1] = one &  neg;   // -a
            booth[q*4 + 2] = two & ~neg;   // +2a
            booth[q*4 + 3] = two &  neg;   // -2a
         end
      end
   endfunction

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
   // wt carries the pre-decoded Booth digits down each column.
   //------------------------------------------------------------------
   wire [DW-1:0]   a_h [0:N-1][0:N];
   wire [ACCW-1:0] ps  [0:N][0:N-1];
   wire [ACCW-1:0] pc  [0:N][0:N-1];
   wire [BW-1:0]   wt  [0:N][0:N-1];

   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign ps[0][j] = {ACCW{1'b0}};
         assign pc[0][j] = {ACCW{1'b0}};
         assign wt[0][j] = booth(w_data[j*DW +: DW]);
      end
      for (i = 0; i < N; i = i + 1) begin : g_row
         assign a_h[i][0] = a_left[i*DW +: DW];
         for (j = 0; j < N; j = j + 1) begin : g_pe
            reg [BW-1:0]   w;      // one-hot Booth digits of the weight
            reg [DW-1:0]   a_q;
            reg [ACCW-1:0] s_q;
            reg [ACCW-1:0] c_q;

            wire [DW-1:0] a = a_h[i][j];

            // ---- Booth partial products ----
            // A digit contributes +a, -a, +2a or -2a (or 0).  The complement is
            // taken as part of the one-hot AND-OR select; the matching +1 is
            // injected into the tree as part of a sparse correction word, so
            // no per-row incrementer / carry chain is needed.  Sign extension
            // to ACCW is just wires.
            wire [ACCW-1:0] pp [0:3];
            for (genvar g = 0; g < 4; g = g + 1) begin : g_pp
               wire s1p = w[g*4 + 0];
               wire s1n = w[g*4 + 1];
               wire s2p = w[g*4 + 2];
               wire s2n = w[g*4 + 3];
               wire [8:0] a1 = {a[DW-1], a};            // a, 9-bit signed
               wire [8:0] a2 = {a, 1'b0};               // 2a, 9-bit signed
               wire [8:0] v  = ({9{s1p}} & a1) | ({9{s1n}} & ~a1)
                             | ({9{s2p}} & a2) | ({9{s2n}} & ~a2);
               assign pp[g] = {{(ACCW-9-2*g){v[8]}}, v, {(2*g){1'b0}}};
            end

            // +1 corrections for the complemented rows, at 4^g
            wire [ACCW-1:0] corr = {{(ACCW-7){1'b0}},
                                    w[15] | w[13], 1'b0,
                                    w[11] | w[9],  1'b0,
                                    w[7]  | w[5],  1'b0,
                                    w[3]  | w[1]};

            // ---- carry-save compress (Wallace, 4 levels for 7 operands) ----
            wire [ACCW-1:0] x0 = ps[i][j];
            wire [ACCW-1:0] x1 = pc[i][j];
            wire [ACCW-1:0] m1a = (x0 & x1) | (x0 & pp[0]) | (x1 & pp[0]);
            wire [ACCW-1:0] s1a = x0 ^ x1 ^ pp[0];
            wire [ACCW-1:0] c1a = {m1a[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m1b = (pp[1] & pp[2]) | (pp[1] & pp[3]) | (pp[2] & pp[3]);
            wire [ACCW-1:0] s1b = pp[1] ^ pp[2] ^ pp[3];
            wire [ACCW-1:0] c1b = {m1b[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m2 = (s1a & c1a) | (s1a & s1b) | (c1a & s1b);
            wire [ACCW-1:0] s2 = s1a ^ c1a ^ s1b;
            wire [ACCW-1:0] c2 = {m2[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m3 = (s2 & c2) | (s2 & c1b) | (c2 & c1b);
            wire [ACCW-1:0] s3 = s2 ^ c2 ^ c1b;
            wire [ACCW-1:0] c3 = {m3[ACCW-2:0], 1'b0};
            wire [ACCW-1:0] m4 = (s3 & c3) | (s3 & corr) | (c3 & corr);
            wire [ACCW-1:0] s4 = s3 ^ c3 ^ corr;
            wire [ACCW-1:0] c4 = {m4[ACCW-2:0], 1'b0};

            always @(posedge clk) begin
               if (w_valid)
                  w <= wt[i][j];
               if (en) begin
                  a_q <= a_h[i][j];
                  s_q <= s4;
                  c_q <= c4;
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
