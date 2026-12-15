//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// Cycle-accurate with the reference, but the multiply and the accumulate are
// moved into separate cycles:
//
//   reference:  P[i][j](t) = P[i-1][j](t-1) + prod_ij(t-1)
//               with prod_ij(u) = a_ij(u) * w_ij(u)
//               (a_ij = activation row i delayed i+j compute cycles)
//   this file:  q_ij(t) = prod_ij(t-1)                (product register)
//               A[0][j](t) = q_0j(t)
//               A[i][j](t) = A[i-1][j](t-1) + q_ij(t)  (i = 1..7)
//   => A[7][j](T) = sum_k q_kj(T-7+k) = sum_k prod_kj(T-8+k) = P[7][j](T)
//
// The product is still formed from exactly the same activation and the same
// weight version as the reference, so mid-stream weight reloads behave
// identically.  The critical path is now either mult-only or add-only.
// Accumulator width is 19 bits (max |C| = 8*128*128 = 131072).
//#############################################################################
module tpu
  (
   input  wire         clk,
   input  wire         rst,
   input  wire         w_valid,
   input  wire [63:0]  w_data,
   input  wire         a_valid,
   input  wire [63:0]  a_data,
   output wire         c_valid,
   output wire [255:0] c_data
   );

   localparam AW = 19;   // accumulator width

   wire ld = w_valid;
   wire en = ~w_valid;

   genvar gi, gj;
   integer i, j;

   //--------------------------------------------------------------------------
   // byte unpacking
   //--------------------------------------------------------------------------
   wire [7:0] wd [0:7];
   wire [7:0] ad [0:7];
   assign wd[0] = w_data[7:0];    assign ad[0] = a_data[7:0];
   assign wd[1] = w_data[15:8];   assign ad[1] = a_data[15:8];
   assign wd[2] = w_data[23:16];  assign ad[2] = a_data[23:16];
   assign wd[3] = w_data[31:24];  assign ad[3] = a_data[31:24];
   assign wd[4] = w_data[39:32];  assign ad[4] = a_data[39:32];
   assign wd[5] = w_data[47:40];  assign ad[5] = a_data[47:40];
   assign wd[6] = w_data[55:48];  assign ad[6] = a_data[55:48];
   assign wd[7] = w_data[63:56];  assign ad[7] = a_data[63:56];

   //--------------------------------------------------------------------------
   // weights: 8x8, shift south one row per ld cycle
   //--------------------------------------------------------------------------
   reg [7:0] w [0:7][0:7];
   always @(posedge clk) begin
      if (rst) begin
         for (i = 0; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             w[i][j] <= 8'd0;
      end
      else if (ld) begin
         for (j = 0; j < 8; j = j + 1) w[0][j] <= wd[j];
         for (i = 1; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             w[i][j] <= w[i-1][j];
      end
   end

   //--------------------------------------------------------------------------
   // activation gating + row skew (i registers) + column delay chain (7 regs)
   //--------------------------------------------------------------------------
   wire [7:0] ain [0:7];
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_gate
         assign ain[gi] = a_valid ? ad[gi] : 8'd0;
      end
   endgenerate

   wire [7:0] sk [0:7];
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_skew
         if (gi == 0) begin : g_s0
            assign sk[0] = ain[0];
         end
         else begin : g_sn
            reg [7:0] sr [0:gi-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < gi; k = k + 1) sr[k] <= 8'd0;
               end
               else if (en) begin
                  sr[0] <= ain[gi];
                  for (k = 1; k < gi; k = k + 1) sr[k] <= sr[k-1];
               end
            end
            assign sk[gi] = sr[gi-1];
         end
      end
   endgenerate

   // a presented to PE(i,j): sk[i] delayed j cycles
   wire [7:0] aw [0:7][0:7];
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_arow
         assign aw[gi][0] = sk[gi];
         for (gj = 0; gj < 7; gj = gj + 1) begin : g_acol
            reg [7:0] aer;
            always @(posedge clk) begin
               if (rst)     aer <= 8'd0;
               else if (en) aer <= aw[gi][gj];
            end
            assign aw[gi][gj+1] = aer;
         end
      end
   endgenerate

   //--------------------------------------------------------------------------
   // per-column: product registers + accumulate chain
   //--------------------------------------------------------------------------
   wire [AW-1:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         // registered products q[i] = a_ij * w_ij (16-bit signed)
         reg signed [15:0] q [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_mul
            wire signed [7:0]  av = aw[gi][gj];
            wire signed [7:0]  wv = w[gi][gj];
            wire signed [15:0] pr = av * wv;
            always @(posedge clk) begin
               if (rst)     q[gi] <= 16'sd0;
               else if (en) q[gi] <= pr;
            end
         end

         // accumulate chain: A[i] = A[i-1] + q[i], registered
         reg [AW-1:0] acc [1:7];
         always @(posedge clk) begin
            if (rst) begin
               for (i = 1; i < 8; i = i + 1) acc[i] <= {AW{1'b0}};
            end
            else if (en) begin
               acc[1] <= {{(AW-16){q[0][15]}}, q[0]} + {{(AW-16){q[1][15]}}, q[1]};
               for (i = 2; i < 8; i = i + 1)
                 acc[i] <= acc[i-1] + {{(AW-16){q[i][15]}}, q[i]};
            end
         end

         // output de-skew: column j delayed (7-j) compute cycles
         if (gj == 7) begin : g_d0
            assign ccol[7] = acc[7];
         end
         else begin : g_dn
            reg [AW-1:0] dr [0:6-gj];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k <= 6 - gj; k = k + 1) dr[k] <= {AW{1'b0}};
               end
               else if (en) begin
                  dr[0] <= acc[7];
                  for (k = 1; k <= 6 - gj; k = k + 1) dr[k] <= dr[k-1];
               end
            end
            assign ccol[gj] = dr[6-gj];
         end
      end
   endgenerate

   //--------------------------------------------------------------------------
   // sign extend to 32 bits
   //--------------------------------------------------------------------------
   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_out
         assign c_data[gj*32 +: 32] = {{(32-AW){ccol[gj][AW-1]}}, ccol[gj]};
      end
   endgenerate

   //--------------------------------------------------------------------------
   // valid pipeline
   //--------------------------------------------------------------------------
   reg [14:0] vpipe;
   always @(posedge clk) begin
      if (rst)     vpipe <= 15'd0;
      else if (en) vpipe <= {vpipe[13:0], a_valid};
   end
   assign c_valid = vpipe[14];

endmodule
