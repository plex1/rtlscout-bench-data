//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// Preserves the reference pipeline distribution exactly (PE(i,j) processes
// activation row i at compute cycle m+i+j, so mid-stream weight reloads pair
// the same operands with the same weight version), but:
//   * accumulator width is 19 bits (max |C| = 8*128*128 = 131072); the 32-bit
//     result is produced by sign extension at the output only.
//   * the unused east register of the last column is removed.
//   * PE(0,j) has no adder (top-of-column partial sum is zero).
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

   localparam DW = 8;
   localparam AW = 19;   // accumulator width

   wire ld = w_valid;
   wire en = ~w_valid;

   genvar gi, gj;
   integer i, j;

   //--------------------------------------------------------------------------
   // byte unpacking
   //--------------------------------------------------------------------------
   wire [7:0] wd [0:7];
   assign wd[0] = w_data[7:0];
   assign wd[1] = w_data[15:8];
   assign wd[2] = w_data[23:16];
   assign wd[3] = w_data[31:24];
   assign wd[4] = w_data[39:32];
   assign wd[5] = w_data[47:40];
   assign wd[6] = w_data[55:48];
   assign wd[7] = w_data[63:56];

   wire [7:0] ad [0:7];
   assign ad[0] = a_data[7:0];
   assign ad[1] = a_data[15:8];
   assign ad[2] = a_data[23:16];
   assign ad[3] = a_data[31:24];
   assign ad[4] = a_data[39:32];
   assign ad[5] = a_data[47:40];
   assign ad[6] = a_data[55:48];
   assign ad[7] = a_data[63:56];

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
   // activation input gating (zeros injected while a_valid is low) + row skew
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

   //--------------------------------------------------------------------------
   // activation distribution (east shift) + MAC chain (south)
   //--------------------------------------------------------------------------
   wire [7:0] aw [0:7][0:7];        // a_west presented to PE(i,j)
   wire [AW-1:0] ps [0:8][0:7];     // partial sum bus (ps[0][*] == 0)

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_top
         assign ps[0][gj] = {AW{1'b0}};
      end
   endgenerate

   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_row
         assign aw[gi][0] = sk[gi];
         for (gj = 0; gj < 7; gj = gj + 1) begin : g_east
            reg [7:0] aer;
            always @(posedge clk) begin
               if (rst)     aer <= 8'd0;
               else if (en) aer <= aw[gi][gj];
            end
            assign aw[gi][gj+1] = aer;
         end
      end
   endgenerate

   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_prow
         for (gj = 0; gj < 8; gj = gj + 1) begin : g_pcol
            wire signed [7:0]  av = aw[gi][gj];
            wire signed [7:0]  wv = w[gi][gj];
            wire signed [15:0] pr = av * wv;
            wire [AW-1:0]      pext = {{(AW-16){pr[15]}}, pr};
            wire [AW-1:0]      pnext;
            if (gi == 0) begin : g_no_add
               assign pnext = pext;
            end
            else begin : g_add
               assign pnext = ps[gi][gj] + pext;
            end
            reg [AW-1:0] psr;
            always @(posedge clk) begin
               if (rst)     psr <= {AW{1'b0}};
               else if (en) psr <= pnext;
            end
            assign ps[gi+1][gj] = psr;
         end
      end
   endgenerate

   //--------------------------------------------------------------------------
   // output de-skew: column j delayed (7-j) compute cycles
   //--------------------------------------------------------------------------
   wire [AW-1:0] ccol [0:7];
   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_deskew
         if (gj == 7) begin : g_d0
            assign ccol[7] = ps[8][7];
         end
         else begin : g_dn
            reg [AW-1:0] dr [0:6-gj];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k <= 6 - gj; k = k + 1) dr[k] <= {AW{1'b0}};
               end
               else if (en) begin
                  dr[0] <= ps[8][gj];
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
