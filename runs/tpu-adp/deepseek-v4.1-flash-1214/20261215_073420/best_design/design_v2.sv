//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
//  * 19-bit accumulator (max |C| = 8*128*128 = 131072), sign extended to 32b
//    only at the output.
//  * Activation rows are delayed and broadcast to every column instead of
//    flowing west->east, and the result needs no output de-skew network.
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

   localparam DW   = 8;
   localparam ACCW = 19;

   wire ld = w_valid;
   wire en = ~w_valid;

   integer i, j;

   //##########################################################################
   // Weights: 8x8, shift south (down) one row per ld cycle.
   //##########################################################################
   reg [7:0] w [0:7][0:7];
   always @(posedge clk) begin
      if (rst) begin
         for (i = 0; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             w[i][j] <= 8'd0;
      end
      else if (ld) begin
         w[0][0] <= w_data[7:0];
         w[0][1] <= w_data[15:8];
         w[0][2] <= w_data[23:16];
         w[0][3] <= w_data[31:24];
         w[0][4] <= w_data[39:32];
         w[0][5] <= w_data[47:40];
         w[0][6] <= w_data[55:48];
         w[0][7] <= w_data[63:56];
         for (i = 1; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             w[i][j] <= w[i-1][j];
      end
   end

   //##########################################################################
   // Activation delay.
   //   base: 7-stage 64-bit shift register  -> delay 6 at the top stage
   //   row i: i extra 8-bit registers       -> total delay 6+i
   // Zeros are injected while a_valid is low.
   //##########################################################################
   reg  [447:0] abase;
   always @(posedge clk) begin
      if (rst)      abase <= 448'd0;
      else if (en)  abase <= {abase[383:0], (a_data & {64{a_valid}})};
   end
   wire [63:0] ab5 = abase[447:384];   // whole row delayed 6 cycles

   wire [7:0] arow [0:7];

   assign arow[0] = ab5[7:0];

   reg [7:0] r1;
   always @(posedge clk) if (rst) r1 <= 8'd0; else if (en) r1 <= ab5[15:8];
   assign arow[1] = r1;

   reg [15:0] r2;
   always @(posedge clk) if (rst) r2 <= 16'd0; else if (en) r2 <= {r2[7:0], ab5[23:16]};
   assign arow[2] = r2[15:8];

   reg [23:0] r3;
   always @(posedge clk) if (rst) r3 <= 24'd0; else if (en) r3 <= {r3[15:0], ab5[31:24]};
   assign arow[3] = r3[23:16];

   reg [31:0] r4;
   always @(posedge clk) if (rst) r4 <= 32'd0; else if (en) r4 <= {r4[23:0], ab5[39:32]};
   assign arow[4] = r4[31:24];

   reg [39:0] r5;
   always @(posedge clk) if (rst) r5 <= 40'd0; else if (en) r5 <= {r5[31:0], ab5[47:40]};
   assign arow[5] = r5[39:32];

   reg [47:0] r6;
   always @(posedge clk) if (rst) r6 <= 48'd0; else if (en) r6 <= {r6[39:0], ab5[55:48]};
   assign arow[6] = r6[47:40];

   reg [55:0] r7;
   always @(posedge clk) if (rst) r7 <= 56'd0; else if (en) r7 <= {r7[47:0], ab5[63:56]};
   assign arow[7] = r7[55:48];

   //##########################################################################
   // Column accumulate chains (sum flows south).
   //##########################################################################
   function automatic signed [ACCW-1:0] mac
     (input [7:0] a, input [7:0] b);
      reg signed [15:0] p;
      begin
         p   = $signed(a) * $signed(b);
         mac = $signed({{(ACCW-16){p[15]}}, p});
      end
   endfunction

   reg signed [ACCW-1:0] ps [0:7][0:7];
   always @(posedge clk) begin
      if (rst) begin
         for (i = 0; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             ps[i][j] <= {ACCW{1'b0}};
      end
      else if (en) begin
         for (j = 0; j < 8; j = j + 1) begin
            ps[0][j] <= mac(arow[0], w[0][j]);
            for (i = 1; i < 8; i = i + 1)
              ps[i][j] <= ps[i-1][j] + mac(arow[i], w[i][j]);
         end
      end
   end

   //##########################################################################
   // Output (sign extended to 32b).
   //##########################################################################
   wire [ACCW-1:0] c0 = ps[7][0];
   wire [ACCW-1:0] c1 = ps[7][1];
   wire [ACCW-1:0] c2 = ps[7][2];
   wire [ACCW-1:0] c3 = ps[7][3];
   wire [ACCW-1:0] c4 = ps[7][4];
   wire [ACCW-1:0] c5 = ps[7][5];
   wire [ACCW-1:0] c6 = ps[7][6];
   wire [ACCW-1:0] c7 = ps[7][7];

   assign c_data[31:0]    = {{(32-ACCW){c0[ACCW-1]}}, c0};
   assign c_data[63:32]   = {{(32-ACCW){c1[ACCW-1]}}, c1};
   assign c_data[95:64]   = {{(32-ACCW){c2[ACCW-1]}}, c2};
   assign c_data[127:96]  = {{(32-ACCW){c3[ACCW-1]}}, c3};
   assign c_data[159:128] = {{(32-ACCW){c4[ACCW-1]}}, c4};
   assign c_data[191:160] = {{(32-ACCW){c5[ACCW-1]}}, c5};
   assign c_data[223:192] = {{(32-ACCW){c6[ACCW-1]}}, c6};
   assign c_data[255:224] = {{(32-ACCW){c7[ACCW-1]}}, c7};

   //##########################################################################
   // Valid pipeline: c_valid is a_valid delayed 14 compute cycles.
   //##########################################################################
   reg [14:0] vpipe;
   always @(posedge clk) begin
      if (rst)      vpipe <= 15'd0;
      else if (en)  vpipe <= {vpipe[13:0], a_valid};
   end
   assign c_valid = vpipe[14];

endmodule
