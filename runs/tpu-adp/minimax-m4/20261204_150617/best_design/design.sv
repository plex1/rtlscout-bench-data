// Weight-stationary matmul tile, row-aligned dot-product architecture.
//
// Cycle-accurate equivalent of the logikbench systolic tpu:
//   * weights: 8x64b shift register, row 0 loaded first-in
//   * activations: 14-deep 64b delay chain (advances only when !w_valid)
//   * each column j: C[m][j] = sum_i A[m][i]*B[i][j], computed when row m sits
//     at chain stage 13 (cycle m+14) and registered -> visible at cycle m+15
//   * c_valid = a_valid delayed 15 compute cycles
//
// c_data is only observed while c_valid is high, so rows that were never
// marked valid need not be zeroed.
module tpu
  (input          clk,
   input          rst,
   input          w_valid,
   input  [63:0]  w_data,
   input          a_valid,
   input  [63:0]  a_data,
   output         c_valid,
   output [255:0] c_data);

   // ---------------- weight shift register ----------------
   reg [511:0] wreg;
   always @(posedge clk) begin
      if (w_valid)
         wreg <= {wreg[447:0], w_data};
   end

   // ---------------- activation delay chain ----------------
   reg [14*64-1:0] achain;
   always @(posedge clk) begin
      if (!w_valid)
         achain <= {achain[13*64-1:0], a_data};
   end
   wire [63:0] arow = achain[13*64 +: 64];

   // ---------------- valid pipeline ----------------
   reg [14:0] vpipe;
   always @(posedge clk) begin
      if (rst)
         vpipe <= 15'b0;
      else if (!w_valid)
         vpipe <= {vpipe[13:0], a_valid};
   end
   assign c_valid = vpipe[14];

   // ---------------- dot products ----------------
   genvar i, j;
   generate
      for (j = 0; j < 8; j = j + 1) begin : g_col
         wire [127:0] p;
         for (i = 0; i < 8; i = i + 1) begin : g_p
            assign p[i*16 +: 16] =
                   $signed(arow[i*8 +: 8]) * $signed(wreg[i*64 + j*8 +: 8]);
         end
         wire signed [18:0] s01 = $signed(p[15:0])   + $signed(p[31:16]);
         wire signed [18:0] s23 = $signed(p[47:32])  + $signed(p[63:48]);
         wire signed [18:0] s45 = $signed(p[79:64])  + $signed(p[95:80]);
         wire signed [18:0] s67 = $signed(p[111:96]) + $signed(p[127:112]);
         wire signed [18:0] s03 = s01 + s23;
         wire signed [18:0] s47 = s45 + s67;
         wire signed [18:0] acc = s03 + s47;

         reg [18:0] creg;
         always @(posedge clk) creg <= acc;
         assign c_data[j*32 +: 32] = {{13{creg[18]}}, creg};
      end
   endgenerate

endmodule
