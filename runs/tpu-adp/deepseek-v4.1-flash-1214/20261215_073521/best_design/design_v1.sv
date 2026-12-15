// tpu: weight-stationary systolic matmul tile, folded formulation.
// c_data[j] at line t = dot(A_row[t-14], B[:,j]) with B loaded via 8-deep shift.
module tpu
  (input  logic         clk,
   input  logic         rst,
   input  logic         w_valid,
   input  logic [63:0]  w_data,
   input  logic         a_valid,
   input  logic [63:0]  a_data,
   output logic         c_valid,
   output logic [255:0] c_data);

   localparam int N = 8, DW = 8;

   // ---------------- weight shift chain (wsh[i] = row i of B) ----------------
   logic [63:0] wsh [0:7];
   always @(posedge clk) begin
      if (w_valid) begin
         wsh[0] <= w_data;
         for (int i = 1; i < 8; i++) wsh[i] <= wsh[i-1];
      end
   end

   // ---------------- activation delay line (15 stages) ----------------
   wire en = ~w_valid;
   logic [63:0] ad [0:14];
   always @(posedge clk) begin
      if (en) begin
         ad[0] <= a_data;
         for (int k = 1; k < 15; k++) ad[k] <= ad[k-1];
      end
   end

   // ---------------- valid pipeline ----------------
   logic [14:0] vp;
   always @(posedge clk) begin
      if (rst) vp <= 15'd0;
      else if (en) vp <= {vp[13:0], a_valid};
   end
   assign c_valid = vp[14];

   // ---------------- dot products ----------------
   wire [63:0] arow = ad[14];
   genvar j;
   generate
      for (j = 0; j < 8; j++) begin : g_col
         logic signed [15:0] p [0:7];
         genvar i;
         for (i = 0; i < 8; i++) begin : g_mul
            assign p[i] = $signed(arow[i*8 +: 8]) * $signed(wsh[i][j*8 +: 8]);
         end
         logic signed [16:0] s0, s1, s2, s3;
         logic signed [17:0] t0, t1;
         logic signed [18:0] sum;
         assign s0 = p[0] + p[1];
         assign s1 = p[2] + p[3];
         assign s2 = p[4] + p[5];
         assign s3 = p[6] + p[7];
         assign t0 = s0 + s1;
         assign t1 = s2 + s3;
         assign sum = t0 + t1;
         assign c_data[j*32 +: 32] = {{13{sum[18]}}, sum};
      end
   endgenerate

endmodule
