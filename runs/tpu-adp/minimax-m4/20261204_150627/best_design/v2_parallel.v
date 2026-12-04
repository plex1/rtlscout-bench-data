// V2: flat architecture. A row is delayed by 15 compute cycles, then C = A*B is
// computed combinationally per column with an 8-input adder tree.
module tpu (
  input clk,
  input rst,
  input w_valid,
  input [63:0] w_data,
  input a_valid,
  input [63:0] a_data,
  output c_valid,
  output [255:0] c_data
);
  localparam LAT = 15;
  wire en = ~w_valid;
  integer k;

  // weights
  reg [511:0] wr;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (k = 1; k < 8; k = k + 1) wr[k*64 +: 64] <= wr[(k-1)*64 +: 64];
  end

  // activation delay line
  wire [63:0] ain = a_valid ? a_data : 64'd0;
  reg [959:0] ad;
  always @(posedge clk) if (en) begin
    ad[63:0] <= ain;
    for (k = 1; k < LAT; k = k + 1) ad[k*64 +: 64] <= ad[(k-1)*64 +: 64];
  end
  wire [63:0] A = ad[(LAT-1)*64 +: 64];

  genvar i, j;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_col
      wire signed [15:0] p [0:7];
      for (i = 0; i < 8; i = i + 1) begin : g_p
        assign p[i] = $signed(A[i*8 +: 8]) * $signed(wr[(i*64 + j*8) +: 8]);
      end
      wire signed [16:0] s01 = p[0] + p[1];
      wire signed [16:0] s23 = p[2] + p[3];
      wire signed [16:0] s45 = p[4] + p[5];
      wire signed [16:0] s67 = p[6] + p[7];
      wire signed [17:0] s0123 = s01 + s23;
      wire signed [17:0] s4567 = s45 + s67;
      wire signed [18:0] acc = s0123 + s4567;
      assign c_data[j*32 +: 32] = {{13{acc[18]}}, acc};
    end
  endgenerate

  reg [LAT-1:0] vp;
  always @(posedge clk) begin
    if (rst) vp <= {LAT{1'b0}};
    else if (en) vp <= {vp[LAT-2:0], a_valid};
  end
  assign c_valid = vp[LAT-1];

endmodule
