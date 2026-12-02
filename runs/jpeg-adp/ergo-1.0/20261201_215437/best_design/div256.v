// signed (x*181)/256, x 32-bit signed wrap, truncating toward zero
// 181 = 128 + 32 + 16 + 4 + 1
module scale181_256
(
    input  signed [31:0] x,
    output signed [31:0] y
);
wire signed [31:0] p0 = x <<< 7;
wire signed [31:0] p1 = x <<< 5;
wire signed [31:0] p2 = x <<< 4;
wire signed [31:0] p3 = x <<< 2;
wire signed [31:0] prod = p0 + p1 + p2 + p3 + x;
wire signed [31:0] bias = prod[31] ? 32'sd255 : 32'sd0;
assign y = (prod + bias) >>> 8;
endmodule