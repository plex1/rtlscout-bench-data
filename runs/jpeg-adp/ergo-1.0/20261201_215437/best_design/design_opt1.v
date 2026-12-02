// Optimized 2-D IDCT: narrowed multipliers + explicit truncating /256.
module jpeg_idct_2d
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [ 15:0]  inport_data0_i
    ,input  [ 15:0]  inport_data1_i
    ,input  [ 15:0]  inport_data2_i
    ,input  [ 15:0]  inport_data3_i
    ,input  [  2:0]  inport_idx_i
    ,output          outport_valid_o
    ,output [ 31:0]  outport_data_o
    ,output [  5:0]  outport_idx_o
);

wire          idct_x_valid_w;
wire [ 31:0]  idct_x_data_w;
wire [  5:0]  idct_x_idx_w;
wire          idct_x_accept_w;

jpeg_idct_x_opt
u_idct_x
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.img_end_i(img_end_i)
    ,.inport_valid_i(inport_valid_i)
    ,.inport_data0_i(inport_data0_i)
    ,.inport_data1_i(inport_data1_i)
    ,.inport_data2_i(inport_data2_i)
    ,.inport_data3_i(inport_data3_i)
    ,.inport_idx_i(inport_idx_i)
    ,.outport_valid_o(idct_x_valid_w)
    ,.outport_data_o(idct_x_data_w)
    ,.outport_idx_o(idct_x_idx_w)
);

wire          transpose_valid_w;
wire [ 31:0]  transpose_data0_w;
wire [ 31:0]  transpose_data1_w;
wire [ 31:0]  transpose_data2_w;
wire [ 31:0]  transpose_data3_w;
wire [  2:0]  transpose_idx_w;
wire          transpose_ready_w = 1'b1;

jpeg_idct_transpose
u_transpose
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.img_end_i(img_end_i)
    ,.inport_valid_i(idct_x_valid_w)
    ,.inport_data_i(idct_x_data_w)
    ,.inport_idx_i(idct_x_idx_w)
    ,.inport_accept_o(idct_x_accept_w)
    ,.outport_valid_o(transpose_valid_w)
    ,.outport_data0_o(transpose_data0_w)
    ,.outport_data1_o(transpose_data1_w)
    ,.outport_data2_o(transpose_data2_w)
    ,.outport_data3_o(transpose_data3_w)
    ,.outport_idx_o(transpose_idx_w)
    ,.outport_ready_i(transpose_ready_w)
);

jpeg_idct_y_opt
u_idct_y
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.img_end_i(img_end_i)
    ,.inport_valid_i(transpose_valid_w)
    ,.inport_data0_i(transpose_data0_w)
    ,.inport_data1_i(transpose_data1_w)
    ,.inport_data2_i(transpose_data2_w)
    ,.inport_data3_i(transpose_data3_w)
    ,.inport_idx_i(transpose_idx_w)
    ,.outport_valid_o(outport_valid_o)
    ,.outport_data_o(outport_data_o)
    ,.outport_idx_o(outport_idx_o)
);

endmodule

//-----------------------------------------------------------------
// 1-D IDCT pass, rows (narrowed). Same cycle behaviour as jpeg_idct_x.
//-----------------------------------------------------------------
module jpeg_idct_x_opt
#(
     parameter OUT_SHIFT        = 11
    ,parameter INPUT_WIDTH      = 16
)
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [15:0]   inport_data0_i
    ,input  [15:0]   inport_data1_i
    ,input  [15:0]   inport_data2_i
    ,input  [15:0]   inport_data3_i
    ,input  [2:0]    inport_idx_i
    ,output          outport_valid_o
    ,output [31:0]   outport_data_o
    ,output [5:0]    outport_idx_o
);

localparam signed [12:0] C1_16 = 4017;
localparam signed [12:0] C2_16 = 3784;
localparam signed [12:0] C3_16 = 3406;
localparam signed [12:0] C4_16 = 2896;
localparam signed [12:0] C5_16 = 2276;
localparam signed [12:0] C6_16 = 1567;
localparam signed [12:0] C7_16 = 799;

wire signed [15:0] block_in_0_1 = inport_data0_i;
wire signed [15:0] block_in_2_3 = inport_data1_i;
wire signed [15:0] block_in_4_5 = inport_data2_i;
wire signed [15:0] block_in_6_7 = inport_data3_i;

reg signed [16:0] i0;
reg signed [15:0] mul0_a, mul1_a, mul2_a, mul3_a;
reg signed [16:0] mul4_a;
reg signed [12:0] mul0_b, mul1_b, mul2_b, mul3_b, mul4_b;

always @ (posedge clk)
if (rst)
begin
    i0     <= 17'b0;
    mul0_a <= 16'b0;
    mul0_b <= 13'b0;
    mul1_a <= 16'b0;
    mul1_b <= 13'b0;
    mul2_a <= 16'b0;
    mul2_b <= 13'b0;
    mul3_a <= 16'b0;
    mul3_b <= 13'b0;
    mul4_a <= 17'b0;
    mul4_b <= 13'b0;
end
else
begin
    case (inport_idx_i)
    3'd0: begin i0 <= block_in_0_1 + block_in_4_5; mul0_a <= block_in_2_3; mul0_b <= C2_16; mul1_a <= block_in_6_7; mul1_b <= C6_16; end
    3'd1: begin mul0_a <= block_in_0_1; mul0_b <= C1_16; mul1_a <= block_in_6_7; mul1_b <= C7_16; mul2_a <= block_in_4_5; mul2_b <= C5_16; mul3_a <= block_in_2_3; mul3_b <= C3_16; mul4_a <= i0; mul4_b <= C4_16; end
    3'd2: begin i0 <= block_in_0_1 - block_in_4_5; end
    3'd3: begin mul0_a <= block_in_0_1; mul0_b <= C7_16; mul1_a <= block_in_6_7; mul1_b <= C1_16; mul2_a <= block_in_4_5; mul2_b <= C3_16; mul3_a <= block_in_2_3; mul3_b <= C5_16; end
    3'd4: begin mul0_a <= block_in_0_1; mul0_b <= C7_16; mul1_a <= block_in_6_7; mul1_b <= C1_16; mul2_a <= block_in_4_5; mul2_b <= C3_16; mul3_a <= block_in_2_3; mul3_b <= C5_16; end
    3'd5: begin mul0_a <= block_in_2_3; mul0_b <= C6_16; mul1_a <= block_in_6_7; mul1_b <= C2_16; mul4_a <= i0; mul4_b <= C4_16; end
    default: ;
    endcase
end

wire signed [28:0] prod0_w = mul0_a * mul0_b;
wire signed [28:0] prod1_w = mul1_a * mul1_b;
wire signed [28:0] prod2_w = mul2_a * mul2_b;
wire signed [28:0] prod3_w = mul3_a * mul3_b;
wire signed [29:0] prod4_w = mul4_a * mul4_b;

reg signed [31:0] mul0_q, mul1_q, mul2_q, mul3_q, mul4_q;
always @ (posedge clk)
if (rst)
begin
    mul0_q <= 32'b0; mul1_q <= 32'b0; mul2_q <= 32'b0; mul3_q <= 32'b0; mul4_q <= 32'b0;
end
else
begin
    mul0_q <= prod0_w; mul1_q <= prod1_w; mul2_q <= prod2_w; mul3_q <= prod3_w; mul4_q <= prod4_w;
end

reg signed [31:0] mul0, mul1, mul2, mul3, mul4;
always @ (posedge clk)
if (rst)
begin
    mul0 <= 32'b0; mul1 <= 32'b0; mul2 <= 32'b0; mul3 <= 32'b0; mul4 <= 32'b0;
end
else
begin
    mul0 <= mul0_q; mul1 <= mul1_q; mul2 <= mul2_q; mul3 <= mul3_q; mul4 <= mul4_q;
end

reg        out_stg0_valid_q;
reg [2:0]  out_stg0_idx_q;
always @ (posedge clk)
if (rst) begin out_stg0_valid_q <= 1'b0; out_stg0_idx_q <= 3'b0; end
else begin out_stg0_valid_q <= inport_valid_i; out_stg0_idx_q <= inport_idx_i; end

reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;
always @ (posedge clk)
if (rst) begin out_stg1_valid_q <= 1'b0; out_stg1_idx_q <= 3'b0; end
else begin out_stg1_valid_q <= out_stg0_valid_q; out_stg1_idx_q <= out_stg0_idx_q; end

reg        out_stg2_valid_q;
reg [2:0]  out_stg2_idx_q;
always @ (posedge clk)
if (rst) begin out_stg2_valid_q <= 1'b0; out_stg2_idx_q <= 3'b0; end
else begin out_stg2_valid_q <= out_stg1_valid_q; out_stg2_idx_q <= out_stg1_idx_q; end

reg signed [31:0] o_s5, o_s6, o_s7;
reg signed [31:0] o_t0, o_t1, o_t2, o_t3, o_t4, o_t5, o_t6, o_t7;
reg signed [31:0] o_t6_5, o_t5_6;

wire signed [31:0] s5_prod_w = ((o_t6_5 <<< 7) + (o_t6_5 <<< 5)) + ((o_t6_5 <<< 4) + (o_t6_5 <<< 2) + o_t6_5);
wire signed [31:0] s6_prod_w = ((o_t5_6 <<< 7) + (o_t5_6 <<< 5)) + ((o_t5_6 <<< 4) + (o_t5_6 <<< 2) + o_t5_6);
wire signed [31:0] s5_div_w  = (s5_prod_w + (s5_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] s6_div_w  = (s6_prod_w + (s6_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;

always @ (posedge clk)
if (rst)
begin
    o_s5 <= 32'b0; o_s6 <= 32'b0; o_s7 <= 32'b0;
    o_t0 <= 32'b0; o_t1 <= 32'b0; o_t2 <= 32'b0; o_t3 <= 32'b0;
    o_t4 <= 32'b0; o_t5 <= 32'b0; o_t6 <= 32'b0; o_t7 <= 32'b0;
    o_t6_5 <= 32'b0; o_t5_6 <= 32'b0;
end
else
begin
    case (out_stg2_idx_q)
    3'd0: begin o_t3 <= mul0 + mul1; end
    3'd1: begin o_s7 <= mul0 + mul1; o_s6 <= mul2 + mul3; o_t0 <= mul4; end
    3'd2: begin o_t0 <= o_t0 + o_t3; o_t3 <= o_t0 - o_t3; o_t7 <= o_s6 + o_s7; end
    3'd3: begin o_t4 <= (mul0 - mul1) + (mul2 - mul3); end
    3'd4: begin o_t0 <= mul0 - mul1; o_s5 <= mul2 - mul3; end
    3'd5: begin o_t3 <= mul0 - mul1; o_t4 <= mul4; o_t5 <= o_t0 - o_s5; o_t6 <= o_s7 - o_s6; end
    3'd6: begin o_t1 <= o_t4 + o_t3; o_t2 <= o_t4 - o_t3; o_t6_5 <= o_t6 - o_t5; o_t5_6 <= o_t5 + o_t6; end
    default: begin o_s5 <= s5_div_w; o_s6 <= s6_div_w; end
    endcase
end

reg        out_stg3_valid_q;
reg [2:0]  out_stg3_idx_q;
always @ (posedge clk)
if (rst) begin out_stg3_valid_q <= 1'b0; out_stg3_idx_q <= 3'b0; end
else begin out_stg3_valid_q <= out_stg2_valid_q; out_stg3_idx_q <= out_stg2_idx_q; end

reg signed [31:0] block_out[0:7];
reg signed [31:0] block_out_tmp;
always @ (posedge clk)
if (rst)
begin
    block_out[0] <= 32'b0; block_out[1] <= 32'b0; block_out[2] <= 32'b0; block_out[3] <= 32'b0;
    block_out[4] <= 32'b0; block_out[5] <= 32'b0; block_out[6] <= 32'b0; block_out[7] <= 32'b0;
    block_out_tmp <= 32'b0;
end
else if (out_stg3_valid_q)
begin
    if (out_stg3_idx_q == 3'd3)
    begin
        block_out[0] <= ((o_t0 + o_t7) >>> OUT_SHIFT);
        block_out_tmp <= ((o_t0 - o_t7) >>> OUT_SHIFT);
        block_out[3] <= ((o_t3 + o_t4) >>> OUT_SHIFT);
        block_out[4] <= ((o_t3 - o_t4) >>> OUT_SHIFT);
    end
    if (out_stg3_idx_q == 3'd6)
        block_out[7] <= block_out_tmp;
    if (out_stg3_idx_q == 3'd7)
    begin
        block_out[2] <= ((o_t2 + o_s5) >>> OUT_SHIFT);
        block_out[5] <= ((o_t2 - o_s5) >>> OUT_SHIFT);
        block_out[1] <= ((o_t1 + o_s6) >>> OUT_SHIFT);
        block_out[6] <= ((o_t1 - o_s6) >>> OUT_SHIFT);
    end
end

reg [7:0] valid_q;
always @ (posedge clk)
if (rst) valid_q <= 8'b0;
else if (img_start_i) valid_q <= 8'b0;
else valid_q <= {valid_q[6:0], out_stg3_valid_q};

reg [5:0] ptr_q;
always @ (posedge clk)
if (rst) ptr_q <= 6'd0;
else if (img_start_i) ptr_q <= 6'd0;
else if (outport_valid_o) ptr_q <= ptr_q + 6'd1;

assign outport_valid_o = valid_q[6];
assign outport_data_o  = block_out[ptr_q[2:0]];
assign outport_idx_o   = ptr_q;

endmodule

//-----------------------------------------------------------------
// 1-D IDCT pass, columns (narrowed). Same cycle behaviour as jpeg_idct_y.
//-----------------------------------------------------------------
module jpeg_idct_y_opt
#(
     parameter OUT_SHIFT        = 15
    ,parameter INPUT_WIDTH      = 32
)
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [31:0]   inport_data0_i
    ,input  [31:0]   inport_data1_i
    ,input  [31:0]   inport_data2_i
    ,input  [31:0]   inport_data3_i
    ,input  [2:0]    inport_idx_i
    ,output          outport_valid_o
    ,output [31:0]   outport_data_o
    ,output [5:0]    outport_idx_o
);

localparam signed [12:0] C1_16 = 4017;
localparam signed [12:0] C2_16 = 3784;
localparam signed [12:0] C3_16 = 3406;
localparam signed [12:0] C4_16 = 2896;
localparam signed [12:0] C5_16 = 2276;
localparam signed [12:0] C6_16 = 1567;
localparam signed [12:0] C7_16 = 799;

// x-pass results are 22-bit signed values sign-extended to 32 bits.
wire signed [21:0] block_in_0_1 = inport_data0_i[21:0];
wire signed [21:0] block_in_2_3 = inport_data1_i[21:0];
wire signed [21:0] block_in_4_5 = inport_data2_i[21:0];
wire signed [21:0] block_in_6_7 = inport_data3_i[21:0];

reg signed [20:0] i0;
reg signed [21:0] mul0_a, mul1_a, mul2_a, mul3_a;
reg signed [20:0] mul4_a;
reg signed [12:0] mul0_b, mul1_b, mul2_b, mul3_b, mul4_b;

always @ (posedge clk)
if (rst)
begin
    i0     <= 21'b0;
    mul0_a <= 22'b0; mul0_b <= 13'b0;
    mul1_a <= 22'b0; mul1_b <= 13'b0;
    mul2_a <= 22'b0; mul2_b <= 13'b0;
    mul3_a <= 22'b0; mul3_b <= 13'b0;
    mul4_a <= 21'b0; mul4_b <= 13'b0;
end
else
begin
    case (inport_idx_i)
    3'd0: begin i0 <= block_in_0_1 + block_in_4_5; mul0_a <= block_in_2_3; mul0_b <= C2_16; mul1_a <= block_in_6_7; mul1_b <= C6_16; end
    3'd1: begin mul0_a <= block_in_0_1; mul0_b <= C1_16; mul1_a <= block_in_6_7; mul1_b <= C7_16; mul2_a <= block_in_4_5; mul2_b <= C5_16; mul3_a <= block_in_2_3; mul3_b <= C3_16; mul4_a <= i0; mul4_b <= C4_16; end
    3'd2: begin i0 <= block_in_0_1 - block_in_4_5; end
    3'd3: begin mul0_a <= block_in_0_1; mul0_b <= C7_16; mul1_a <= block_in_6_7; mul1_b <= C1_16; mul2_a <= block_in_4_5; mul2_b <= C3_16; mul3_a <= block_in_2_3; mul3_b <= C5_16; end
    3'd4: begin mul0_a <= block_in_0_1; mul0_b <= C7_16; mul1_a <= block_in_6_7; mul1_b <= C1_16; mul2_a <= block_in_4_5; mul2_b <= C3_16; mul3_a <= block_in_2_3; mul3_b <= C5_16; end
    3'd5: begin mul0_a <= block_in_2_3; mul0_b <= C6_16; mul1_a <= block_in_6_7; mul1_b <= C2_16; mul4_a <= i0; mul4_b <= C4_16; end
    default: ;
    endcase
end

wire signed [34:0] prod0_w = mul0_a * mul0_b;
wire signed [34:0] prod1_w = mul1_a * mul1_b;
wire signed [34:0] prod2_w = mul2_a * mul2_b;
wire signed [34:0] prod3_w = mul3_a * mul3_b;
wire signed [33:0] prod4_w = mul4_a * mul4_b;

reg signed [31:0] mul0_q, mul1_q, mul2_q, mul3_q, mul4_q;
always @ (posedge clk)
if (rst)
begin
    mul0_q <= 32'b0; mul1_q <= 32'b0; mul2_q <= 32'b0; mul3_q <= 32'b0; mul4_q <= 32'b0;
end
else
begin
    mul0_q <= prod0_w[31:0]; mul1_q <= prod1_w[31:0]; mul2_q <= prod2_w[31:0]; mul3_q <= prod3_w[31:0]; mul4_q <= prod4_w[31:0];
end

reg signed [31:0] mul0, mul1, mul2, mul3, mul4;
always @ (posedge clk)
if (rst)
begin
    mul0 <= 32'b0; mul1 <= 32'b0; mul2 <= 32'b0; mul3 <= 32'b0; mul4 <= 32'b0;
end
else
begin
    mul0 <= mul0_q; mul1 <= mul1_q; mul2 <= mul2_q; mul3 <= mul3_q; mul4 <= mul4_q;
end

reg        out_stg0_valid_q;
reg [2:0]  out_stg0_idx_q;
always @ (posedge clk)
if (rst) begin out_stg0_valid_q <= 1'b0; out_stg0_idx_q <= 3'b0; end
else begin out_stg0_valid_q <= inport_valid_i; out_stg0_idx_q <= inport_idx_i; end

reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;
always @ (posedge clk)
if (rst) begin out_stg1_valid_q <= 1'b0; out_stg1_idx_q <= 3'b0; end
else begin out_stg1_valid_q <= out_stg0_valid_q; out_stg1_idx_q <= out_stg0_idx_q; end

reg        out_stg2_valid_q;
reg [2:0]  out_stg2_idx_q;
always @ (posedge clk)
if (rst) begin out_stg2_valid_q <= 1'b0; out_stg2_idx_q <= 3'b0; end
else begin out_stg2_valid_q <= out_stg1_valid_q; out_stg2_idx_q <= out_stg1_idx_q; end

reg signed [31:0] o_s5, o_s6, o_s7;
reg signed [31:0] o_t0, o_t1, o_t2, o_t3, o_t4, o_t5, o_t6, o_t7;
reg signed [31:0] o_t6_5, o_t5_6;

wire signed [31:0] s5_prod_w = ((o_t6_5 <<< 7) + (o_t6_5 <<< 5)) + ((o_t6_5 <<< 4) + (o_t6_5 <<< 2) + o_t6_5);
wire signed [31:0] s6_prod_w = ((o_t5_6 <<< 7) + (o_t5_6 <<< 5)) + ((o_t5_6 <<< 4) + (o_t5_6 <<< 2) + o_t5_6);
wire signed [31:0] s5_div_w  = (s5_prod_w + (s5_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] s6_div_w  = (s6_prod_w + (s6_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;

always @ (posedge clk)
if (rst)
begin
    o_s5 <= 32'b0; o_s6 <= 32'b0; o_s7 <= 32'b0;
    o_t0 <= 32'b0; o_t1 <= 32'b0; o_t2 <= 32'b0; o_t3 <= 32'b0;
    o_t4 <= 32'b0; o_t5 <= 32'b0; o_t6 <= 32'b0; o_t7 <= 32'b0;
    o_t6_5 <= 32'b0; o_t5_6 <= 32'b0;
end
else
begin
    case (out_stg2_idx_q)
    3'd0: begin o_t3 <= mul0 + mul1; end
    3'd1: begin o_s7 <= mul0 + mul1; o_s6 <= mul2 + mul3; o_t0 <= mul4; end
    3'd2: begin o_t0 <= o_t0 + o_t3; o_t3 <= o_t0 - o_t3; o_t7 <= o_s6 + o_s7; end
    3'd3: begin o_t4 <= (mul0 - mul1) + (mul2 - mul3); end
    3'd4: begin o_t0 <= mul0 - mul1; o_s5 <= mul2 - mul3; end
    3'd5: begin o_t3 <= mul0 - mul1; o_t4 <= mul4; o_t5 <= o_t0 - o_s5; o_t6 <= o_s7 - o_s6; end
    3'd6: begin o_t1 <= o_t4 + o_t3; o_t2 <= o_t4 - o_t3; o_t6_5 <= o_t6 - o_t5; o_t5_6 <= o_t5 + o_t6; end
    default: begin o_s5 <= s5_div_w; o_s6 <= s6_div_w; end
    endcase
end

reg        out_stg3_valid_q;
reg [2:0]  out_stg3_idx_q;
always @ (posedge clk)
if (rst) begin out_stg3_valid_q <= 1'b0; out_stg3_idx_q <= 3'b0; end
else begin out_stg3_valid_q <= out_stg2_valid_q; out_stg3_idx_q <= out_stg2_idx_q; end

reg signed [31:0] block_out[0:7];
reg signed [31:0] block_out_tmp;
always @ (posedge clk)
if (rst)
begin
    block_out[0] <= 32'b0; block_out[1] <= 32'b0; block_out[2] <= 32'b0; block_out[3] <= 32'b0;
    block_out[4] <= 32'b0; block_out[5] <= 32'b0; block_out[6] <= 32'b0; block_out[7] <= 32'b0;
    block_out_tmp <= 32'b0;
end
else if (out_stg3_valid_q)
begin
    if (out_stg3_idx_q == 3'd3)
    begin
        block_out[0] <= ((o_t0 + o_t7) >>> OUT_SHIFT);
        block_out_tmp <= ((o_t0 - o_t7) >>> OUT_SHIFT);
        block_out[3] <= ((o_t3 + o_t4) >>> OUT_SHIFT);
        block_out[4] <= ((o_t3 - o_t4) >>> OUT_SHIFT);
    end
    if (out_stg3_idx_q == 3'd6)
        block_out[7] <= block_out_tmp;
    if (out_stg3_idx_q == 3'd7)
    begin
        block_out[2] <= ((o_t2 + o_s5) >>> OUT_SHIFT);
        block_out[5] <= ((o_t2 - o_s5) >>> OUT_SHIFT);
        block_out[1] <= ((o_t1 + o_s6) >>> OUT_SHIFT);
        block_out[6] <= ((o_t1 - o_s6) >>> OUT_SHIFT);
    end
end

reg [7:0] valid_q;
always @ (posedge clk)
if (rst) valid_q <= 8'b0;
else if (img_start_i) valid_q <= 8'b0;
else valid_q <= {valid_q[6:0], out_stg3_valid_q};

reg [5:0] ptr_q;
always @ (posedge clk)
if (rst) ptr_q <= 6'd0;
else if (img_start_i) ptr_q <= 6'd0;
else if (outport_valid_o) ptr_q <= ptr_q + 6'd1;

assign outport_valid_o = valid_q[6];
assign outport_data_o  = block_out[ptr_q[2:0]];

function [5:0] ptr_conv;
    input [5:0] idx;
begin
    ptr_conv = {idx[2:0], idx[5:3]};
end
endfunction
assign outport_idx_o = ptr_conv(ptr_q);

endmodule