//-----------------------------------------------------------------
// jpeg_idct_2d — full 8x8 2-D IDCT (based on ultraembedded/core_jpeg,
// Apache 2.0). Optimized: shared 1-D core, narrow datapaths,
// shift-chain double-buffered corner turn, fast trunc-div.
//-----------------------------------------------------------------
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

jpeg_idct_x
u_idct_x
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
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
wire [ 19:0]  transpose_data0_w;
wire [ 19:0]  transpose_data1_w;
wire [ 19:0]  transpose_data2_w;
wire [ 19:0]  transpose_data3_w;
wire [  2:0]  transpose_idx_w;

jpeg_idct_transpose
u_transpose
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.inport_valid_i(idct_x_valid_w)
    ,.inport_data_i(idct_x_data_w[19:0])
    ,.inport_idx_i(idct_x_idx_w)
    ,.outport_valid_o(transpose_valid_w)
    ,.outport_data0_o(transpose_data0_w)
    ,.outport_data1_o(transpose_data1_w)
    ,.outport_data2_o(transpose_data2_w)
    ,.outport_data3_o(transpose_data3_w)
    ,.outport_idx_o(transpose_idx_w)
);

jpeg_idct_y
u_idct_y
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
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
// Row pass wrapper: sign-extend 16-bit inputs, OUT_SHIFT=11.
//-----------------------------------------------------------------
module jpeg_idct_x
(
     input           clk
    ,input           rst
    ,input           img_start_i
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

jpeg_idct_core #(.OUT_SHIFT(11), .IN_W(17), .OUT_W(20)) u_core
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.inport_valid_i(inport_valid_i)
    ,.inport_data0_i({{16{inport_data0_i[15]}}, inport_data0_i})
    ,.inport_data1_i({{16{inport_data1_i[15]}}, inport_data1_i})
    ,.inport_data2_i({{16{inport_data2_i[15]}}, inport_data2_i})
    ,.inport_data3_i({{16{inport_data3_i[15]}}, inport_data3_i})
    ,.inport_idx_i(inport_idx_i)
    ,.outport_valid_o(outport_valid_o)
    ,.outport_data_o(outport_data_o)
    ,.outport_idx_o(outport_idx_o)
);

endmodule

//-----------------------------------------------------------------
// Column pass wrapper: OUT_SHIFT=15, un-transpose idx permutation.
// Inputs are 20-bit signed (x-pass outputs are bounded by 2^19).
//-----------------------------------------------------------------
module jpeg_idct_y
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           inport_valid_i
    ,input  [ 19:0]  inport_data0_i
    ,input  [ 19:0]  inport_data1_i
    ,input  [ 19:0]  inport_data2_i
    ,input  [ 19:0]  inport_data3_i
    ,input  [  2:0]  inport_idx_i
    ,output          outport_valid_o
    ,output [ 31:0]  outport_data_o
    ,output [  5:0]  outport_idx_o
);

wire [5:0] idx_w;

jpeg_idct_core #(.OUT_SHIFT(15), .IN_W(21), .OUT_W(17)) u_core
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.inport_valid_i(inport_valid_i)
    ,.inport_data0_i({{12{inport_data0_i[19]}}, inport_data0_i})
    ,.inport_data1_i({{12{inport_data1_i[19]}}, inport_data1_i})
    ,.inport_data2_i({{12{inport_data2_i[19]}}, inport_data2_i})
    ,.inport_data3_i({{12{inport_data3_i[19]}}, inport_data3_i})
    ,.inport_idx_i(inport_idx_i)
    ,.outport_valid_o(outport_valid_o)
    ,.outport_data_o(outport_data_o)
    ,.outport_idx_o(idx_w)
);

assign outport_idx_o = {idx_w[2:0], idx_w[5:3]};

endmodule

//-----------------------------------------------------------------
// Shared 1-D IDCT core (AAN-style factorization, 5 time-shared
// multipliers, 8-beat schedule). Exact original timing/behavior.
// IN_W: width of input samples (incl. sign); products/sums keep
// 32-bit wrap-around semantics. OUT_W: width of shifted outputs.
//-----------------------------------------------------------------
module jpeg_idct_core
#(
     parameter OUT_SHIFT = 11
    ,parameter IN_W      = 17
    ,parameter OUT_W     = 20
)
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           inport_valid_i
    ,input  [ 31:0]  inport_data0_i
    ,input  [ 31:0]  inport_data1_i
    ,input  [ 31:0]  inport_data2_i
    ,input  [ 31:0]  inport_data3_i
    ,input  [  2:0]  inport_idx_i
    ,output          outport_valid_o
    ,output [ 31:0]  outport_data_o
    ,output [  5:0]  outport_idx_o
);

wire signed [IN_W-1:0] block_in_0_1 = inport_data0_i[IN_W-1:0];
wire signed [IN_W-1:0] block_in_2_3 = inport_data1_i[IN_W-1:0];
wire signed [IN_W-1:0] block_in_4_5 = inport_data2_i[IN_W-1:0];
wire signed [IN_W-1:0] block_in_6_7 = inport_data3_i[IN_W-1:0];

reg signed [IN_W-1:0] i0;
reg signed [IN_W-1:0] mul0_a;
reg signed [IN_W-1:0] mul1_a;
reg signed [IN_W-1:0] mul2_a;
reg signed [IN_W-1:0] mul3_a;
reg signed [IN_W-1:0] mul4_a;
reg [2:0] mul0_k;
reg [2:0] mul1_k;
reg [2:0] mul2_k;
reg [2:0] mul3_k;
reg [2:0] mul4_k;

// Constant multiply by C1..C7, exact mod 2^32, balanced adder trees.
// 64-bit input forces a wide context so shifted terms never truncate;
// only the low 32 bits of the result matter.
function [63:0] cmul;
    input [63:0] x;
    input [2:0]  k;
    reg [63:0] xx;
    reg [63:0] a, b, c, d, e, f;
    reg [63:0] ab, cd, ef;
begin
    xx = x;
    a = 64'b0; b = 64'b0; c = 64'b0; d = 64'b0; e = 64'b0; f = 64'b0;
    case (k)
    3'd0: begin // 4017 = 4096 - 64 - 16 + 1
        a =  (xx << 12); b = -(xx << 6);
        c = -(xx << 4);  d =  xx;
    end
    3'd1: begin // 3784 = 4096 - 256 - 64 + 8
        a =  (xx << 12); b = -(xx << 8);
        c = -(xx << 6);  d =  (xx << 3);
    end
    3'd2: begin // 3406 = 2048 + 1024 + 256 + 64 + 16 - 2
        a =  (xx << 11); b =  (xx << 10);
        c =  (xx << 8);  d =  (xx << 6);
        e =  (xx << 4);  f = -(xx << 1);
    end
    3'd3: begin // 2896 = 2048 + 512 + 256 + 64 + 16
        a =  (xx << 11); b =  (xx << 9);
        c =  (xx << 8);  d =  (xx << 6);
        e =  (xx << 4);
    end
    3'd4: begin // 2276 = 2048 + 256 - 32 + 4
        a =  (xx << 11); b =  (xx << 8);
        c = -(xx << 5);  d =  (xx << 2);
    end
    3'd5: begin // 1567 = 1024 + 512 + 32 - 1
        a =  (xx << 10); b =  (xx << 9);
        c =  (xx << 5);  d = -xx;
    end
    default: begin // 799 = 512 + 256 + 32 - 1
        a =  (xx << 9);  b =  (xx << 8);
        c =  (xx << 5);  d = -xx;
    end
    endcase
    ab = a + b;
    cd = c + d;
    ef = e + f;
    cmul = (ab + cd) + ef;
end
endfunction

always @ (posedge clk )
if (rst)
begin
    i0     <= 0;
    mul0_a <= 0;
    mul1_a <= 0;
    mul2_a <= 0;
    mul3_a <= 0;
    mul4_a <= 0;
    mul0_k <= 3'd0;
    mul1_k <= 3'd0;
    mul2_k <= 3'd0;
    mul3_k <= 3'd0;
    mul4_k <= 3'd0;
end
else
begin
    case (inport_idx_i)
    3'd0:
    begin
        i0     <= block_in_0_1 + block_in_4_5;
        mul0_a <= block_in_2_3;
        mul0_k <= 3'd1; // C2
        mul1_a <= block_in_6_7;
        mul1_k <= 3'd5; // C6
    end
    3'd1:
    begin
        mul0_a <= block_in_0_1;
        mul0_k <= 3'd0; // C1
        mul1_a <= block_in_6_7;
        mul1_k <= 3'd6; // C7
        mul2_a <= block_in_4_5;
        mul2_k <= 3'd4; // C5
        mul3_a <= block_in_2_3;
        mul3_k <= 3'd2; // C3
        mul4_a <= i0;
        mul4_k <= 3'd3; // C4
    end
    3'd2:
    begin
        i0     <= block_in_0_1 - block_in_4_5;
    end
    3'd3:
    begin
        mul0_a <= block_in_0_1;
        mul0_k <= 3'd6; // C7
        mul1_a <= block_in_6_7;
        mul1_k <= 3'd0; // C1
        mul2_a <= block_in_4_5;
        mul2_k <= 3'd2; // C3
        mul3_a <= block_in_2_3;
        mul3_k <= 3'd4; // C5
    end
    3'd4:
    begin
        mul0_a <= block_in_0_1;
        mul0_k <= 3'd6; // C7
        mul1_a <= block_in_6_7;
        mul1_k <= 3'd0; // C1
        mul2_a <= block_in_4_5;
        mul2_k <= 3'd2; // C3
        mul3_a <= block_in_2_3;
        mul3_k <= 3'd4; // C5
    end
    3'd5:
    begin
        mul0_a <= block_in_2_3;
        mul0_k <= 3'd5; // C6
        mul1_a <= block_in_6_7;
        mul1_k <= 3'd1; // C2
        mul4_a <= i0;
        mul4_k <= 3'd3; // C4
    end
    default:
        ;
    endcase
end

reg signed [31:0] mul0_q;
reg signed [31:0] mul1_q;
reg signed [31:0] mul2_q;
reg signed [31:0] mul3_q;
reg signed [31:0] mul4_q;

wire [63:0] xa0_w = {{43{mul0_a[IN_W-1]}}, mul0_a};
wire [63:0] xa1_w = {{43{mul1_a[IN_W-1]}}, mul1_a};
wire [63:0] xa2_w = {{43{mul2_a[IN_W-1]}}, mul2_a};
wire [63:0] xa3_w = {{43{mul3_a[IN_W-1]}}, mul3_a};
wire [63:0] xa4_w = {{43{mul4_a[IN_W-1]}}, mul4_a};

wire [63:0] cm0_w = cmul(xa0_w, mul0_k);
wire [63:0] cm1_w = cmul(xa1_w, mul1_k);
wire [63:0] cm2_w = cmul(xa2_w, mul2_k);
wire [63:0] cm3_w = cmul(xa3_w, mul3_k);
wire [63:0] cm4_w = cmul(xa4_w, mul4_k);

always @ (posedge clk )
if (rst)
begin
    mul0_q <= 32'b0;
    mul1_q <= 32'b0;
    mul2_q <= 32'b0;
    mul3_q <= 32'b0;
    mul4_q <= 32'b0;
end
else
begin
    mul0_q <= cm0_w[31:0];
    mul1_q <= cm1_w[31:0];
    mul2_q <= cm2_w[31:0];
    mul3_q <= cm3_w[31:0];
    mul4_q <= cm4_w[31:0];
end

reg signed [31:0] mul0;
reg signed [31:0] mul1;
reg signed [31:0] mul2;
reg signed [31:0] mul3;
reg signed [31:0] mul4;

always @ (posedge clk )
if (rst)
begin
    mul0 <= 32'b0;
    mul1 <= 32'b0;
    mul2 <= 32'b0;
    mul3 <= 32'b0;
    mul4 <= 32'b0;
end
else
begin
    mul0 <= mul0_q;
    mul1 <= mul1_q;
    mul2 <= mul2_q;
    mul3 <= mul3_q;
    mul4 <= mul4_q;
end

reg        out_stg0_valid_q;
reg [2:0]  out_stg0_idx_q;
reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;
reg        out_stg2_valid_q;
reg [2:0]  out_stg2_idx_q;

always @ (posedge clk )
if (rst)
begin
    out_stg0_valid_q <= 1'b0;
    out_stg0_idx_q   <= 3'b0;
    out_stg1_valid_q <= 1'b0;
    out_stg1_idx_q   <= 3'b0;
    out_stg2_valid_q <= 1'b0;
    out_stg2_idx_q   <= 3'b0;
end
else
begin
    out_stg0_valid_q <= inport_valid_i;
    out_stg0_idx_q   <= inport_idx_i;
    out_stg1_valid_q <= out_stg0_valid_q;
    out_stg1_idx_q   <= out_stg0_idx_q;
    out_stg2_valid_q <= out_stg1_valid_q;
    out_stg2_idx_q   <= out_stg1_idx_q;
end

reg signed [31:0] o_s5;
reg signed [31:0] o_s6;
reg signed [31:0] o_s7;
reg signed [31:0] o_t0;
reg signed [31:0] o_t1;
reg signed [31:0] o_t2;
reg signed [31:0] o_t3;
reg signed [31:0] o_t4;
reg signed [31:0] o_t5;
reg signed [31:0] o_t6;
reg signed [31:0] o_t7;
reg signed [31:0] o_t6_5;
reg signed [31:0] o_t5_6;

// (v*181) wraps mod 2^32; signed /256 truncates toward zero.
// Split v = uh*256 + ul (bitwise): (v*181)>>8 = (uh*181 + ul*181>>8)
// mod 2^24, sticky = (ul != 0) since 181 is odd, sign = sum[23].
// Trunc correction (+1 when negative & sticky) uses a parallel
// incrementer + mux instead of a serial post-adder.
function [31:0] mul181_div256;
    input [31:0] v;
    reg [23:0] uh;
    reg [7:0]  ul;
    reg [15:0] ulp;
    reg [23:0] t0, t1, t2, t3;
    reg [23:0] s01, s23;
    reg [23:0] s;
    reg [23:0] s1;
    reg        neg;
begin
    uh  = v[31:8];
    ul  = v[7:0];
    ulp = ul * 8'd181;
    // uh*181 = uh*(128+32+16+4+1), balanced pairs, mod 2^24
    t0  = uh << 7;
    t1  = uh << 5;
    t2  = uh << 4;
    t3  = (uh << 2) + uh;
    s01 = t0 + t1;
    s23 = t2 + t3;
    s   = (s01 + s23) + {16'b0, ulp[15:8]};
    s1  = s + 24'd1;
    neg = s[23];
    mul181_div256 = {{8{neg}}, ((neg && (ul != 8'b0)) ? s1 : s)};
end
endfunction

wire signed [31:0] q5_w = mul181_div256(o_t6_5);
wire signed [31:0] q6_w = mul181_div256(o_t5_6);

always @ (posedge clk )
if (rst)
begin
    o_s5   <= 32'b0;
    o_s6   <= 32'b0;
    o_s7   <= 32'b0;
    o_t0   <= 32'b0;
    o_t1   <= 32'b0;
    o_t2   <= 32'b0;
    o_t3   <= 32'b0;
    o_t4   <= 32'b0;
    o_t5   <= 32'b0;
    o_t6   <= 32'b0;
    o_t7   <= 32'b0;
    o_t6_5 <= 32'b0;
    o_t5_6 <= 32'b0;
end
else
begin
    case (out_stg2_idx_q)
    3'd0:
    begin
        o_t3 <= mul0 + mul1; // s3
    end
    3'd1:
    begin
        o_s7 <= mul0 + mul1;
        o_s6 <= mul2 + mul3;
        o_t0 <= mul4;        // s0
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3; // t0
        o_t3 <= o_t0 - o_t3; // t3
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= (mul0 - mul1) + (mul2 - mul3);
    end
    3'd4:
    begin
        o_t0 <= mul0 - mul1; // s4
        o_s5 <= mul2 - mul3;
    end
    3'd5:
    begin
        o_t3 <= mul0 - mul1; // s2
        o_t4 <= mul4; // s1
        o_t5 <= o_t0 - o_s5;
        o_t6 <= o_s7 - o_s6;
    end
    3'd6:
    begin
        o_t1 <= o_t4 + o_t3;
        o_t2 <= o_t4 - o_t3;
        o_t6_5 <= o_t6 - o_t5;
        o_t5_6 <= o_t5 + o_t6;
    end
    default:
    begin
        o_s5 <= q5_w; // 1/sqrt(2)
        o_s6 <= q6_w; // 1/sqrt(2)
    end
    endcase
end

reg        out_stg3_valid_q;
reg [2:0]  out_stg3_idx_q;

always @ (posedge clk )
if (rst)
begin
    out_stg3_valid_q <= 1'b0;
    out_stg3_idx_q   <= 3'b0;
end
else
begin
    out_stg3_valid_q <= out_stg2_valid_q;
    out_stg3_idx_q   <= out_stg2_idx_q;
end

reg signed [OUT_W-1:0] block_out[0:7];
reg signed [OUT_W-1:0] block_out_tmp;

always @ (posedge clk )
if (rst)
begin
    block_out[0] <= 0;
    block_out[1] <= 0;
    block_out[2] <= 0;
    block_out[3] <= 0;
    block_out[4] <= 0;
    block_out[5] <= 0;
    block_out[6] <= 0;
    block_out[7] <= 0;
    block_out_tmp <= 0;
end
else if (out_stg3_valid_q)
begin
    if (out_stg3_idx_q == 3'd3)
    begin
        block_out[0] <= ((o_t0 + o_t7) >>> OUT_SHIFT);
        block_out_tmp <= ((o_t0 - o_t7) >>> OUT_SHIFT); // block_out[7]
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

always @ (posedge clk )
if (rst)
    valid_q  <= 8'b0;
else if (img_start_i)
    valid_q  <= 8'b0;
else
    valid_q <= {valid_q[6:0], out_stg3_valid_q};

reg [5:0] ptr_q;

always @ (posedge clk )
if (rst)
    ptr_q <= 6'd0;
else if (img_start_i)
    ptr_q <= 6'd0;
else if (outport_valid_o)
    ptr_q <= ptr_q + 6'd1;

wire signed [OUT_W-1:0] bo_w = block_out[ptr_q[2:0]];

assign outport_valid_o = valid_q[6];
assign outport_data_o  = {{(32-OUT_W){bo_w[OUT_W-1]}}, bo_w};
assign outport_idx_o   = ptr_q;

endmodule

//-----------------------------------------------------------------
// Double-buffered corner turn, shift-chain implementation.
// Cycle-compatible with the original RAM-based transpose.
// Words are 20-bit (x-pass outputs bounded by 2^19 in magnitude).
//-----------------------------------------------------------------
module jpeg_idct_transpose
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           inport_valid_i
    ,input  [ 19:0]  inport_data_i
    ,input  [  5:0]  inport_idx_i
    ,output          outport_valid_o
    ,output [ 19:0]  outport_data0_o
    ,output [ 19:0]  outport_data1_o
    ,output [ 19:0]  outport_data2_o
    ,output [ 19:0]  outport_data3_o
    ,output [  2:0]  outport_idx_o
);

reg         block_wr_q;
reg         block_rd_q;
reg [5:0]   rd_idx_q;

wire wr0_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd0);
wire wr1_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd1);
wire wr2_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd2);
wire wr3_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd3);

wire rd_shift_w = (state_q == STATE_ACTIVE) && (rd_idx_q[2:0] == 3'd6);
wire tap_sel_w = (state_q == STATE_ACTIVE) &&
                 ((rd_idx_q[2:0] == 3'd0) || (rd_idx_q[2:0] == 3'd2) ||
                  (rd_idx_q[2:0] == 3'd3) || (rd_idx_q[2:0] == 3'd5));

jpeg_idct_transpose_chain u_chain0
(
     .clk(clk)
    ,.wr_data_i(inport_data_i)
    ,.wr_a_i(wr0_w && !block_wr_q)
    ,.wr_b_i(wr0_w &&  block_wr_q)
    ,.rd_a_i(rd_shift_w && !block_rd_q)
    ,.rd_b_i(rd_shift_w &&  block_rd_q)
    ,.rd_sel_i(block_rd_q)
    ,.tap_sel_i(tap_sel_w)
    ,.data_o(outport_data0_o)
);

jpeg_idct_transpose_chain u_chain1
(
     .clk(clk)
    ,.wr_data_i(inport_data_i)
    ,.wr_a_i(wr1_w && !block_wr_q)
    ,.wr_b_i(wr1_w &&  block_wr_q)
    ,.rd_a_i(rd_shift_w && !block_rd_q)
    ,.rd_b_i(rd_shift_w &&  block_rd_q)
    ,.rd_sel_i(block_rd_q)
    ,.tap_sel_i(tap_sel_w)
    ,.data_o(outport_data1_o)
);

jpeg_idct_transpose_chain u_chain2
(
     .clk(clk)
    ,.wr_data_i(inport_data_i)
    ,.wr_a_i(wr2_w && !block_wr_q)
    ,.wr_b_i(wr2_w &&  block_wr_q)
    ,.rd_a_i(rd_shift_w && !block_rd_q)
    ,.rd_b_i(rd_shift_w &&  block_rd_q)
    ,.rd_sel_i(block_rd_q)
    ,.tap_sel_i(tap_sel_w)
    ,.data_o(outport_data2_o)
);

jpeg_idct_transpose_chain u_chain3
(
     .clk(clk)
    ,.wr_data_i(inport_data_i)
    ,.wr_a_i(wr3_w && !block_wr_q)
    ,.wr_b_i(wr3_w &&  block_wr_q)
    ,.rd_a_i(rd_shift_w && !block_rd_q)
    ,.rd_b_i(rd_shift_w &&  block_rd_q)
    ,.rd_sel_i(block_rd_q)
    ,.tap_sel_i(tap_sel_w)
    ,.data_o(outport_data3_o)
);

//-----------------------------------------------------------------
// Input Buffer
//-----------------------------------------------------------------
reg [1:0] block_ready_q;

always @ (posedge clk )
if (rst)
begin
    block_ready_q     <= 2'b0;
    block_wr_q        <= 1'b0;
    block_rd_q        <= 1'b0;
end
else if (img_start_i)
begin
    block_ready_q     <= 2'b0;
    block_wr_q        <= 1'b0;
    block_rd_q        <= 1'b0;
end
else
begin
    if (inport_valid_i && inport_idx_i == 6'd63 && inport_accept_o)
    begin
        block_ready_q[block_wr_q] <= 1'b1;
        block_wr_q                <= ~block_wr_q;
    end

    if (outport_valid_o && rd_idx_q[5:0] == 6'd63)
    begin
        block_ready_q[block_rd_q] <= 1'b0;
        block_rd_q <= ~block_rd_q;
    end
end

assign inport_accept_o = ~block_ready_q[block_wr_q];

//-----------------------------------------------------------------
// FSM
//-----------------------------------------------------------------
localparam STATE_W           = 2;
localparam STATE_IDLE        = 2'd0;
localparam STATE_SETUP       = 2'd1;
localparam STATE_ACTIVE      = 2'd2;

reg [STATE_W-1:0] state_q;
reg [STATE_W-1:0] next_state_r;

always @ *
begin
    next_state_r = state_q;

    case (state_q)
    STATE_IDLE:
    begin
        if (block_ready_q[block_rd_q])
            next_state_r = STATE_SETUP;
    end
    STATE_SETUP:
    begin
        next_state_r = STATE_ACTIVE;
    end
    STATE_ACTIVE:
    begin
        if (outport_valid_o && rd_idx_q == 6'd63)
            next_state_r = STATE_IDLE;
    end
    default: ;
    endcase

    if (img_start_i)
        next_state_r = STATE_IDLE;
end

always @ (posedge clk )
if (rst)
    state_q <= STATE_IDLE;
else
    state_q <= next_state_r;

always @ (posedge clk )
if (rst)
    rd_idx_q <= 6'b0;
else if (img_start_i)
    rd_idx_q <= 6'b0;
else if (state_q == STATE_ACTIVE)
    rd_idx_q <= rd_idx_q + 6'd1;

assign outport_valid_o = (state_q == STATE_ACTIVE);
assign outport_idx_o   = rd_idx_q[2:0];

endmodule

//-----------------------------------------------------------------
// One lane of the corner turn: two 16-deep shift chains (double
// buffer) + registered 2:1 output tap (matches the original
// read-first RAM latency of 1 cycle).
//-----------------------------------------------------------------
module jpeg_idct_transpose_chain
(
     input           clk
    ,input  [ 19:0]  wr_data_i
    ,input           wr_a_i
    ,input           wr_b_i
    ,input           rd_a_i
    ,input           rd_b_i
    ,input           rd_sel_i
    ,input           tap_sel_i
    ,output [ 19:0]  data_o
);

reg [19:0] ch0 [0:15];
reg [19:0] ch1 [0:15];
reg [19:0] out_q;

integer i;
always @ (posedge clk)
begin
    if (wr_a_i)
    begin
        for (i = 15; i > 0; i = i - 1)
            ch0[i] <= ch0[i-1];
        ch0[0] <= wr_data_i;
    end
    else if (rd_a_i)
    begin
        for (i = 15; i > 0; i = i - 1)
            ch0[i] <= ch0[i-1];
    end

    if (wr_b_i)
    begin
        for (i = 15; i > 0; i = i - 1)
            ch1[i] <= ch1[i-1];
        ch1[0] <= wr_data_i;
    end
    else if (rd_b_i)
    begin
        for (i = 15; i > 0; i = i - 1)
            ch1[i] <= ch1[i-1];
    end

    if (!rd_sel_i)
        out_q <= tap_sel_i ? ch0[7] : ch0[15];
    else
        out_q <= tap_sel_i ? ch1[7] : ch1[15];
end

assign data_o = out_q;

endmodule