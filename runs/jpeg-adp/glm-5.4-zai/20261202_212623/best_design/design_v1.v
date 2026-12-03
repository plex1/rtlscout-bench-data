// jpeg_idct_2d  -- v1: original structure, narrowed datapaths.
//
// Width analysis (worst case over all 16-bit inputs):
//  x-pass products: |c*Ck| <= 32768*4017 = 131.6e6 (28b signed)
//                   |i0*C4| <= 65536*2896 = 189.7e6 (29b signed)
//  x-pass outputs : (expr)>>>11, |expr| <= 979e6 -> |out| <= 478000  (fits 21b)
//  y-pass products: |x*Ck|, x 21b signed -> 33b, wrapped to 32b (mod 2^32)
//  y-pass outputs : (expr)>>>15 -> fits 17b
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
wire          idct_x_accept_w;

jpeg_idct_x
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

jpeg_idct_y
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
// Row pass
//-----------------------------------------------------------------
module jpeg_idct_x
#(
     parameter OUT_SHIFT        = 11
)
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

localparam [12:0] C1_13 = 13'd4017;
localparam [12:0] C2_13 = 13'd3784;
localparam [12:0] C3_13 = 13'd3406;
localparam [12:0] C4_13 = 13'd2896;
localparam [12:0] C5_13 = 13'd2276;
localparam [12:0] C6_13 = 13'd1567;
localparam [12:0] C7_13 = 13'd799;

wire signed [15:0] block_in_0_1 = inport_data0_i;
wire signed [15:0] block_in_2_3 = inport_data1_i;
wire signed [15:0] block_in_4_5 = inport_data2_i;
wire signed [15:0] block_in_6_7 = inport_data3_i;

reg signed [16:0] i0;
reg signed [15:0] mul0_a;
reg signed [12:0] mul0_b;
reg signed [15:0] mul1_a;
reg signed [12:0] mul1_b;
reg signed [15:0] mul2_a;
reg signed [12:0] mul2_b;
reg signed [15:0] mul3_a;
reg signed [12:0] mul3_b;
reg signed [16:0] mul4_a;
reg signed [12:0] mul4_b;

always @ (posedge clk )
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
    3'd0:
    begin
        i0     <= block_in_0_1 + block_in_4_5;
        mul0_a <= block_in_2_3;
        mul0_b <= C2_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C6_13;
    end
    3'd1:
    begin
        mul0_a <= block_in_0_1;
        mul0_b <= C1_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C7_13;
        mul2_a <= block_in_4_5;
        mul2_b <= C5_13;
        mul3_a <= block_in_2_3;
        mul3_b <= C3_13;
        mul4_a <= i0;
        mul4_b <= C4_13;
    end
    3'd2:
    begin
        i0     <= block_in_0_1 - block_in_4_5;
    end
    3'd3:
    begin
        mul0_a <= block_in_0_1;
        mul0_b <= C7_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C1_13;
        mul2_a <= block_in_4_5;
        mul2_b <= C3_13;
        mul3_a <= block_in_2_3;
        mul3_b <= C5_13;
    end
    3'd4:
    begin
        mul0_a <= block_in_0_1;
        mul0_b <= C7_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C1_13;
        mul2_a <= block_in_4_5;
        mul2_b <= C3_13;
        mul3_a <= block_in_2_3;
        mul3_b <= C5_13;
    end
    3'd5:
    begin
        mul0_a <= block_in_2_3;
        mul0_b <= C6_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C2_13;
        mul4_a <= i0;
        mul4_b <= C4_13;
    end
    default:
        ;
    endcase
end

reg signed [28:0] mul0_q;
reg signed [28:0] mul1_q;
reg signed [28:0] mul2_q;
reg signed [28:0] mul3_q;
reg signed [28:0] mul4_q;

always @ (posedge clk )
if (rst)
begin
    mul0_q <= 29'b0;
    mul1_q <= 29'b0;
    mul2_q <= 29'b0;
    mul3_q <= 29'b0;
    mul4_q <= 29'b0;
end
else
begin
    mul0_q <= mul0_a * mul0_b;
    mul1_q <= mul1_a * mul1_b;
    mul2_q <= mul2_a * mul2_b;
    mul3_q <= mul3_a * mul3_b;
    mul4_q <= mul4_a * mul4_b;
end

reg signed [28:0] mul0;
reg signed [28:0] mul1;
reg signed [28:0] mul2;
reg signed [28:0] mul3;
reg signed [28:0] mul4;

always @ (posedge clk )
if (rst)
begin
    mul0 <= 29'b0;
    mul1 <= 29'b0;
    mul2 <= 29'b0;
    mul3 <= 29'b0;
    mul4 <= 29'b0;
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

always @ (posedge clk )
if (rst)
begin
    out_stg0_valid_q <= 1'b0;
    out_stg0_idx_q   <= 3'b0;
end
else
begin
    out_stg0_valid_q <= inport_valid_i;
    out_stg0_idx_q   <= inport_idx_i;
end

reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;

always @ (posedge clk )
if (rst)
begin
    out_stg1_valid_q <= 1'b0;
    out_stg1_idx_q   <= 3'b0;
end
else
begin
    out_stg1_valid_q <= out_stg0_valid_q;
    out_stg1_idx_q   <= out_stg0_idx_q;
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

// signed division by 256 truncating toward zero
wire signed [31:0] x65_181 = o_t6_5 * 181;
wire signed [31:0] x65_sh  = x65_181 >>> 8;
wire        [31:0] x65_adj = {31'b0, x65_181[31] & (|x65_181[7:0])};
wire signed [31:0] x56_181 = o_t5_6 * 181;
wire signed [31:0] x56_sh  = x56_181 >>> 8;
wire        [31:0] x56_adj = {31'b0, x56_181[31] & (|x56_181[7:0])};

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
    case (out_stg1_idx_q)
    3'd0:
    begin
        o_t3 <= mul0_q + mul1_q; // s3
    end
    3'd1:
    begin
        o_s7 <= mul0_q + mul1_q;
        o_s6 <= mul2_q + mul3_q;
        o_t0 <= mul4_q;          // s0
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3; // t0
        o_t3 <= o_t0 - o_t3; // t3
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= (mul0_q - mul1_q) + (mul2_q - mul3_q);
    end
    3'd4:
    begin
        o_t0 <= mul0_q - mul1_q; // s4
        o_s5 <= mul2_q - mul3_q;
    end
    3'd5:
    begin
        o_t3 <= mul0_q - mul1_q; // s2
        o_t4 <= mul4_q;          // s1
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
        o_s5 <= x65_sh + x65_adj;
        o_s6 <= x56_sh + x56_adj;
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
    out_stg3_valid_q <= out_stg1_valid_q;
    out_stg3_idx_q   <= out_stg1_idx_q;
end

reg signed [20:0] block_out[0:7];
reg signed [20:0] block_out_tmp;

always @ (posedge clk )
if (rst)
begin
    block_out[0] <= 21'b0;
    block_out[1] <= 21'b0;
    block_out[2] <= 21'b0;
    block_out[3] <= 21'b0;
    block_out[4] <= 21'b0;
    block_out[5] <= 21'b0;
    block_out[6] <= 21'b0;
    block_out[7] <= 21'b0;
    block_out_tmp <= 21'b0;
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

reg [5:0] valid_q;

always @ (posedge clk )
if (rst)
    valid_q  <= 6'b0;
else if (img_start_i)
    valid_q  <= 6'b0;
else
    valid_q <= {valid_q[4:0], out_stg3_valid_q};

reg [5:0] ptr_q;

always @ (posedge clk )
if (rst)
    ptr_q <= 6'd0;
else if (img_start_i)
    ptr_q <= 6'd0;
else if (outport_valid_o)
    ptr_q <= ptr_q + 6'd1;

assign outport_valid_o = valid_q[5];

wire signed [20:0] x_bo = block_out[ptr_q[2:0]];
assign outport_data_o   = {{11{x_bo[20]}}, x_bo};
assign outport_idx_o    = ptr_q;

endmodule

//-----------------------------------------------------------------
// Corner turn (double buffered)
//-----------------------------------------------------------------
module jpeg_idct_transpose
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [ 31:0]  inport_data_i
    ,input  [  5:0]  inport_idx_i
    ,input           outport_ready_i
    ,output          inport_accept_o
    ,output          outport_valid_o
    ,output [ 31:0]  outport_data0_o
    ,output [ 31:0]  outport_data1_o
    ,output [ 31:0]  outport_data2_o
    ,output [ 31:0]  outport_data3_o
    ,output [  2:0]  outport_idx_o
);

reg         block_wr_q;
reg         block_rd_q;
reg [5:0]   rd_idx_q;
reg [3:0]   rd_addr_q;

wire [4:0]  wr_ptr_w = {block_wr_q, inport_idx_i[3:0]};

wire [20:0] outport_data0_w;
wire [20:0] outport_data1_w;
wire [20:0] outport_data2_w;
wire [20:0] outport_data3_w;

wire wr0_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd0);
wire wr1_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd1);
wire wr2_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd2);
wire wr3_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd3);

jpeg_idct_transpose_ram
u_ram0
(
     .clk0_i(clk)
    ,.rst0_i(rst)
    ,.clk1_i(clk)
    ,.rst1_i(rst)
    ,.addr0_i(wr_ptr_w)
    ,.data0_i(inport_data_i[20:0])
    ,.wr0_i(wr0_w)
    ,.data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q})
    ,.data1_i(21'b0)
    ,.wr1_i(1'b0)
    ,.data1_o(outport_data0_w)
);

jpeg_idct_transpose_ram
u_ram1
(
     .clk0_i(clk)
    ,.rst0_i(rst)
    ,.clk1_i(clk)
    ,.rst1_i(rst)
    ,.addr0_i(wr_ptr_w)
    ,.data0_i(inport_data_i[20:0])
    ,.wr0_i(wr1_w)
    ,.data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q})
    ,.data1_i(21'b0)
    ,.wr1_i(1'b0)
    ,.data1_o(outport_data1_w)
);

jpeg_idct_transpose_ram
u_ram2
(
     .clk0_i(clk)
    ,.rst0_i(rst)
    ,.clk1_i(clk)
    ,.rst1_i(rst)
    ,.addr0_i(wr_ptr_w)
    ,.data0_i(inport_data_i[20:0])
    ,.wr0_i(wr2_w)
    ,.data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q})
    ,.data1_i(21'b0)
    ,.wr1_i(1'b0)
    ,.data1_o(outport_data2_w)
);

jpeg_idct_transpose_ram
u_ram3
(
     .clk0_i(clk)
    ,.rst0_i(rst)
    ,.clk1_i(clk)
    ,.rst1_i(rst)
    ,.addr0_i(wr_ptr_w)
    ,.data0_i(inport_data_i[20:0])
    ,.wr0_i(wr3_w)
    ,.data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q})
    ,.data1_i(21'b0)
    ,.wr1_i(1'b0)
    ,.data1_o(outport_data3_w)
);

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
        if (block_ready_q[block_rd_q] && outport_ready_i)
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

always @ (posedge clk )
if (rst)
    rd_addr_q <= 4'b0;
else if (state_q == STATE_IDLE)
    rd_addr_q <= 4'b0;
else if (state_q == STATE_SETUP)
    rd_addr_q <= 4'd8;
else if (state_q == STATE_ACTIVE)
begin
    case (rd_idx_q[2:0])
    3'd0: rd_addr_q <= rd_addr_q - 4'd8;
    3'd1: rd_addr_q <= rd_addr_q + 4'd8;
    3'd2: ;
    3'd3: rd_addr_q <= rd_addr_q - 4'd8;
    3'd4: rd_addr_q <= rd_addr_q + 4'd8;
    3'd5: rd_addr_q <= rd_addr_q - 4'd8;
    3'd6: rd_addr_q <= rd_addr_q + 4'd1;
    3'd7: rd_addr_q <= rd_addr_q + 4'd8;
    endcase
end

assign outport_valid_o = (state_q == STATE_ACTIVE);
assign outport_idx_o   = rd_idx_q[2:0];
assign outport_data0_o = {{11{outport_data0_w[20]}}, outport_data0_w};
assign outport_data1_o = {{11{outport_data1_w[20]}}, outport_data1_w};
assign outport_data2_o = {{11{outport_data2_w[20]}}, outport_data2_w};
assign outport_data3_o = {{11{outport_data3_w[20]}}, outport_data3_w};

endmodule

module jpeg_idct_transpose_ram
(
     input           clk0_i
    ,input           rst0_i
    ,input  [  4:0]  addr0_i
    ,input  [ 20:0]  data0_i
    ,input           wr0_i
    ,input           clk1_i
    ,input           rst1_i
    ,input  [  4:0]  addr1_i
    ,input  [ 20:0]  data1_i
    ,input           wr1_i
    ,output [ 20:0]  data0_o
    ,output [ 20:0]  data1_o
);

reg [20:0]   ram [31:0];

reg [20:0] ram_read0_q;
reg [20:0] ram_read1_q;

always @ (posedge clk0_i)
begin
    if (wr0_i)
        ram[addr0_i][20:0] <= data0_i[20:0];
    ram_read0_q <= ram[addr0_i];
end

always @ (posedge clk1_i)
begin
    if (wr1_i)
        ram[addr1_i][20:0] <= data1_i[20:0];
    ram_read1_q <= ram[addr1_i];
end

assign data0_o = ram_read0_q;
assign data1_o = ram_read1_q;

endmodule

//-----------------------------------------------------------------
// Column pass
//-----------------------------------------------------------------
module jpeg_idct_y
#(
     parameter OUT_SHIFT        = 15
)
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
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

localparam [12:0] C1_13 = 13'd4017;
localparam [12:0] C2_13 = 13'd3784;
localparam [12:0] C3_13 = 13'd3406;
localparam [12:0] C4_13 = 13'd2896;
localparam [12:0] C5_13 = 13'd2276;
localparam [12:0] C6_13 = 13'd1567;
localparam [12:0] C7_13 = 13'd799;

// inputs are sign extended 21 bit values (row pass outputs)
wire signed [20:0] block_in_0_1 = inport_data0_i[20:0];
wire signed [20:0] block_in_2_3 = inport_data1_i[20:0];
wire signed [20:0] block_in_4_5 = inport_data2_i[20:0];
wire signed [20:0] block_in_6_7 = inport_data3_i[20:0];

reg signed [21:0] i0;
reg signed [20:0] mul0_a;
reg signed [12:0] mul0_b;
reg signed [20:0] mul1_a;
reg signed [12:0] mul1_b;
reg signed [20:0] mul2_a;
reg signed [12:0] mul2_b;
reg signed [20:0] mul3_a;
reg signed [12:0] mul3_b;
reg signed [21:0] mul4_a;
reg signed [12:0] mul4_b;

always @ (posedge clk )
if (rst)
begin
    i0     <= 22'b0;
    mul0_a <= 21'b0;
    mul0_b <= 13'b0;
    mul1_a <= 21'b0;
    mul1_b <= 13'b0;
    mul2_a <= 21'b0;
    mul2_b <= 13'b0;
    mul3_a <= 21'b0;
    mul3_b <= 13'b0;
    mul4_a <= 22'b0;
    mul4_b <= 13'b0;
end
else
begin
    case (inport_idx_i)
    3'd0:
    begin
        i0     <= block_in_0_1 + block_in_4_5;
        mul0_a <= block_in_2_3;
        mul0_b <= C2_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C6_13;
    end
    3'd1:
    begin
        mul0_a <= block_in_0_1;
        mul0_b <= C1_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C7_13;
        mul2_a <= block_in_4_5;
        mul2_b <= C5_13;
        mul3_a <= block_in_2_3;
        mul3_b <= C3_13;
        mul4_a <= i0;
        mul4_b <= C4_13;
    end
    3'd2:
    begin
        i0     <= block_in_0_1 - block_in_4_5;
    end
    3'd3:
    begin
        mul0_a <= block_in_0_1;
        mul0_b <= C7_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C1_13;
        mul2_a <= block_in_4_5;
        mul2_b <= C3_13;
        mul3_a <= block_in_2_3;
        mul3_b <= C5_13;
    end
    3'd4:
    begin
        mul0_a <= block_in_0_1;
        mul0_b <= C7_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C1_13;
        mul2_a <= block_in_4_5;
        mul2_b <= C3_13;
        mul3_a <= block_in_2_3;
        mul3_b <= C5_13;
    end
    3'd5:
    begin
        mul0_a <= block_in_2_3;
        mul0_b <= C6_13;
        mul1_a <= block_in_6_7;
        mul1_b <= C2_13;
        mul4_a <= i0;
        mul4_b <= C4_13;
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
    mul0_q <= mul0_a * mul0_b;
    mul1_q <= mul1_a * mul1_b;
    mul2_q <= mul2_a * mul2_b;
    mul3_q <= mul3_a * mul3_b;
    mul4_q <= mul4_a * mul4_b;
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

always @ (posedge clk )
if (rst)
begin
    out_stg0_valid_q <= 1'b0;
    out_stg0_idx_q   <= 3'b0;
end
else
begin
    out_stg0_valid_q <= inport_valid_i;
    out_stg0_idx_q   <= inport_idx_i;
end

reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;

always @ (posedge clk )
if (rst)
begin
    out_stg1_valid_q <= 1'b0;
    out_stg1_idx_q   <= 3'b0;
end
else
begin
    out_stg1_valid_q <= out_stg0_valid_q;
    out_stg1_idx_q   <= out_stg0_idx_q;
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

wire signed [31:0] y65_181 = o_t6_5 * 181;
wire signed [31:0] y65_sh  = y65_181 >>> 8;
wire        [31:0] y65_adj = {31'b0, y65_181[31] & (|y65_181[7:0])};
wire signed [31:0] y56_181 = o_t5_6 * 181;
wire signed [31:0] y56_sh  = y56_181 >>> 8;
wire        [31:0] y56_adj = {31'b0, y56_181[31] & (|y56_181[7:0])};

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
    case (out_stg1_idx_q)
    3'd0:
    begin
        o_t3 <= mul0_q + mul1_q; // s3
    end
    3'd1:
    begin
        o_s7 <= mul0_q + mul1_q;
        o_s6 <= mul2_q + mul3_q;
        o_t0 <= mul4_q;          // s0
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3; // t0
        o_t3 <= o_t0 - o_t3; // t3
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= (mul0_q - mul1_q) + (mul2_q - mul3_q);
    end
    3'd4:
    begin
        o_t0 <= mul0_q - mul1_q; // s4
        o_s5 <= mul2_q - mul3_q;
    end
    3'd5:
    begin
        o_t3 <= mul0_q - mul1_q; // s2
        o_t4 <= mul4_q;          // s1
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
        o_s5 <= y65_sh + y65_adj;
        o_s6 <= y56_sh + y56_adj;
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
    out_stg3_valid_q <= out_stg1_valid_q;
    out_stg3_idx_q   <= out_stg1_idx_q;
end

reg signed [16:0] block_out[0:7];
reg signed [16:0] block_out_tmp;

always @ (posedge clk )
if (rst)
begin
    block_out[0] <= 17'b0;
    block_out[1] <= 17'b0;
    block_out[2] <= 17'b0;
    block_out[3] <= 17'b0;
    block_out[4] <= 17'b0;
    block_out[5] <= 17'b0;
    block_out[6] <= 17'b0;
    block_out[7] <= 17'b0;
    block_out_tmp <= 17'b0;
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

reg [5:0] valid_q;

always @ (posedge clk )
if (rst)
    valid_q  <= 6'b0;
else if (img_start_i)
    valid_q  <= 6'b0;
else
    valid_q <= {valid_q[4:0], out_stg3_valid_q};

reg [5:0] ptr_q;

always @ (posedge clk )
if (rst)
    ptr_q <= 6'd0;
else if (img_start_i)
    ptr_q <= 6'd0;
else if (outport_valid_o)
    ptr_q <= ptr_q + 6'd1;

assign outport_valid_o = valid_q[5];

wire signed [16:0] y_bo = block_out[ptr_q[2:0]];
assign outport_data_o   = {{15{y_bo[16]}}, y_bo};
assign outport_idx_o    = {ptr_q[2:0], ptr_q[5:3]};

endmodule
