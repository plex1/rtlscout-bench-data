//-----------------------------------------------------------------
// jpeg_idct_2d — optimized (bit-exact) 8x8 2-D IDCT
//   - narrowed datapaths
//   - one-hot AND-OR read multiplexers
//   - constant shift-add multiplier trees (no generic multipliers)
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

wire          x_valid_w;
wire [19:0]   x_data_w;
wire [ 5:0]   x_idx_w;

idct_x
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
    ,.outport_valid_o(x_valid_w)
    ,.outport_data_o(x_data_w)
    ,.outport_idx_o(x_idx_w)
);

wire          t_valid_w;
wire [19:0]   t_d0_w, t_d1_w, t_d2_w, t_d3_w;
wire [ 2:0]   t_idx_w;

idct_transpose
u_transpose
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.img_end_i(img_end_i)
    ,.inport_valid_i(x_valid_w)
    ,.inport_data_i(x_data_w)
    ,.inport_idx_i(x_idx_w)
    ,.outport_ready_i(1'b1)
    ,.inport_accept_o()
    ,.outport_valid_o(t_valid_w)
    ,.outport_data0_o(t_d0_w)
    ,.outport_data1_o(t_d1_w)
    ,.outport_data2_o(t_d2_w)
    ,.outport_data3_o(t_d3_w)
    ,.outport_idx_o(t_idx_w)
);

idct_y
u_idct_y
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.img_end_i(img_end_i)
    ,.inport_valid_i(t_valid_w)
    ,.inport_data0_i(t_d0_w)
    ,.inport_data1_i(t_d1_w)
    ,.inport_data2_i(t_d2_w)
    ,.inport_data3_i(t_d3_w)
    ,.inport_idx_i(t_idx_w)
    ,.outport_valid_o(outport_valid_o)
    ,.outport_data_o(outport_data_o)
    ,.outport_idx_o(outport_idx_o)
);

endmodule

//-----------------------------------------------------------------
// Constant-select shift-add multiplier.
//  MODE 0: idx0->C2, idx1->C1, idx3/4->C7, idx5->C6   (multiplier 0)
//  MODE 1: idx0->C6, idx1->C7, idx3/4->C1, idx5->C2   (multiplier 1)
//  MODE 2: idx1->C5, idx3/4->C3                       (multiplier 2)
//  MODE 3: idx1->C3, idx3/4->C5                       (multiplier 3)
//  MODE 4: always C4                                  (multiplier 4)
//-----------------------------------------------------------------
module csmul #(
     parameter integer W    = 32
    ,parameter integer IW   = 21
    ,parameter integer MODE = 0
) (
     input  signed [IW-1:0] a
    ,input  [2:0]           idx
    ,output signed [W-1:0]  p
);

wire signed [W-1:0] xa = {{(W-IW){a[IW-1]}}, a};

// C1 = 4017 = 2^12 - 2^6 - 2^4 + 1
wire signed [W-1:0] tC1 = ((xa<<<12) + xa) - ((xa<<<6) + (xa<<<4));
// C2 = 3784 = 2^12 - 2^8 - 2^6 + 2^3
wire signed [W-1:0] tC2 = ((xa<<<12) + (xa<<<3)) - ((xa<<<8) + (xa<<<6));
// C3 = 3406 = 2^11 + 2^10 + 2^8 + 2^6 + 2^4 - 2^1
wire signed [W-1:0] tC3 = (((xa<<<11) + (xa<<<10)) + ((xa<<<8) + (xa<<<6))) + ((xa<<<4) - (xa<<<1));
// C4 = 2896 = 2^12 - 2^10 - 2^8 + 2^6 + 2^4
wire signed [W-1:0] tC4 = (((xa<<<12) + (xa<<<6)) + (xa<<<4)) - ((xa<<<10) + (xa<<<8));
// C5 = 2276 = 2^11 + 2^8 - 2^5 + 2^2
wire signed [W-1:0] tC5 = ((xa<<<11) + (xa<<<8)) + ((xa<<<2) - (xa<<<5));
// C6 = 1567 = 2^10 + 2^9 + 2^5 - 1
wire signed [W-1:0] tC6 = ((xa<<<10) + (xa<<<9)) + ((xa<<<5) - xa);
// C7 = 799 = 2^10 - 2^8 + 2^5 - 1
wire signed [W-1:0] tC7 = ((xa<<<10) + (xa<<<5)) - ((xa<<<8) + xa);

generate
if (MODE == 0) begin : gm0
    assign p = (idx == 3'd0) ? tC2 : (idx == 3'd1) ? tC1 : (idx == 3'd5) ? tC6 : tC7;
end
else if (MODE == 1) begin : gm1
    assign p = (idx == 3'd0) ? tC6 : (idx == 3'd1) ? tC7 : (idx == 3'd5) ? tC2 : tC1;
end
else if (MODE == 2) begin : gm2
    assign p = (idx == 3'd1) ? tC5 : tC3;
end
else if (MODE == 3) begin : gm3
    assign p = (idx == 3'd1) ? tC3 : tC5;
end
else begin : gm4
    assign p = tC4;
end
endgenerate

endmodule

//-----------------------------------------------------------------
// One-hot AND-OR read multiplexer, 32:1, 20 bits
//-----------------------------------------------------------------
module rdmux32x20
(
     input  [639:0] din
    ,input  [ 31:0] sel
    ,output [ 19:0] dout
);

wire [19:0] s0 [0:31];
wire [19:0] s1 [0:15];
wire [19:0] s2 [0:7];
wire [19:0] s3 [0:3];
wire [19:0] s4 [0:1];

genvar i;
generate
for (i=0;i<32;i=i+1) begin : g0
    assign s0[i] = din[i*20 +: 20] & {20{sel[i]}};
end
for (i=0;i<16;i=i+1) begin : g1
    assign s1[i] = s0[2*i] | s0[2*i+1];
end
for (i=0;i<8;i=i+1) begin : g2
    assign s2[i] = s1[2*i] | s1[2*i+1];
end
for (i=0;i<4;i=i+1) begin : g3
    assign s3[i] = s2[2*i] | s2[2*i+1];
end
for (i=0;i<2;i=i+1) begin : g4
    assign s4[i] = s3[2*i] | s3[2*i+1];
end
endgenerate

assign dout = s4[0] | s4[1];

endmodule

//-----------------------------------------------------------------
// Row pass (OUT_SHIFT = 11)
//-----------------------------------------------------------------
module idct_x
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
    ,output [ 19:0]  outport_data_o
    ,output [  5:0]  outport_idx_o
);

wire signed [17:0] b01 = {{2{inport_data0_i[15]}}, inport_data0_i};
wire signed [17:0] b23 = {{2{inport_data1_i[15]}}, inport_data1_i};
wire signed [17:0] b45 = {{2{inport_data2_i[15]}}, inport_data2_i};
wire signed [17:0] b67 = {{2{inport_data3_i[15]}}, inport_data3_i};

reg signed [17:0] i0;
reg signed [17:0] mul0_a, mul1_a, mul2_a, mul3_a, mul4_a;

always @ (posedge clk)
if (rst)
begin
    i0     <= 18'b0;
    mul0_a <= 18'b0;
    mul1_a <= 18'b0;
    mul2_a <= 18'b0;
    mul3_a <= 18'b0;
    mul4_a <= 18'b0;
end
else
begin
    case (inport_idx_i)
    3'd0:
    begin
        i0     <= b01 + b45;
        mul0_a <= b23;
        mul1_a <= b67;
    end
    3'd1:
    begin
        mul0_a <= b01;
        mul1_a <= b67;
        mul2_a <= b45;
        mul3_a <= b23;
        mul4_a <= i0;
    end
    3'd2:
    begin
        i0 <= b01 - b45;
    end
    3'd3, 3'd4:
    begin
        mul0_a <= b01;
        mul1_a <= b67;
        mul2_a <= b45;
        mul3_a <= b23;
    end
    3'd5:
    begin
        mul0_a <= b23;
        mul1_a <= b67;
        mul4_a <= i0;
    end
    default: ;
    endcase
end

reg        out_stg0_valid_q;
reg [2:0]  out_stg0_idx_q;
reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;
reg        out_stg2_valid_q;
reg [2:0]  out_stg2_idx_q;

always @ (posedge clk)
if (rst)
begin
    out_stg0_valid_q <= 1'b0; out_stg0_idx_q <= 3'b0;
    out_stg1_valid_q <= 1'b0; out_stg1_idx_q <= 3'b0;
    out_stg2_valid_q <= 1'b0; out_stg2_idx_q <= 3'b0;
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

wire signed [29:0] p0, p1, p2, p3, p4;

csmul #(.W(30), .IW(18), .MODE(0)) u_m0 (.a(mul0_a), .idx(out_stg0_idx_q), .p(p0));
csmul #(.W(30), .IW(18), .MODE(1)) u_m1 (.a(mul1_a), .idx(out_stg0_idx_q), .p(p1));
csmul #(.W(30), .IW(18), .MODE(2)) u_m2 (.a(mul2_a), .idx(out_stg0_idx_q), .p(p2));
csmul #(.W(30), .IW(18), .MODE(3)) u_m3 (.a(mul3_a), .idx(out_stg0_idx_q), .p(p3));
csmul #(.W(30), .IW(18), .MODE(4)) u_m4 (.a(mul4_a), .idx(out_stg0_idx_q), .p(p4));

reg signed [29:0] mul0_q, mul1_q, mul2_q, mul3_q, mul4_q;

always @ (posedge clk)
if (rst)
begin
    mul0_q <= 30'b0; mul1_q <= 30'b0; mul2_q <= 30'b0; mul3_q <= 30'b0; mul4_q <= 30'b0;
end
else
begin
    mul0_q <= p0;
    mul1_q <= p1;
    mul2_q <= p2;
    mul3_q <= p3;
    mul4_q <= p4;
end

wire signed [31:0] m0 = {{2{mul0_q[29]}}, mul0_q};
wire signed [31:0] m1 = {{2{mul1_q[29]}}, mul1_q};
wire signed [31:0] m2 = {{2{mul2_q[29]}}, mul2_q};
wire signed [31:0] m3 = {{2{mul3_q[29]}}, mul3_q};
wire signed [31:0] m4 = {{2{mul4_q[29]}}, mul4_q};

reg signed [31:0] o_s6, o_s7;
reg signed [31:0] o_t0, o_t1, o_t2, o_t3, o_t4, o_t5, o_t6, o_t7;
reg signed [31:0] p5_q, p6_q;

always @ (posedge clk)
if (rst)
begin
    o_s6 <= 32'b0; o_s7 <= 32'b0;
    o_t0 <= 32'b0; o_t1 <= 32'b0; o_t2 <= 32'b0; o_t3 <= 32'b0;
    o_t4 <= 32'b0; o_t5 <= 32'b0; o_t6 <= 32'b0; o_t7 <= 32'b0;
    p5_q <= 32'b0; p6_q <= 32'b0;
end
else
begin
    case (out_stg1_idx_q)
    3'd0:
    begin
        o_t3 <= m0 + m1;
    end
    3'd1:
    begin
        o_s7 <= m0 + m1;
        o_s6 <= m2 + m3;
        o_t0 <= m4;
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3;
        o_t3 <= o_t0 - o_t3;
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= (m0 - m1) + (m2 - m3);
    end
    3'd4:
    begin
        o_t0 <= m0 - m1;
        o_t5 <= m2 - m3;
    end
    3'd5:
    begin
        o_t3 <= m0 - m1;
        o_t4 <= m4;
        o_t5 <= o_t0 - o_t5;
        o_t6 <= o_s7 - o_s6;
    end
    3'd6:
    begin
        o_t1 <= o_t4 + o_t3;
        o_t2 <= o_t4 - o_t3;
        o_t6 <= o_t6 - o_t5;
        o_t5 <= o_t5 + o_t6;
    end
    default:
    begin
        p5_q <= o_t6 * 32'sd181;
        p6_q <= o_t5 * 32'sd181;
    end
    endcase
end

// final 1/sqrt(2) scaling: (p*181)/256 with truncation toward zero
wire signed [31:0] s5_w = (p5_q + (p5_q[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] s6_w = (p6_q + (p6_q[31] ? 32'sd255 : 32'sd0)) >>> 8;

reg signed [19:0] block_out [0:7];
reg signed [19:0] block_out_tmp;

always @ (posedge clk)
if (rst)
begin
    block_out[0] <= 20'b0; block_out[1] <= 20'b0; block_out[2] <= 20'b0; block_out[3] <= 20'b0;
    block_out[4] <= 20'b0; block_out[5] <= 20'b0; block_out[6] <= 20'b0; block_out[7] <= 20'b0;
    block_out_tmp <= 20'b0;
end
else if (out_stg2_valid_q)
begin
    if (out_stg2_idx_q == 3'd3)
    begin
        block_out[0]  <= (o_t0 + o_t7) >>> 11;
        block_out_tmp <= (o_t0 - o_t7) >>> 11;
        block_out[3]  <= (o_t3 + o_t4) >>> 11;
        block_out[4]  <= (o_t3 - o_t4) >>> 11;
    end

    if (out_stg2_idx_q == 3'd6)
        block_out[7] <= block_out_tmp;

    if (out_stg2_idx_q == 3'd7)
    begin
        block_out[2] <= (o_t2 + s5_w) >>> 11;
        block_out[5] <= (o_t2 - s5_w) >>> 11;
        block_out[1] <= (o_t1 + s6_w) >>> 11;
        block_out[6] <= (o_t1 - s6_w) >>> 11;
    end
end

reg [7:0] valid_q;

always @ (posedge clk)
if (rst)
    valid_q <= 8'b0;
else if (img_start_i)
    valid_q <= 8'b0;
else
    valid_q <= {valid_q[6:0], out_stg2_valid_q};

reg [5:0] ptr_q;

always @ (posedge clk)
if (rst)
    ptr_q <= 6'd0;
else if (img_start_i)
    ptr_q <= 6'd0;
else if (outport_valid_o)
    ptr_q <= ptr_q + 6'd1;

wire [7:0]  bsel = 8'b1 << ptr_q[2:0];
wire [19:0] bout0 [0:7];
wire [19:0] bout1 [0:3];
wire [19:0] bout2 [0:1];
genvar gi;
generate
for (gi=0;gi<8;gi=gi+1) begin : gb0
    assign bout0[gi] = block_out[gi] & {20{bsel[gi]}};
end
for (gi=0;gi<4;gi=gi+1) begin : gb1
    assign bout1[gi] = bout0[2*gi] | bout0[2*gi+1];
end
for (gi=0;gi<2;gi=gi+1) begin : gb2
    assign bout2[gi] = bout1[2*gi] | bout1[2*gi+1];
end
endgenerate
wire [19:0] bout_w = bout2[0] | bout2[1];

assign outport_valid_o = valid_q[6];
assign outport_data_o  = bout_w;
assign outport_idx_o   = ptr_q;

endmodule

//-----------------------------------------------------------------
// Corner turn (double buffered)
//-----------------------------------------------------------------
module idct_transpose
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [ 19:0]  inport_data_i
    ,input  [  5:0]  inport_idx_i
    ,input           outport_ready_i
    ,output          inport_accept_o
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
reg [3:0]   rd_addr_q;

wire [4:0]  wr_ptr_w = {block_wr_q, inport_idx_i[3:0]};
wire [4:0]  rd_ptr_w = {block_rd_q, rd_addr_q};

wire wr0_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd0);
wire wr1_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd1);
wire wr2_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd2);
wire wr3_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd3);

reg [19:0] ram0 [0:31];
reg [19:0] ram1 [0:31];
reg [19:0] ram2 [0:31];
reg [19:0] ram3 [0:31];

always @ (posedge clk)
begin
    if (wr0_w) ram0[wr_ptr_w] <= inport_data_i;
    if (wr1_w) ram1[wr_ptr_w] <= inport_data_i;
    if (wr2_w) ram2[wr_ptr_w] <= inport_data_i;
    if (wr3_w) ram3[wr_ptr_w] <= inport_data_i;
end

wire [31:0] rsel = 32'b1 << rd_ptr_w;

wire [639:0] din0, din1, din2, din3;
genvar gi;
generate
for (gi=0;gi<32;gi=gi+1) begin : gp
    assign din0[gi*20 +: 20] = ram0[gi];
    assign din1[gi*20 +: 20] = ram1[gi];
    assign din2[gi*20 +: 20] = ram2[gi];
    assign din3[gi*20 +: 20] = ram3[gi];
end
endgenerate

wire [19:0] rd0_d, rd1_d, rd2_d, rd3_d;

rdmux32x20 u_rd0 (.din(din0), .sel(rsel), .dout(rd0_d));
rdmux32x20 u_rd1 (.din(din1), .sel(rsel), .dout(rd1_d));
rdmux32x20 u_rd2 (.din(din2), .sel(rsel), .dout(rd2_d));
rdmux32x20 u_rd3 (.din(din3), .sel(rsel), .dout(rd3_d));

reg [19:0] rd0_q, rd1_q, rd2_q, rd3_q;

always @ (posedge clk)
begin
    rd0_q <= rd0_d;
    rd1_q <= rd1_d;
    rd2_q <= rd2_d;
    rd3_q <= rd3_d;
end

reg [1:0] block_ready_q;

always @ (posedge clk)
if (rst)
begin
    block_ready_q <= 2'b0;
    block_wr_q    <= 1'b0;
    block_rd_q    <= 1'b0;
end
else if (img_start_i)
begin
    block_ready_q <= 2'b0;
    block_wr_q    <= 1'b0;
    block_rd_q    <= 1'b0;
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

localparam STATE_W      = 2;
localparam STATE_IDLE   = 2'd0;
localparam STATE_SETUP  = 2'd1;
localparam STATE_ACTIVE = 2'd2;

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

always @ (posedge clk)
if (rst)
    state_q <= STATE_IDLE;
else
    state_q <= next_state_r;

always @ (posedge clk)
if (rst)
    rd_idx_q <= 6'b0;
else if (img_start_i)
    rd_idx_q <= 6'b0;
else if (state_q == STATE_ACTIVE)
    rd_idx_q <= rd_idx_q + 6'd1;

always @ (posedge clk)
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
assign outport_data0_o = rd0_q;
assign outport_data1_o = rd1_q;
assign outport_data2_o = rd2_q;
assign outport_data3_o = rd3_q;

endmodule

//-----------------------------------------------------------------
// Column pass (OUT_SHIFT = 15)
//-----------------------------------------------------------------
module idct_y
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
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

wire signed [20:0] b01 = {{1{inport_data0_i[19]}}, inport_data0_i};
wire signed [20:0] b23 = {{1{inport_data1_i[19]}}, inport_data1_i};
wire signed [20:0] b45 = {{1{inport_data2_i[19]}}, inport_data2_i};
wire signed [20:0] b67 = {{1{inport_data3_i[19]}}, inport_data3_i};

reg signed [20:0] i0;
reg signed [20:0] mul0_a, mul1_a, mul2_a, mul3_a, mul4_a;

always @ (posedge clk)
if (rst)
begin
    i0     <= 21'b0;
    mul0_a <= 21'b0;
    mul1_a <= 21'b0;
    mul2_a <= 21'b0;
    mul3_a <= 21'b0;
    mul4_a <= 21'b0;
end
else
begin
    case (inport_idx_i)
    3'd0:
    begin
        i0     <= b01 + b45;
        mul0_a <= b23;
        mul1_a <= b67;
    end
    3'd1:
    begin
        mul0_a <= b01;
        mul1_a <= b67;
        mul2_a <= b45;
        mul3_a <= b23;
        mul4_a <= i0;
    end
    3'd2:
    begin
        i0 <= b01 - b45;
    end
    3'd3, 3'd4:
    begin
        mul0_a <= b01;
        mul1_a <= b67;
        mul2_a <= b45;
        mul3_a <= b23;
    end
    3'd5:
    begin
        mul0_a <= b23;
        mul1_a <= b67;
        mul4_a <= i0;
    end
    default: ;
    endcase
end

reg        out_stg0_valid_q;
reg [2:0]  out_stg0_idx_q;
reg        out_stg1_valid_q;
reg [2:0]  out_stg1_idx_q;
reg        out_stg2_valid_q;
reg [2:0]  out_stg2_idx_q;

always @ (posedge clk)
if (rst)
begin
    out_stg0_valid_q <= 1'b0; out_stg0_idx_q <= 3'b0;
    out_stg1_valid_q <= 1'b0; out_stg1_idx_q <= 3'b0;
    out_stg2_valid_q <= 1'b0; out_stg2_idx_q <= 3'b0;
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

wire signed [31:0] p0, p1, p2, p3, p4;

csmul #(.W(32), .IW(21), .MODE(0)) u_m0 (.a(mul0_a), .idx(out_stg0_idx_q), .p(p0));
csmul #(.W(32), .IW(21), .MODE(1)) u_m1 (.a(mul1_a), .idx(out_stg0_idx_q), .p(p1));
csmul #(.W(32), .IW(21), .MODE(2)) u_m2 (.a(mul2_a), .idx(out_stg0_idx_q), .p(p2));
csmul #(.W(32), .IW(21), .MODE(3)) u_m3 (.a(mul3_a), .idx(out_stg0_idx_q), .p(p3));
csmul #(.W(32), .IW(21), .MODE(4)) u_m4 (.a(mul4_a), .idx(out_stg0_idx_q), .p(p4));

reg signed [31:0] mul0_q, mul1_q, mul2_q, mul3_q, mul4_q;

always @ (posedge clk)
if (rst)
begin
    mul0_q <= 32'b0; mul1_q <= 32'b0; mul2_q <= 32'b0; mul3_q <= 32'b0; mul4_q <= 32'b0;
end
else
begin
    mul0_q <= p0;
    mul1_q <= p1;
    mul2_q <= p2;
    mul3_q <= p3;
    mul4_q <= p4;
end

wire signed [31:0] m0 = mul0_q;
wire signed [31:0] m1 = mul1_q;
wire signed [31:0] m2 = mul2_q;
wire signed [31:0] m3 = mul3_q;
wire signed [31:0] m4 = mul4_q;

reg signed [31:0] o_s6, o_s7;
reg signed [31:0] o_t0, o_t1, o_t2, o_t3, o_t4, o_t5, o_t6, o_t7;
reg signed [31:0] p5_q, p6_q;

always @ (posedge clk)
if (rst)
begin
    o_s6 <= 32'b0; o_s7 <= 32'b0;
    o_t0 <= 32'b0; o_t1 <= 32'b0; o_t2 <= 32'b0; o_t3 <= 32'b0;
    o_t4 <= 32'b0; o_t5 <= 32'b0; o_t6 <= 32'b0; o_t7 <= 32'b0;
    p5_q <= 32'b0; p6_q <= 32'b0;
end
else
begin
    case (out_stg1_idx_q)
    3'd0:
    begin
        o_t3 <= m0 + m1;
    end
    3'd1:
    begin
        o_s7 <= m0 + m1;
        o_s6 <= m2 + m3;
        o_t0 <= m4;
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3;
        o_t3 <= o_t0 - o_t3;
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= (m0 - m1) + (m2 - m3);
    end
    3'd4:
    begin
        o_t0 <= m0 - m1;
        o_t5 <= m2 - m3;
    end
    3'd5:
    begin
        o_t3 <= m0 - m1;
        o_t4 <= m4;
        o_t5 <= o_t0 - o_t5;
        o_t6 <= o_s7 - o_s6;
    end
    3'd6:
    begin
        o_t1 <= o_t4 + o_t3;
        o_t2 <= o_t4 - o_t3;
        o_t6 <= o_t6 - o_t5;
        o_t5 <= o_t5 + o_t6;
    end
    default:
    begin
        p5_q <= o_t6 * 32'sd181;
        p6_q <= o_t5 * 32'sd181;
    end
    endcase
end

wire signed [31:0] s5_w = (p5_q + (p5_q[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] s6_w = (p6_q + (p6_q[31] ? 32'sd255 : 32'sd0)) >>> 8;

reg signed [16:0] block_out [0:7];
reg signed [16:0] block_out_tmp;

always @ (posedge clk)
if (rst)
begin
    block_out[0] <= 17'b0; block_out[1] <= 17'b0; block_out[2] <= 17'b0; block_out[3] <= 17'b0;
    block_out[4] <= 17'b0; block_out[5] <= 17'b0; block_out[6] <= 17'b0; block_out[7] <= 17'b0;
    block_out_tmp <= 17'b0;
end
else if (out_stg2_valid_q)
begin
    if (out_stg2_idx_q == 3'd3)
    begin
        block_out[0]  <= (o_t0 + o_t7) >>> 15;
        block_out_tmp <= (o_t0 - o_t7) >>> 15;
        block_out[3]  <= (o_t3 + o_t4) >>> 15;
        block_out[4]  <= (o_t3 - o_t4) >>> 15;
    end

    if (out_stg2_idx_q == 3'd6)
        block_out[7] <= block_out_tmp;

    if (out_stg2_idx_q == 3'd7)
    begin
        block_out[2] <= (o_t2 + s5_w) >>> 15;
        block_out[5] <= (o_t2 - s5_w) >>> 15;
        block_out[1] <= (o_t1 + s6_w) >>> 15;
        block_out[6] <= (o_t1 - s6_w) >>> 15;
    end
end

reg [7:0] valid_q;

always @ (posedge clk)
if (rst)
    valid_q <= 8'b0;
else if (img_start_i)
    valid_q <= 8'b0;
else
    valid_q <= {valid_q[6:0], out_stg2_valid_q};

reg [5:0] ptr_q;

always @ (posedge clk)
if (rst)
    ptr_q <= 6'd0;
else if (img_start_i)
    ptr_q <= 6'd0;
else if (outport_valid_o)
    ptr_q <= ptr_q + 6'd1;

wire [7:0]  bsel = 8'b1 << ptr_q[2:0];
wire [16:0] bout0 [0:7];
wire [16:0] bout1 [0:3];
wire [16:0] bout2 [0:1];
genvar gi;
generate
for (gi=0;gi<8;gi=gi+1) begin : gb0
    assign bout0[gi] = block_out[gi] & {17{bsel[gi]}};
end
for (gi=0;gi<4;gi=gi+1) begin : gb1
    assign bout1[gi] = bout0[2*gi] | bout0[2*gi+1];
end
for (gi=0;gi<2;gi=gi+1) begin : gb2
    assign bout2[gi] = bout1[2*gi] | bout1[2*gi+1];
end
endgenerate
wire [16:0] bout_w = bout2[0] | bout2[1];

assign outport_valid_o = valid_q[6];
assign outport_data_o  = {{15{bout_w[16]}}, bout_w};
assign outport_idx_o   = {ptr_q[2:0], ptr_q[5:3]};

endmodule
