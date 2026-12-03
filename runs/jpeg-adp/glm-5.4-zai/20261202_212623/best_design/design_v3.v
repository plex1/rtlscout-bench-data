//-----------------------------------------------------------------
// jpeg_idct_2d -- v3: two-stage corner turn.
//   Store: xA/xB[row][col] double buffered (written 1 value per beat).
//   Column buffer: colbuf[row] holds column g of the block being read,
//   re-loaded every 8 beats via an 8:1 column mux (+ bank select).
//   Output: lane i = colbuf[2i + s], s = rd_idx[0]^rd_idx[2] (the
//   serializer's even/odd beat pattern maps exactly onto even/odd rows).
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
wire [ 19:0]  idct_x_data_w;
wire [  5:0]  idct_x_idx_w;
wire          idct_x_accept_w;

jpeg_idct_1d #(.IN_W(16), .OUT_SHIFT(11), .OUT_W(20), .TW(31), .MQ_W(29), .PERM(0))
u_idct_x
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.inport_valid_i(inport_valid_i)
    ,.d0(inport_data0_i)
    ,.d1(inport_data1_i)
    ,.d2(inport_data2_i)
    ,.d3(inport_data3_i)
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
    ,.inport_data_i(idct_x_data_w)
    ,.inport_idx_i(idct_x_idx_w)
    ,.inport_accept_o(idct_x_accept_w)
    ,.outport_valid_o(transpose_valid_w)
    ,.outport_data0_o(transpose_data0_w)
    ,.outport_data1_o(transpose_data1_w)
    ,.outport_data2_o(transpose_data2_w)
    ,.outport_data3_o(transpose_data3_w)
    ,.outport_idx_o(transpose_idx_w)
);

jpeg_idct_1d #(.IN_W(20), .OUT_SHIFT(15), .OUT_W(17), .TW(32), .MQ_W(32), .PERM(1))
u_idct_y
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.inport_valid_i(transpose_valid_w)
    ,.d0(transpose_data0_w)
    ,.d1(transpose_data1_w)
    ,.d2(transpose_data2_w)
    ,.d3(transpose_data3_w)
    ,.inport_idx_i(transpose_idx_w)
    ,.outport_valid_o(outport_valid_o)
    ,.outport_data_o(outport_data_o)
    ,.outport_idx_o(outport_idx_o)
);

endmodule

//-----------------------------------------------------------------
// One 1-D pass (AAN-style, constants x4096, 5 time-shared multipliers)
//-----------------------------------------------------------------
module jpeg_idct_1d
#(
     parameter IN_W      = 16
    ,parameter OUT_SHIFT = 11
    ,parameter OUT_W     = 20
    ,parameter TW        = 31
    ,parameter MQ_W      = 29
    ,parameter PERM      = 0
)
(
     input                     clk
    ,input                     rst
    ,input                     img_start_i
    ,input                     inport_valid_i
    ,input  signed [IN_W-1:0]  d0
    ,input  signed [IN_W-1:0]  d1
    ,input  signed [IN_W-1:0]  d2
    ,input  signed [IN_W-1:0]  d3
    ,input  [  2:0]            inport_idx_i
    ,output                    outport_valid_o
    ,output signed [OUT_W-1:0] outport_data_o
    ,output [  5:0]            outport_idx_o
);

localparam [12:0] C1 = 13'd4017;
localparam [12:0] C2 = 13'd3784;
localparam [12:0] C3 = 13'd3406;
localparam [12:0] C4 = 13'd2896;
localparam [12:0] C5 = 13'd2276;
localparam [12:0] C6 = 13'd1567;
localparam [12:0] C7 = 13'd799;

reg signed [IN_W:0]   i0;
reg signed [IN_W-1:0] ma0, ma1, ma2, ma3;
reg signed [IN_W:0]   ma4;
reg signed [12:0]     mb0, mb1, mb2, mb3, mb4;

always @ (posedge clk)
if (rst)
begin
    i0  <= {(IN_W+1){1'b0}};
    ma0 <= {IN_W{1'b0}};  mb0 <= 13'b0;
    ma1 <= {IN_W{1'b0}};  mb1 <= 13'b0;
    ma2 <= {IN_W{1'b0}};  mb2 <= 13'b0;
    ma3 <= {IN_W{1'b0}};  mb3 <= 13'b0;
    ma4 <= {(IN_W+1){1'b0}}; mb4 <= 13'b0;
end
else
begin
    case (inport_idx_i)
    3'd0:
    begin
        i0  <= d0 + d2;
        ma0 <= d1;  mb0 <= C2;
        ma1 <= d3;  mb1 <= C6;
    end
    3'd1:
    begin
        ma0 <= d0;  mb0 <= C1;
        ma1 <= d3;  mb1 <= C7;
        ma2 <= d2;  mb2 <= C5;
        ma3 <= d1;  mb3 <= C3;
        ma4 <= i0;  mb4 <= C4;
    end
    3'd2:
    begin
        i0  <= d0 - d2;
    end
    3'd3, 3'd4:
    begin
        ma0 <= d0;  mb0 <= C7;
        ma1 <= d3;  mb1 <= C1;
        ma2 <= d2;  mb2 <= C3;
        ma3 <= d1;  mb3 <= C5;
    end
    3'd5:
    begin
        ma0 <= d1;  mb0 <= C6;
        ma1 <= d3;  mb1 <= C2;
        ma4 <= i0;  mb4 <= C4;
    end
    default:
        ;
    endcase
end

reg signed [MQ_W-1:0] q0, q1, q2, q3, q4;

always @ (posedge clk)
if (rst)
begin
    q0 <= {MQ_W{1'b0}};
    q1 <= {MQ_W{1'b0}};
    q2 <= {MQ_W{1'b0}};
    q3 <= {MQ_W{1'b0}};
    q4 <= {MQ_W{1'b0}};
end
else
begin
    q0 <= ma0 * mb0;
    q1 <= ma1 * mb1;
    q2 <= ma2 * mb2;
    q3 <= ma3 * mb3;
    q4 <= ma4 * mb4;
end

reg       stg0_valid_q;
reg [2:0] stg0_idx_q;
reg       stg1_valid_q;
reg [2:0] stg1_idx_q;

always @ (posedge clk)
if (rst)
begin
    stg0_valid_q <= 1'b0;
    stg0_idx_q   <= 3'b0;
    stg1_valid_q <= 1'b0;
    stg1_idx_q   <= 3'b0;
end
else
begin
    stg0_valid_q <= inport_valid_i;
    stg0_idx_q   <= inport_idx_i;
    stg1_valid_q <= stg0_valid_q;
    stg1_idx_q   <= stg0_idx_q;
end

reg signed [TW-1:0] o_s5;
reg signed [TW-1:0] o_s6;
reg signed [TW-1:0] o_s7;
reg signed [TW-1:0] o_t0;
reg signed [TW-1:0] o_t1;
reg signed [TW-1:0] o_t2;
reg signed [TW-1:0] o_t3;
reg signed [TW-1:0] o_t4;
reg signed [TW-1:0] o_t5;
reg signed [TW-1:0] o_t6;
reg signed [TW-1:0] o_t7;
reg signed [TW-1:0] o_t6_5;
reg signed [TW-1:0] o_t5_6;

wire signed [TW-1:0] t4_w = (q0 - q1) + (q2 - q3);

// (x * 181) / 256 in 32-bit signed context (wrap-around, trunc toward 0)
function signed [31:0] div256;
    input signed [31:0] x;
    reg signed [31:0] p;
    reg signed [31:0] sh;
    begin
        p  = x * 181;
        sh = p >>> 8;
        div256 = sh + {{31{1'b0}}, p[31] & (|p[7:0])};
    end
endfunction

wire signed [31:0] s5_w = div256(o_t6_5);
wire signed [31:0] s6_w = div256(o_t5_6);

reg  signed [OUT_W-1:0] block_out[0:7];
reg  signed [OUT_W-1:0] block_out_tmp;

always @ (posedge clk)
if (rst)
begin
    o_s5   <= {TW{1'b0}};
    o_s6   <= {TW{1'b0}};
    o_s7   <= {TW{1'b0}};
    o_t0   <= {TW{1'b0}};
    o_t1   <= {TW{1'b0}};
    o_t2   <= {TW{1'b0}};
    o_t3   <= {TW{1'b0}};
    o_t4   <= {TW{1'b0}};
    o_t5   <= {TW{1'b0}};
    o_t6   <= {TW{1'b0}};
    o_t7   <= {TW{1'b0}};
    o_t6_5 <= {TW{1'b0}};
    o_t5_6 <= {TW{1'b0}};
    block_out[0] <= {OUT_W{1'b0}};
    block_out[1] <= {OUT_W{1'b0}};
    block_out[2] <= {OUT_W{1'b0}};
    block_out[3] <= {OUT_W{1'b0}};
    block_out[4] <= {OUT_W{1'b0}};
    block_out[5] <= {OUT_W{1'b0}};
    block_out[6] <= {OUT_W{1'b0}};
    block_out[7] <= {OUT_W{1'b0}};
    block_out_tmp <= {OUT_W{1'b0}};
end
else
begin
    case (stg1_idx_q)
    3'd0:
    begin
        o_t3 <= q0 + q1;
    end
    3'd1:
    begin
        o_s7 <= q0 + q1;
        o_s6 <= q2 + q3;
        o_t0 <= q4;
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3;
        o_t3 <= o_t0 - o_t3;
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= t4_w;
    end
    3'd4:
    begin
        o_t0 <= q0 - q1;
        o_s5 <= q2 - q3;
    end
    3'd5:
    begin
        o_t3 <= q0 - q1;
        o_t4 <= q4;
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
        ;
    endcase

    if (stg1_valid_q)
    begin
        if (stg1_idx_q == 3'd3)
        begin
            block_out[0]   <= (o_t0 + o_t7) >>> OUT_SHIFT;
            block_out_tmp  <= (o_t0 - o_t7) >>> OUT_SHIFT;
            block_out[3]   <= (o_t3 + t4_w) >>> OUT_SHIFT;
            block_out[4]   <= (o_t3 - t4_w) >>> OUT_SHIFT;
        end
        if (stg1_idx_q == 3'd6)
            block_out[7]   <= block_out_tmp;
        if (stg1_idx_q == 3'd7)
        begin
            block_out[2]   <= (o_t2 + s5_w) >>> OUT_SHIFT;
            block_out[5]   <= (o_t2 - s5_w) >>> OUT_SHIFT;
            block_out[1]   <= (o_t1 + s6_w) >>> OUT_SHIFT;
            block_out[6]   <= (o_t1 - s6_w) >>> OUT_SHIFT;
        end
    end
end

reg [6:0] valid_q;

always @ (posedge clk)
if (rst)
    valid_q  <= 7'b0;
else if (img_start_i)
    valid_q  <= 7'b0;
else
    valid_q <= {valid_q[5:0], stg1_valid_q};

reg [5:0] ptr_q;

always @ (posedge clk )
if (rst)
    ptr_q <= 6'd0;
else if (img_start_i)
    ptr_q <= 6'd0;
else if (outport_valid_o)
    ptr_q <= ptr_q + 6'd1;

assign outport_valid_o = valid_q[6];
assign outport_data_o  = block_out[ptr_q[2:0]];
assign outport_idx_o   = PERM ? {ptr_q[2:0], ptr_q[5:3]} : ptr_q;

endmodule

//-----------------------------------------------------------------
// Corner turn: double-buffered row-major store + column buffer
//-----------------------------------------------------------------
module jpeg_idct_transpose
(
     input                   clk
    ,input                   rst
    ,input                   img_start_i
    ,input                   inport_valid_i
    ,input  signed [19:0]    inport_data_i
    ,input  [  5:0]          inport_idx_i
    ,output                  inport_accept_o
    ,output                  outport_valid_o
    ,output signed [19:0]    outport_data0_o
    ,output signed [19:0]    outport_data1_o
    ,output signed [19:0]    outport_data2_o
    ,output signed [19:0]    outport_data3_o
    ,output [  2:0]          outport_idx_o
);

// double buffered row-major store: index {row[2:0], col[2:0]}
reg signed [19:0] xA[0:63];
reg signed [19:0] xB[0:63];

// column buffer: colbuf[row] = pixel(row, current column) of the block read
reg signed [19:0] colbuf[0:7];

reg       bank_q;        // write bank
reg       block_rd_q;    // read bank
reg [1:0] block_ready_q;
reg [5:0] rd_idx_q;

localparam STATE_IDLE   = 2'd0;
localparam STATE_SETUP  = 2'd1;
localparam STATE_ACTIVE = 2'd2;

reg [1:0] state_q;
reg [1:0] next_state_r;

always @*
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

assign outport_valid_o = (state_q == STATE_ACTIVE);
assign outport_idx_o   = rd_idx_q[2:0];

// write side
wire       wr_w  = inport_valid_i && inport_accept_o;
wire [5:0] widx  = inport_idx_i[5:0];

// column buffer load: during SETUP (column 0) and at the last beat of
// every 8-beat group (column of the next group)
wire [2:0] col_sel = (state_q == STATE_SETUP) ? 3'd0 : (rd_idx_q[5:3] + 3'd1);
wire       colbuf_ld = (state_q == STATE_SETUP) ||
                       (state_q == STATE_ACTIVE && rd_idx_q[2:0] == 3'd7);

integer r;
always @ (posedge clk)
begin
    if (wr_w)
    begin
        if (bank_q) xB[widx] <= inport_data_i;
        else        xA[widx] <= inport_data_i;
    end

    if (colbuf_ld)
    begin
        for (r = 0; r < 8; r = r + 1)
            colbuf[r] <= block_rd_q ? xB[r*8 + col_sel] : xA[r*8 + col_sel];
    end
end

// read side: lane i = colbuf[2i + s]
wire s_sel = rd_idx_q[0] ^ rd_idx_q[2];

assign outport_data0_o = s_sel ? colbuf[1] : colbuf[0];
assign outport_data1_o = s_sel ? colbuf[3] : colbuf[2];
assign outport_data2_o = s_sel ? colbuf[5] : colbuf[4];
assign outport_data3_o = s_sel ? colbuf[7] : colbuf[6];

// bank / ready control
always @ (posedge clk)
if (rst)
begin
    block_ready_q <= 2'b0;
    bank_q        <= 1'b0;
    block_rd_q    <= 1'b0;
end
else if (img_start_i)
begin
    block_ready_q <= 2'b0;
    bank_q        <= 1'b0;
    block_rd_q    <= 1'b0;
end
else
begin
    if (inport_valid_i && inport_idx_i == 6'd63 && inport_accept_o)
    begin
        block_ready_q[bank_q] <= 1'b1;
        bank_q                <= ~bank_q;
    end

    if (outport_valid_o && rd_idx_q == 6'd63)
    begin
        block_ready_q[block_rd_q] <= 1'b0;
        block_rd_q <= ~block_rd_q;
    end
end

assign inport_accept_o = ~block_ready_q[bank_q];

endmodule
