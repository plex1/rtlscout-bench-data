//-----------------------------------------------------------------
// jpeg_idct_2d : optimized 8x8 2-D IDCT (bit-exact with core_jpeg)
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

wire        x_valid_w;
wire [19:0] x_data_w;
wire [ 5:0] x_idx_w;

idct1d #(.IN_W(16), .OUT_SHIFT(11), .OUT_W(20))
u_idct_x
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.valid_i(inport_valid_i)
    ,.idx_i(inport_idx_i)
    ,.d0_i(inport_data0_i)
    ,.d1_i(inport_data1_i)
    ,.d2_i(inport_data2_i)
    ,.d3_i(inport_data3_i)
    ,.valid_o(x_valid_w)
    ,.data_o(x_data_w)
    ,.idx_o(x_idx_w)
);

wire        t_valid_w;
wire [19:0] t_d0_w, t_d1_w, t_d2_w, t_d3_w;
wire [ 2:0] t_idx_w;

idct_transpose #(.W(20))
u_transpose
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.valid_i(x_valid_w)
    ,.data_i(x_data_w)
    ,.idx_i(x_idx_w)
    ,.valid_o(t_valid_w)
    ,.d0_o(t_d0_w)
    ,.d1_o(t_d1_w)
    ,.d2_o(t_d2_w)
    ,.d3_o(t_d3_w)
    ,.idx_o(t_idx_w)
);

wire [31:0] y_data_w;

idct1d #(.IN_W(20), .OUT_SHIFT(15), .OUT_W(32), .PERMUTE(1))
u_idct_y
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.valid_i(t_valid_w)
    ,.idx_i(t_idx_w)
    ,.d0_i(t_d0_w)
    ,.d1_i(t_d1_w)
    ,.d2_i(t_d2_w)
    ,.d3_i(t_d3_w)
    ,.valid_o(outport_valid_o)
    ,.data_o(y_data_w)
    ,.idx_o(outport_idx_o)
);

assign outport_data_o = y_data_w;

endmodule

//-----------------------------------------------------------------
// 1-D IDCT pass (AAN factorised, 5 time-shared constant multipliers)
//-----------------------------------------------------------------
module idct1d
#(
     parameter IN_W      = 16
    ,parameter OUT_SHIFT = 11
    ,parameter OUT_W     = 20
    ,parameter PERMUTE   = 0
)
(
     input                clk
    ,input                rst
    ,input                img_start_i
    ,input                valid_i
    ,input  [2:0]         idx_i
    ,input  [IN_W-1:0]    d0_i
    ,input  [IN_W-1:0]    d1_i
    ,input  [IN_W-1:0]    d2_i
    ,input  [IN_W-1:0]    d3_i
    ,output               valid_o
    ,output [OUT_W-1:0]   data_o
    ,output [5:0]         idx_o
);

localparam MW = IN_W + 1;

localparam [11:0] C1 = 12'd4017;
localparam [11:0] C2 = 12'd3784;
localparam [11:0] C3 = 12'd3406;
localparam [11:0] C4 = 12'd2896;
localparam [11:0] C5 = 12'd2276;
localparam [11:0] C6 = 12'd1567;
localparam [11:0] C7 = 12'd799;

wire signed [MW-1:0] d0 = {d0_i[IN_W-1], d0_i};
wire signed [MW-1:0] d1 = {d1_i[IN_W-1], d1_i};
wire signed [MW-1:0] d2 = {d2_i[IN_W-1], d2_i};
wire signed [MW-1:0] d3 = {d3_i[IN_W-1], d3_i};

//-----------------------------------------------------------------
// Multiplier operand setup
//-----------------------------------------------------------------
reg signed [MW-1:0] i0;
reg signed [MW-1:0] ma0, ma1, ma2, ma3, ma4;
reg [2:0] midx;

always @ (posedge clk)
begin
    midx <= idx_i;
    case (idx_i)
    3'd0:
    begin
        i0  <= d0 + d2;
        ma0 <= d1;
        ma1 <= d3;
    end
    3'd1:
    begin
        ma0 <= d0;
        ma1 <= d3;
        ma2 <= d2;
        ma3 <= d1;
        ma4 <= i0;
    end
    3'd2:
    begin
        i0  <= d0 - d2;
    end
    3'd3, 3'd4:
    begin
        ma0 <= d0;
        ma1 <= d3;
        ma2 <= d2;
        ma3 <= d1;
    end
    3'd5:
    begin
        ma0 <= d1;
        ma1 <= d3;
        ma4 <= i0;
    end
    default: ;
    endcase
end

//-----------------------------------------------------------------
// Constant select + multipliers
//-----------------------------------------------------------------
reg [11:0] k0, k1, k2, k3, k4;

always @ *
begin
    case (midx)
    3'd0:    begin k0 = C2; k1 = C6; k2 = 12'd0; k3 = 12'd0; k4 = 12'd0; end
    3'd1:    begin k0 = C1; k1 = C7; k2 = C5;   k3 = C3;   k4 = C4;    end
    3'd3,
    3'd4:    begin k0 = C7; k1 = C1; k2 = C3;   k3 = C5;   k4 = 12'd0; end
    3'd5:    begin k0 = C6; k1 = C2; k2 = 12'd0; k3 = 12'd0; k4 = C4;    end
    default: begin k0 = 12'd0; k1 = 12'd0; k2 = 12'd0; k3 = 12'd0; k4 = 12'd0; end
    endcase
end

reg signed [31:0] pr0, pr1, pr2, pr3, pr4;

always @ (posedge clk)
begin
    pr0 <= ma0 * $signed({1'b0, k0});
    pr1 <= ma1 * $signed({1'b0, k1});
    pr2 <= ma2 * $signed({1'b0, k2});
    pr3 <= ma3 * $signed({1'b0, k3});
    pr4 <= ma4 * $signed({1'b0, k4});
end

reg signed [31:0] p0, p1, p2, p3, p4;

always @ (posedge clk)
begin
    p0 <= pr0;
    p1 <= pr1;
    p2 <= pr2;
    p3 <= pr3;
    p4 <= pr4;
end

//-----------------------------------------------------------------
// Control pipeline
//-----------------------------------------------------------------
reg [2:0] idx2, idx3, idx4;
reg       v1, v2, v3, v4;

always @ (posedge clk)
if (rst)
begin
    idx2 <= 3'd0;
    idx3 <= 3'd0;
    idx4 <= 3'd0;
    v1   <= 1'b0;
    v2   <= 1'b0;
    v3   <= 1'b0;
    v4   <= 1'b0;
end
else
begin
    idx2 <= midx;
    idx3 <= idx2;
    idx4 <= idx3;
    v1   <= valid_i;
    v2   <= v1;
    v3   <= v2;
    v4   <= v3;
end

//-----------------------------------------------------------------
// Butterfly stage
//-----------------------------------------------------------------
reg signed [31:0] o_s5, o_s6, o_s7;
reg signed [31:0] o_t0, o_t1, o_t2, o_t3, o_t4, o_t5, o_t6, o_t7;
reg signed [31:0] o_t6_5, o_t5_6;

function signed [31:0] div181;
    input signed [31:0] x;
    reg signed [31:0] p;
    begin
        p = (x <<< 7) + (x <<< 5) + (x <<< 4) + (x <<< 2) + x;
        if (p[31])
            div181 = (p + 32'd255) >>> 8;
        else
            div181 = p >>> 8;
    end
endfunction

always @ (posedge clk)
begin
    case (idx3)
    3'd0:
    begin
        o_t3 <= p0 + p1;
    end
    3'd1:
    begin
        o_s7 <= p0 + p1;
        o_s6 <= p2 + p3;
        o_t0 <= p4;
    end
    3'd2:
    begin
        o_t0 <= o_t0 + o_t3;
        o_t3 <= o_t0 - o_t3;
        o_t7 <= o_s6 + o_s7;
    end
    3'd3:
    begin
        o_t4 <= (p0 - p1) + (p2 - p3);
    end
    3'd4:
    begin
        o_t0 <= p0 - p1;
        o_s5 <= p2 - p3;
    end
    3'd5:
    begin
        o_t3 <= p0 - p1;
        o_t4 <= p4;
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
    3'd7:
    begin
        o_s5 <= div181(o_t6_5);
        o_s6 <= div181(o_t5_6);
    end
    default: ;
    endcase
end

//-----------------------------------------------------------------
// Output register file
//-----------------------------------------------------------------
reg [OUT_W-1:0] bo0, bo1, bo2, bo3, bo4, bo5, bo6, bo7;

always @ (posedge clk)
if (v4)
begin
    if (idx4 == 3'd3)
    begin
        bo0 <= (o_t0 + o_t7) >>> OUT_SHIFT;
        bo7 <= (o_t0 - o_t7) >>> OUT_SHIFT;
        bo3 <= (o_t3 + o_t4) >>> OUT_SHIFT;
        bo4 <= (o_t3 - o_t4) >>> OUT_SHIFT;
    end
    if (idx4 == 3'd7)
    begin
        bo2 <= (o_t2 + o_s5) >>> OUT_SHIFT;
        bo5 <= (o_t2 - o_s5) >>> OUT_SHIFT;
        bo1 <= (o_t1 + o_s6) >>> OUT_SHIFT;
        bo6 <= (o_t1 - o_s6) >>> OUT_SHIFT;
    end
end

reg [7:0] vq;
reg [5:0] ptr_q;

always @ (posedge clk)
if (rst)
begin
    vq    <= 8'b0;
    ptr_q <= 6'd0;
end
else if (img_start_i)
begin
    vq    <= 8'b0;
    ptr_q <= 6'd0;
end
else
begin
    vq <= {vq[6:0], v4};
    if (vq[7])
        ptr_q <= ptr_q + 6'd1;
end

assign valid_o = vq[7];

reg [OUT_W-1:0] data_r;
always @ *
begin
    case (ptr_q[2:0])
    3'd0: data_r = bo0;
    3'd1: data_r = bo1;
    3'd2: data_r = bo2;
    3'd3: data_r = bo3;
    3'd4: data_r = bo4;
    3'd5: data_r = bo5;
    3'd6: data_r = bo6;
    default: data_r = bo7;
    endcase
end

assign data_o = data_r;
generate
if (PERMUTE)
    assign idx_o = {ptr_q[2:0], ptr_q[5:3]};
else
    assign idx_o = ptr_q;
endgenerate

endmodule

//-----------------------------------------------------------------
// Double buffered corner turn (4 x 32 x W register files)
//-----------------------------------------------------------------
module idct_transpose
#(
     parameter W = 20
)
(
     input            clk
    ,input            rst
    ,input            img_start_i
    ,input            valid_i
    ,input  [W-1:0]   data_i
    ,input  [5:0]     idx_i
    ,output           valid_o
    ,output [W-1:0]   d0_o
    ,output [W-1:0]   d1_o
    ,output [W-1:0]   d2_o
    ,output [W-1:0]   d3_o
    ,output [2:0]     idx_o
);

localparam [1:0] STATE_IDLE   = 2'd0;
localparam [1:0] STATE_SETUP  = 2'd1;
localparam [1:0] STATE_ACTIVE = 2'd2;

reg         block_wr_q;
reg         block_rd_q;
reg [1:0]   block_ready_q;
reg [1:0]   state_q;
reg [5:0]   rd_idx_q;
reg [3:0]   rd_addr_q;

wire accept_w = ~block_ready_q[block_wr_q];

wire wr0_w = valid_i & accept_w & (idx_i[5:4] == 2'd0);
wire wr1_w = valid_i & accept_w & (idx_i[5:4] == 2'd1);
wire wr2_w = valid_i & accept_w & (idx_i[5:4] == 2'd2);
wire wr3_w = valid_i & accept_w & (idx_i[5:4] == 2'd3);

wire [4:0] waddr_w = {block_wr_q, idx_i[3:0]};
wire [4:0] raddr_w = {block_rd_q, rd_addr_q};

reg [W-1:0] mem0 [0:31];
reg [W-1:0] mem1 [0:31];
reg [W-1:0] mem2 [0:31];
reg [W-1:0] mem3 [0:31];

reg [W-1:0] rd0_q, rd1_q, rd2_q, rd3_q;

always @ (posedge clk)
begin
    if (wr0_w) mem0[waddr_w] <= data_i;
    rd0_q <= mem0[raddr_w];
end

always @ (posedge clk)
begin
    if (wr1_w) mem1[waddr_w] <= data_i;
    rd1_q <= mem1[raddr_w];
end

always @ (posedge clk)
begin
    if (wr2_w) mem2[waddr_w] <= data_i;
    rd2_q <= mem2[raddr_w];
end

always @ (posedge clk)
begin
    if (wr3_w) mem3[waddr_w] <= data_i;
    rd3_q <= mem3[raddr_w];
end

always @ (posedge clk)
if (rst)
begin
    block_ready_q <= 2'b0;
    block_wr_q    <= 1'b0;
    block_rd_q    <= 1'b0;
    state_q       <= STATE_IDLE;
    rd_idx_q      <= 6'd0;
    rd_addr_q     <= 4'd0;
end
else if (img_start_i)
begin
    block_ready_q <= 2'b0;
    block_wr_q    <= 1'b0;
    block_rd_q    <= 1'b0;
    state_q       <= STATE_IDLE;
    rd_idx_q      <= 6'd0;
    rd_addr_q     <= 4'd0;
end
else
begin
    if (valid_i && accept_w && (idx_i == 6'd63))
    begin
        block_ready_q[block_wr_q] <= 1'b1;
        block_wr_q                <= ~block_wr_q;
    end

    case (state_q)
    STATE_IDLE:
    begin
        rd_addr_q <= 4'd0;
        if (block_ready_q[block_rd_q])
            state_q <= STATE_SETUP;
    end
    STATE_SETUP:
    begin
        rd_addr_q <= 4'd0;
        state_q   <= STATE_ACTIVE;
    end
    STATE_ACTIVE:
    begin
        rd_idx_q  <= rd_idx_q + 6'd1;
        rd_addr_q <= {rd_idx_q[0] ^ rd_idx_q[2], rd_idx_q[5:3]};
        if (rd_idx_q == 6'd63)
        begin
            state_q                 <= STATE_IDLE;
            block_ready_q[block_rd_q] <= 1'b0;
            block_rd_q              <= ~block_rd_q;
        end
    end
    default: ;
    endcase
end

// read address: address used in cycle n of ACTIVE
wire [5:0] nbeat_w = rd_idx_q;

assign valid_o = (state_q == STATE_ACTIVE);
assign idx_o   = rd_idx_q[2:0];
assign d0_o    = rd0_q;
assign d1_o    = rd1_q;
assign d2_o    = rd2_q;
assign d3_o    = rd3_q;

endmodule
