// Optimized transpose: 22-bit storage, per-bank duplicated address regs
// computed in parallel (no extra cycle).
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
reg [3:0]   rd_addr0_q, rd_addr1_q, rd_addr2_q, rd_addr3_q;
reg         block_rd0_q, block_rd1_q, block_rd2_q, block_rd3_q;

wire [4:0]  wr_ptr_w = {block_wr_q, inport_idx_i[3:0]};

wire [31:0] outport_data0_w;
wire [31:0] outport_data1_w;
wire [31:0] outport_data2_w;
wire [31:0] outport_data3_w;

wire wr0_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd0);
wire wr1_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd1);
wire wr2_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd2);
wire wr3_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd3);

jpeg_idct_transpose_ram u_ram0
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr0_w), .data0_o()
    ,.addr1_i({block_rd0_q, rd_addr0_q}), .data1_i(32'b0), .wr1_i(1'b0), .data1_o(outport_data0_w)
);
jpeg_idct_transpose_ram u_ram1
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr1_w), .data0_o()
    ,.addr1_i({block_rd1_q, rd_addr1_q}), .data1_i(32'b0), .wr1_i(1'b0), .data1_o(outport_data1_w)
);
jpeg_idct_transpose_ram u_ram2
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr2_w), .data0_o()
    ,.addr1_i({block_rd2_q, rd_addr2_q}), .data1_i(32'b0), .wr1_i(1'b0), .data1_o(outport_data2_w)
);
jpeg_idct_transpose_ram u_ram3
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr3_w), .data0_o()
    ,.addr1_i({block_rd3_q, rd_addr3_q}), .data1_i(32'b0), .wr1_i(1'b0), .data1_o(outport_data3_w)
);

reg [1:0] block_ready_q;

always @ (posedge clk)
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
        if (block_ready_q[block_rd_q] && outport_ready_i)
            next_state_r = STATE_SETUP;
    STATE_SETUP:
        next_state_r = STATE_ACTIVE;
    STATE_ACTIVE:
        if (outport_valid_o && rd_idx_q == 6'd63)
            next_state_r = STATE_IDLE;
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
begin
    rd_addr0_q <= 4'b0;
    rd_addr1_q <= 4'b0;
    rd_addr2_q <= 4'b0;
    rd_addr3_q <= 4'b0;
    block_rd0_q <= 1'b0;
    block_rd1_q <= 1'b0;
    block_rd2_q <= 1'b0;
    block_rd3_q <= 1'b0;
end
else
begin
    block_rd0_q <= block_rd_q;
    block_rd1_q <= block_rd_q;
    block_rd2_q <= block_rd_q;
    block_rd3_q <= block_rd_q;
    if (state_q == STATE_IDLE)
    begin
        rd_addr0_q <= 4'b0;
        rd_addr1_q <= 4'b0;
        rd_addr2_q <= 4'b0;
        rd_addr3_q <= 4'b0;
    end
    else if (state_q == STATE_SETUP)
    begin
        rd_addr0_q <= 4'd8;
        rd_addr1_q <= 4'd8;
        rd_addr2_q <= 4'd8;
        rd_addr3_q <= 4'd8;
    end
    else if (state_q == STATE_ACTIVE)
    begin
        case (rd_idx_q[2:0])
        3'd0: begin rd_addr0_q <= rd_addr0_q - 4'd8; rd_addr1_q <= rd_addr1_q - 4'd8; rd_addr2_q <= rd_addr2_q - 4'd8; rd_addr3_q <= rd_addr3_q - 4'd8; end
        3'd1: begin rd_addr0_q <= rd_addr0_q + 4'd8; rd_addr1_q <= rd_addr1_q + 4'd8; rd_addr2_q <= rd_addr2_q + 4'd8; rd_addr3_q <= rd_addr3_q + 4'd8; end
        3'd2: ;
        3'd3: begin rd_addr0_q <= rd_addr0_q - 4'd8; rd_addr1_q <= rd_addr1_q - 4'd8; rd_addr2_q <= rd_addr2_q - 4'd8; rd_addr3_q <= rd_addr3_q - 4'd8; end
        3'd4: begin rd_addr0_q <= rd_addr0_q + 4'd8; rd_addr1_q <= rd_addr1_q + 4'd8; rd_addr2_q <= rd_addr2_q + 4'd8; rd_addr3_q <= rd_addr3_q + 4'd8; end
        3'd5: begin rd_addr0_q <= rd_addr0_q - 4'd8; rd_addr1_q <= rd_addr1_q - 4'd8; rd_addr2_q <= rd_addr2_q - 4'd8; rd_addr3_q <= rd_addr3_q - 4'd8; end
        3'd6: begin rd_addr0_q <= rd_addr0_q + 4'd1; rd_addr1_q <= rd_addr1_q + 4'd1; rd_addr2_q <= rd_addr2_q + 4'd1; rd_addr3_q <= rd_addr3_q + 4'd1; end
        3'd7: begin rd_addr0_q <= rd_addr0_q + 4'd8; rd_addr1_q <= rd_addr1_q + 4'd8; rd_addr2_q <= rd_addr2_q + 4'd8; rd_addr3_q <= rd_addr3_q + 4'd8; end
        endcase
    end
end

assign outport_valid_o = (state_q == STATE_ACTIVE);
assign outport_idx_o   = rd_idx_q[2:0];
assign outport_data0_o = outport_data0_w;
assign outport_data1_o = outport_data1_w;
assign outport_data2_o = outport_data2_w;
assign outport_data3_o = outport_data3_w;

endmodule

module jpeg_idct_transpose_ram
(
     input           clk0_i
    ,input           rst0_i
    ,input  [  4:0]  addr0_i
    ,input  [ 31:0]  data0_i
    ,input           wr0_i
    ,input           clk1_i
    ,input           rst1_i
    ,input  [  4:0]  addr1_i
    ,input  [ 31:0]  data1_i
    ,input           wr1_i
    ,output [ 31:0]  data0_o
    ,output [ 31:0]  data1_o
);

reg [21:0] ram [31:0];
reg [21:0] ram_read0_q;
reg [21:0] ram_read1_q;

always @ (posedge clk0_i)
begin
    if (wr0_i)
        ram[addr0_i] <= data0_i[21:0];

    ram_read0_q <= ram[addr0_i];
end

always @ (posedge clk1_i)
begin
    if (wr1_i)
        ram[addr1_i] <= data1_i[21:0];

    ram_read1_q <= ram[addr1_i];
end

assign data0_o = {{10{ram_read0_q[21]}}, ram_read0_q};
assign data1_o = {{10{ram_read1_q[21]}}, ram_read1_q};

endmodule