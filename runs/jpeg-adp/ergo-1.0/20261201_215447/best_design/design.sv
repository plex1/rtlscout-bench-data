`define jpeg_idct_2d jpeg_idct_2d_orig
`define jpeg_idct_transpose jpeg_idct_transpose_orig
`define jpeg_idct_transpose_ram jpeg_idct_transpose_ram_orig
`include "starting_point.v"
`undef jpeg_idct_2d
`undef jpeg_idct_transpose
`undef jpeg_idct_transpose_ram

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
    ,.inport_accept_o()
    ,.outport_valid_o(transpose_valid_w)
    ,.outport_data0_o(transpose_data0_w)
    ,.outport_data1_o(transpose_data1_w)
    ,.outport_data2_o(transpose_data2_w)
    ,.outport_data3_o(transpose_data3_w)
    ,.outport_idx_o(transpose_idx_w)
    ,.outport_ready_i(1'b1)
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

reg        block_wr_q;
reg        block_rd_q;
reg [5:0]  rd_idx_q;
reg [3:0]  rd_addr_q;
reg [1:0]  block_ready_q;
reg [1:0]  state_q;

wire [4:0] wr_ptr_w = {block_wr_q, inport_idx_i[3:0]};
wire wr0_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd0);
wire wr1_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd1);
wire wr2_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd2);
wire wr3_w = inport_valid_i && inport_accept_o && (inport_idx_i[5:4] == 2'd3);

jpeg_idct_transpose_ram u_ram0
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr0_w), .data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q}), .data1_i(32'b0), .wr1_i(1'b0)
    ,.data1_o(outport_data0_o)
);
jpeg_idct_transpose_ram u_ram1
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr1_w), .data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q}), .data1_i(32'b0), .wr1_i(1'b0)
    ,.data1_o(outport_data1_o)
);
jpeg_idct_transpose_ram u_ram2
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr2_w), .data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q}), .data1_i(32'b0), .wr1_i(1'b0)
    ,.data1_o(outport_data2_o)
);
jpeg_idct_transpose_ram u_ram3
(
     .clk0_i(clk), .rst0_i(rst), .clk1_i(clk), .rst1_i(rst)
    ,.addr0_i(wr_ptr_w), .data0_i(inport_data_i), .wr0_i(wr3_w), .data0_o()
    ,.addr1_i({block_rd_q, rd_addr_q}), .data1_i(32'b0), .wr1_i(1'b0)
    ,.data1_o(outport_data3_o)
);

localparam STATE_IDLE   = 2'd0;
localparam STATE_SETUP  = 2'd1;
localparam STATE_ACTIVE = 2'd2;

always @ (posedge clk)
if (rst) begin
    block_ready_q <= 2'b0;
    block_wr_q    <= 1'b0;
    block_rd_q    <= 1'b0;
end else if (img_start_i) begin
    block_ready_q <= 2'b0;
    block_wr_q    <= 1'b0;
    block_rd_q    <= 1'b0;
end else begin
    if (inport_valid_i && inport_idx_i == 6'd63 && inport_accept_o) begin
        block_ready_q[block_wr_q] <= 1'b1;
        block_wr_q                <= ~block_wr_q;
    end
    if (outport_valid_o && rd_idx_q[5:0] == 6'd63) begin
        block_ready_q[block_rd_q] <= 1'b0;
        block_rd_q <= ~block_rd_q;
    end
end
assign inport_accept_o = ~block_ready_q[block_wr_q];

wire start_read_w = block_ready_q[block_rd_q] && outport_ready_i;
wire active_done_w = outport_valid_o && rd_idx_q == 6'd63;

wire [1:0] next_state_w = (state_q == STATE_IDLE)  ? (start_read_w ? STATE_SETUP : STATE_IDLE) :
                          (state_q == STATE_SETUP) ? STATE_ACTIVE :
                          (state_q == STATE_ACTIVE)? (active_done_w ? STATE_IDLE : STATE_ACTIVE) :
                          STATE_IDLE;

always @ (posedge clk)
if (rst)
    state_q <= STATE_IDLE;
else if (img_start_i)
    state_q <= STATE_IDLE;
else
    state_q <= next_state_w;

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
else if (state_q == STATE_ACTIVE) begin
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

reg [31:0] ram [31:0];
reg [31:0] ram_read1_q;

always @ (posedge clk0_i)
begin
    if (wr0_i)
        ram[addr0_i] <= data0_i;
end

always @ (posedge clk1_i)
begin
    ram_read1_q <= ram[addr1_i];
end

assign data1_o = ram_read1_q;
assign data0_o = 32'b0;

endmodule
