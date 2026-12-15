//-----------------------------------------------------------------
// jpeg_idct_2d — full 8x8 2-D IDCT, bit-exact with core_jpeg
//-----------------------------------------------------------------

module idct1d
#(
  parameter IW = 16,
  parameter OW = 20,
  parameter SH = 11
)
(
  input  wire signed [IW-1:0] c0i,
  input  wire signed [IW-1:0] c1i,
  input  wire signed [IW-1:0] c2i,
  input  wire signed [IW-1:0] c3i,
  input  wire signed [IW-1:0] c4i,
  input  wire signed [IW-1:0] c5i,
  input  wire signed [IW-1:0] c6i,
  input  wire signed [IW-1:0] c7i,
  output wire        [OW-1:0] y0,
  output wire        [OW-1:0] y1,
  output wire        [OW-1:0] y2,
  output wire        [OW-1:0] y3,
  output wire        [OW-1:0] y4,
  output wire        [OW-1:0] y5,
  output wire        [OW-1:0] y6,
  output wire        [OW-1:0] y7
);

localparam signed [31:0] C1 = 32'sd4017;
localparam signed [31:0] C2 = 32'sd3784;
localparam signed [31:0] C3 = 32'sd3406;
localparam signed [31:0] C4 = 32'sd2896;
localparam signed [31:0] C5 = 32'sd2276;
localparam signed [31:0] C6 = 32'sd1567;
localparam signed [31:0] C7 = 32'sd799;

wire signed [31:0] c0 = {{(32-IW){c0i[IW-1]}}, c0i};
wire signed [31:0] c1 = {{(32-IW){c1i[IW-1]}}, c1i};
wire signed [31:0] c2 = {{(32-IW){c2i[IW-1]}}, c2i};
wire signed [31:0] c3 = {{(32-IW){c3i[IW-1]}}, c3i};
wire signed [31:0] c4 = {{(32-IW){c4i[IW-1]}}, c4i};
wire signed [31:0] c5 = {{(32-IW){c5i[IW-1]}}, c5i};
wire signed [31:0] c6 = {{(32-IW){c6i[IW-1]}}, c6i};
wire signed [31:0] c7 = {{(32-IW){c7i[IW-1]}}, c7i};

// even part
wire signed [31:0] s0 = (c0 + c4) * C4;
wire signed [31:0] s3 = c2 * C2 + c6 * C6;
wire signed [31:0] t0 = s0 + s3;
wire signed [31:0] t3 = s0 - s3;
wire signed [31:0] s1 = (c0 - c4) * C4;
wire signed [31:0] s2 = c2 * C6 - c6 * C2;
wire signed [31:0] t1 = s1 + s2;
wire signed [31:0] t2 = s1 - s2;

// odd part
wire signed [31:0] s7 = c1 * C1 + c7 * C7;
wire signed [31:0] s6 = c5 * C5 + c3 * C3;
wire signed [31:0] t7 = s6 + s7;
wire signed [31:0] s4 = c1 * C7 - c7 * C1;
wire signed [31:0] s5 = c5 * C3 - c3 * C5;
wire signed [31:0] t4 = s4 + s5;
wire signed [31:0] t5 = s4 - s5;
wire signed [31:0] t6 = s7 - s6;

// 1/sqrt(2): (x*181)/256, product wraps at 32b, signed trunc division
wire signed [31:0] u    = t6 - t5;
wire signed [31:0] v    = t5 + t6;
wire signed [31:0] pu   = u * 32'sd181;
wire signed [31:0] pv   = v * 32'sd181;
wire signed [31:0] pu_r = pu + (pu[31] ? 32'sd255 : 32'sd0);
wire signed [31:0] pv_r = pv + (pv[31] ? 32'sd255 : 32'sd0);
wire signed [31:0] qa   = pu_r >>> 8;
wire signed [31:0] qb   = pv_r >>> 8;

wire signed [31:0] r0 = (t0 + t7) >>> SH;
wire signed [31:0] r1 = (t1 + qb) >>> SH;
wire signed [31:0] r2 = (t2 + qa) >>> SH;
wire signed [31:0] r3 = (t3 + t4) >>> SH;
wire signed [31:0] r4 = (t3 - t4) >>> SH;
wire signed [31:0] r5 = (t2 - qa) >>> SH;
wire signed [31:0] r6 = (t1 - qb) >>> SH;
wire signed [31:0] r7 = (t0 - t7) >>> SH;

assign y0 = r0[OW-1:0];
assign y1 = r1[OW-1:0];
assign y2 = r2[OW-1:0];
assign y3 = r3[OW-1:0];
assign y4 = r4[OW-1:0];
assign y5 = r5[OW-1:0];
assign y6 = r6[OW-1:0];
assign y7 = r7[OW-1:0];

endmodule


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

//-----------------------------------------------------------------
// Input capture
//-----------------------------------------------------------------
reg signed [15:0] ev0, ev1, ev2, ev3;   // c0, c2, c4, c6
reg signed [15:0] od0, od1, od2, od3;   // c1, c3, c5, c7
reg [2:0]  in_row;
reg        in_blk;
reg        x_go;

always @(posedge clk) begin
    if (inport_valid_i && inport_idx_i == 3'd0) begin
        ev0 <= inport_data0_i;
        ev1 <= inport_data1_i;
        ev2 <= inport_data2_i;
        ev3 <= inport_data3_i;
    end
    if (inport_valid_i && inport_idx_i == 3'd1) begin
        od0 <= inport_data0_i;
        od1 <= inport_data1_i;
        od2 <= inport_data2_i;
        od3 <= inport_data3_i;
    end
end

always @(posedge clk) begin
    if (rst || img_start_i) begin
        in_row <= 3'd0;
        in_blk <= 1'b0;
        x_go   <= 1'b0;
    end else begin
        x_go <= 1'b0;
        if (inport_valid_i) begin
            if (inport_idx_i == 3'd1)
                x_go <= 1'b1;
            if (inport_idx_i == 3'd7) begin
                in_row <= in_row + 3'd1;
                if (in_row == 3'd7)
                    in_blk <= ~in_blk;
            end
        end
    end
end

//-----------------------------------------------------------------
// Row pass (x) — combinational, evaluated the cycle after idx==1
//-----------------------------------------------------------------
wire [19:0] rx [0:7];

idct1d #(.IW(16), .OW(20), .SH(11)) u_xpass
(
     .c0i(ev0), .c1i(od0), .c2i(ev1), .c3i(od1)
    ,.c4i(ev2), .c5i(od2), .c6i(ev3), .c7i(od3)
    ,.y0(rx[0]), .y1(rx[1]), .y2(rx[2]), .y3(rx[3])
    ,.y4(rx[4]), .y5(rx[5]), .y6(rx[6]), .y7(rx[7])
);

//-----------------------------------------------------------------
// Corner-turn: 2 sets x 8 columns x 8 entries of 20 bits,
// flattened index = set*64 + col*8 + entry.
// Row writes shift all 8 columns; column reads shift one column.
//-----------------------------------------------------------------
reg [19:0] tr [0:127];

reg        rd_busy;
reg [2:0]  rd_col;
reg [2:0]  rd_cnt;
reg        rd_blk;
reg [1:0]  blk_ready;
reg        y_go;

wire rd_start = !rd_busy && blk_ready[rd_blk];
wire rd_shift = rd_start || rd_busy;

wire [19:0] tail [0:15];
genvar gt;
generate
    for (gt = 0; gt < 16; gt = gt + 1) begin : gen_tail
        assign tail[gt] = tr[gt*8 + 7];
    end
endgenerate

wire [19:0] rd_data = tail[{rd_blk, rd_col}];

integer si, ji, ki;
always @(posedge clk) begin
    for (si = 0; si < 2; si = si + 1) begin
        for (ji = 0; ji < 8; ji = ji + 1) begin
            if ((x_go && (in_blk == si[0])) ||
                (rd_shift && (rd_blk == si[0]) && (rd_col == ji[2:0]))) begin
                for (ki = 7; ki > 0; ki = ki - 1)
                    tr[si*64 + ji*8 + ki] <= tr[si*64 + ji*8 + ki - 1];
                tr[si*64 + ji*8] <= rx[ji];
            end
        end
    end
end

//-----------------------------------------------------------------
// Read / column-pass control
//-----------------------------------------------------------------
always @(posedge clk) begin
    if (rst || img_start_i) begin
        rd_busy   <= 1'b0;
        rd_col    <= 3'd0;
        rd_cnt    <= 3'd0;
        rd_blk    <= 1'b0;
        blk_ready <= 2'b00;
        y_go      <= 1'b0;
    end else begin
        y_go <= 1'b0;

        if (x_go && (in_row == 3'd7))
            blk_ready[in_blk] <= 1'b1;

        if (rd_start) begin
            rd_busy <= 1'b1;
            rd_col  <= 3'd0;
            rd_cnt  <= 3'd1;
        end else if (rd_busy) begin
            if (rd_cnt == 3'd7) begin
                y_go   <= 1'b1;
                rd_cnt <= 3'd0;
                if (rd_col == 3'd7) begin
                    rd_busy <= 1'b0;
                    rd_col  <= 3'd0;
                    rd_blk  <= ~rd_blk;
                    blk_ready[rd_blk] <= 1'b0;
                end else begin
                    rd_col <= rd_col + 3'd1;
                end
            end else begin
                rd_cnt <= rd_cnt + 3'd1;
            end
        end
    end
end

//-----------------------------------------------------------------
// Column capture + column pass (y)
//-----------------------------------------------------------------
reg [19:0] g [0:7];

always @(posedge clk) begin
    if (rd_shift)
        g[rd_cnt] <= rd_data;
end

wire [16:0] ry [0:7];

idct1d #(.IW(20), .OW(17), .SH(15)) u_ypass
(
     .c0i(g[0]), .c1i(g[1]), .c2i(g[2]), .c3i(g[3])
    ,.c4i(g[4]), .c5i(g[5]), .c6i(g[6]), .c7i(g[7])
    ,.y0(ry[0]), .y1(ry[1]), .y2(ry[2]), .y3(ry[3])
    ,.y4(ry[4]), .y5(ry[5]), .y6(ry[6]), .y7(ry[7])
);

reg [16:0] res_y [0:7];

always @(posedge clk) begin
    if (y_go) begin
        res_y[0] <= ry[0];
        res_y[1] <= ry[1];
        res_y[2] <= ry[2];
        res_y[3] <= ry[3];
        res_y[4] <= ry[4];
        res_y[5] <= ry[5];
        res_y[6] <= ry[6];
        res_y[7] <= ry[7];
    end
end

//-----------------------------------------------------------------
// Output streamer
//-----------------------------------------------------------------
reg       y_act;
reg [2:0] y_idx;
reg [5:0] out_cnt;

always @(posedge clk) begin
    if (rst || img_start_i) begin
        y_act   <= 1'b0;
        y_idx   <= 3'd0;
        out_cnt <= 6'd0;
    end else begin
        if (y_go) begin
            y_act <= 1'b1;
            y_idx <= 3'd0;
        end else if (y_act) begin
            if (y_idx == 3'd7)
                y_act <= 1'b0;
            y_idx <= y_idx + 3'd1;
        end
        if (y_act)
            out_cnt <= out_cnt + 6'd1;
    end
end

wire [16:0] out_sel = res_y[y_idx];

assign outport_valid_o = y_act;
assign outport_data_o  = {{15{out_sel[16]}}, out_sel};
assign outport_idx_o   = {out_cnt[2:0], out_cnt[5:3]};

endmodule
