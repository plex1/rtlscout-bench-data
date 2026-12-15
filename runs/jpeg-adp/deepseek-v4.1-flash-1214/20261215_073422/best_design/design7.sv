//-----------------------------------------------------------------
// jpeg_idct_2d — full 8x8 2-D IDCT, bit-exact with core_jpeg
//
//  * 1-D pass: fully parallel constant multipliers written as
//    explicit CSD shift-add trees (balanced, 2-3 adder levels),
//    4 register stages: Q(products) S(s values) U(p/u/v/t1/t2)
//    V(*181) and a combinational final add+shift.
//  * Corner turn: 2 banks x 8 columns x 8 entries x 20b, each column
//    an 8-deep shift register (row write shifts all 8 columns of a
//    bank, column read shifts one column out serially).
//-----------------------------------------------------------------

module idct1d_core
#(
  parameter IW = 16,
  parameter PW = 28,   // product width (signed)
  parameter OW = 20,
  parameter SH = 11
)
(
  input  wire                    clk,
  input  wire                    rst,
  input  wire                    en,
  input  wire signed [IW-1:0]    a0,
  input  wire signed [IW-1:0]    a1,
  input  wire signed [IW-1:0]    a2,
  input  wire signed [IW-1:0]    a3,
  input  wire signed [IW-1:0]    a4,
  input  wire signed [IW-1:0]    a5,
  input  wire signed [IW-1:0]    a6,
  input  wire signed [IW-1:0]    a7,
  output wire        [OW-1:0]    y0,
  output wire        [OW-1:0]    y1,
  output wire        [OW-1:0]    y2,
  output wire        [OW-1:0]    y3,
  output wire        [OW-1:0]    y4,
  output wire        [OW-1:0]    y5,
  output wire        [OW-1:0]    y6,
  output wire        [OW-1:0]    y7,
  output wire                    valid
);

// ---- CSD constant multipliers (operand already PW bits wide) ----
function signed [PW-1:0] m4017(input signed [PW-1:0] a);
  m4017 = ((a<<<12) - (a<<<6)) + (a - (a<<<4));
endfunction
function signed [PW-1:0] m3784(input signed [PW-1:0] a);
  m3784 = ((a<<<12) - (a<<<8)) + ((a<<<3) - (a<<<6));
endfunction
function signed [PW-1:0] m3406(input signed [PW-1:0] a);
  m3406 = (((a<<<12) - (a<<<10)) + ((a<<<8) + (a<<<6))) + ((a<<<4) - (a<<<1));
endfunction
function signed [PW-1:0] m2896(input signed [PW-1:0] a);
  m2896 = (((a<<<11) + (a<<<10)) + ((a<<<6) - (a<<<8))) + (a<<<4);
endfunction
function signed [PW-1:0] m2276(input signed [PW-1:0] a);
  m2276 = ((a<<<11) + (a<<<8)) + ((a<<<2) - (a<<<5));
endfunction
function signed [PW-1:0] m1567(input signed [PW-1:0] a);
  m1567 = ((a<<<11) - (a<<<9)) + ((a<<<5) - a);
endfunction
function signed [PW-1:0] m799(input signed [PW-1:0] a);
  m799 = ((a<<<10) - (a<<<8)) + ((a<<<5) - a);
endfunction
function signed [PW-1:0] m181(input signed [PW-1:0] a);
  m181 = ((a<<<7) + (a<<<6)) - ((a<<<3) + ((a<<<1) + a));
endfunction

wire signed [PW-1:0] x0 = a0;
wire signed [PW-1:0] x1 = a1;
wire signed [PW-1:0] x2 = a2;
wire signed [PW-1:0] x3 = a3;
wire signed [PW-1:0] x4 = a4;
wire signed [PW-1:0] x5 = a5;
wire signed [PW-1:0] x6 = a6;
wire signed [PW-1:0] x7 = a7;

// ---------------- stage Q : products ----------------------------
reg signed [PW-1:0] q [0:13];
always @(posedge clk) begin
    q[0]  <= m2896(x0);
    q[1]  <= m2896(x4);
    q[2]  <= m3784(x2);
    q[3]  <= m1567(x6);
    q[4]  <= m1567(x2);
    q[5]  <= m3784(x6);
    q[6]  <= m4017(x1);
    q[7]  <= m799(x7);
    q[8]  <= m799(x1);
    q[9]  <= m4017(x7);
    q[10] <= m2276(x5);
    q[11] <= m3406(x3);
    q[12] <= m3406(x5);
    q[13] <= m2276(x3);
end

// ---------------- stage S : s values ----------------------------
reg signed [PW-1:0] s [0:7];
always @(posedge clk) begin
    s[0] <= q[0]  + q[1];    // (c0+c4)*C4
    s[1] <= q[0]  - q[1];    // (c0-c4)*C4
    s[2] <= q[4]  - q[5];    // c2*C6 - c6*C2
    s[3] <= q[2]  + q[3];    // c2*C2 + c6*C6
    s[4] <= q[8]  - q[9];    // c1*C7 - c7*C1
    s[5] <= q[12] - q[13];   // c5*C3 - c3*C5
    s[6] <= q[10] + q[11];   // c5*C5 + c3*C3
    s[7] <= q[6]  + q[7];    // c1*C1 + c7*C7
end

// ---------------- stage U : pre-combine + u/v + t1/t2 -----------
wire signed [PW-1:0] a_t0 = s[0] + s[3];
wire signed [PW-1:0] a_t3 = s[0] - s[3];
wire signed [PW-1:0] a_t7 = s[6] + s[7];
wire signed [PW-1:0] a_t4 = s[4] + s[5];
wire signed [PW-1:0] a_uw = (s[7] + s[5]) - (s[6] + s[4]);
wire signed [PW-1:0] a_vw = (s[4] + s[7]) - (s[5] + s[6]);
wire signed [PW-1:0] a_t1 = s[1] + s[2];
wire signed [PW-1:0] a_t2 = s[1] - s[2];

reg signed [OW-1:0] p0r, p7r, p3r, p4r;
reg signed [PW-1:0] ur, vr, t1r, t2r;
always @(posedge clk) begin
    p0r <= (a_t0 + a_t7) >>> SH;
    p7r <= (a_t0 - a_t7) >>> SH;
    p3r <= (a_t3 + a_t4) >>> SH;
    p4r <= (a_t3 - a_t4) >>> SH;
    ur  <= a_uw;
    vr  <= a_vw;
    t1r <= a_t1;
    t2r <= a_t2;
end

// ---------------- stage V : multiply by 181 ---------------------
reg signed [PW-1:0] pur, pvr;
reg signed [OW-1:0] m0, m7, m3, m4;
reg signed [PW-1:0] m1, m2;
always @(posedge clk) begin
    pur <= m181(ur);
    pvr <= m181(vr);
    m0  <= p0r; m7 <= p7r; m3 <= p3r; m4 <= p4r;
    m1  <= t1r; m2 <= t2r;
end

// ---------------- stage W : scale + shift (combinational) -------
wire signed [PW-1:0] qa = (pur + (pur[PW-1] ? 255 : 0)) >>> 8;
wire signed [PW-1:0] qb = (pvr + (pvr[PW-1] ? 255 : 0)) >>> 8;

wire signed [PW-1:0] r1w = (m1 + qb) >>> SH;
wire signed [PW-1:0] r6w = (m1 - qb) >>> SH;
wire signed [PW-1:0] r2w = (m2 + qa) >>> SH;
wire signed [PW-1:0] r5w = (m2 - qa) >>> SH;

assign y0 = m0;
assign y7 = m7;
assign y3 = m3;
assign y4 = m4;
assign y1 = r1w[OW-1:0];
assign y2 = r2w[OW-1:0];
assign y5 = r5w[OW-1:0];
assign y6 = r6w[OW-1:0];

reg [3:0] vld;
always @(posedge clk) begin
    if (rst) vld <= 4'b0;
    else     vld <= {vld[2:0], en};
end
assign valid = vld[3];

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

//=================================================================
// X pass : input capture
//=================================================================
reg signed [15:0] ev0, ev1, ev2, ev3;   // c0, c2, c4, c6
reg signed [15:0] od0, od1, od2, od3;   // c1, c3, c5, c7
reg               x_go;

always @(posedge clk) begin
    if (inport_valid_i && (inport_idx_i == 3'd0)) begin
        ev0 <= inport_data0_i; ev1 <= inport_data1_i;
        ev2 <= inport_data2_i; ev3 <= inport_data3_i;
    end
    if (inport_valid_i && (inport_idx_i == 3'd1)) begin
        od0 <= inport_data0_i; od1 <= inport_data1_i;
        od2 <= inport_data2_i; od3 <= inport_data3_i;
    end
end

always @(posedge clk) begin
    if (rst || img_start_i) x_go <= 1'b0;
    else                    x_go <= inport_valid_i && (inport_idx_i == 3'd1);
end

wire [19:0] rx [0:7];
wire        x_valid;

idct1d_core #(.IW(16), .PW(32), .OW(20), .SH(11)) u_xpass
(
     .clk(clk), .rst(rst), .en(x_go)
    ,.a0(ev0), .a1(od0), .a2(ev1), .a3(od1)
    ,.a4(ev2), .a5(od2), .a6(ev3), .a7(od3)
    ,.y0(rx[0]), .y1(rx[1]), .y2(rx[2]), .y3(rx[3])
    ,.y4(rx[4]), .y5(rx[5]), .y6(rx[6]), .y7(rx[7])
    ,.valid(x_valid)
);

//=================================================================
// Corner turn : 2 banks x 8 columns x 8 entries x 20 bits
//=================================================================
reg [19:0] tr [0:127];

reg [2:0] wr_row;
reg       wr_blk;
reg [1:0] blk_ready;
reg       rd_busy;
reg [2:0] rd_col;
reg [2:0] rd_cnt;
reg       rd_blk;
reg       y_go;

wire wr_en    = x_valid;
wire rd_start = !rd_busy && blk_ready[rd_blk];
wire rd_shift = rd_start || rd_busy;

wire [19:0] tail_w [0:15];

genvar gc;
generate
for (gc = 0; gc < 16; gc = gc + 1) begin : g_col
    wire        bank  = (gc >= 8);
    wire        is_wr = wr_en && (wr_blk == bank);
    wire        is_rd = rd_shift && (rd_blk == bank) && (rd_col == (gc % 8));
    wire        sh    = is_wr || is_rd;
    wire [19:0] din   = is_wr ? rx[gc % 8] : 20'b0;
    always @(posedge clk) begin
        if (sh) begin
            tr[gc*8+7] <= tr[gc*8+6];
            tr[gc*8+6] <= tr[gc*8+5];
            tr[gc*8+5] <= tr[gc*8+4];
            tr[gc*8+4] <= tr[gc*8+3];
            tr[gc*8+3] <= tr[gc*8+2];
            tr[gc*8+2] <= tr[gc*8+1];
            tr[gc*8+1] <= tr[gc*8+0];
            tr[gc*8+0] <= din;
        end
    end
    assign tail_w[gc] = tr[gc*8+7];
end
endgenerate

wire [19:0] rd_data = tail_w[{rd_blk, rd_col}];

always @(posedge clk) begin
    if (rst || img_start_i) begin
        wr_row <= 3'd0;
        wr_blk <= 1'b0;
    end else if (wr_en) begin
        wr_row <= wr_row + 3'd1;
        if (wr_row == 3'd7) wr_blk <= ~wr_blk;
    end
end

always @(posedge clk) begin
    if (rst || img_start_i) begin
        blk_ready <= 2'b00;
        rd_busy   <= 1'b0;
        rd_col    <= 3'd0;
        rd_cnt    <= 3'd0;
        rd_blk    <= 1'b0;
        y_go      <= 1'b0;
    end else begin
        y_go <= 1'b0;

        if (wr_en && (wr_row == 3'd7))
            blk_ready[wr_blk] <= 1'b1;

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

//=================================================================
// Y pass
//=================================================================
reg [19:0] g [0:7];
always @(posedge clk) begin
    if (rd_shift) g[rd_cnt] <= rd_data;
end

wire [16:0] ry [0:7];
wire        y_valid;

idct1d_core #(.IW(20), .PW(32), .OW(17), .SH(15)) u_ypass
(
     .clk(clk), .rst(rst), .en(y_go)
    ,.a0(g[0]), .a1(g[1]), .a2(g[2]), .a3(g[3])
    ,.a4(g[4]), .a5(g[5]), .a6(g[6]), .a7(g[7])
    ,.y0(ry[0]), .y1(ry[1]), .y2(ry[2]), .y3(ry[3])
    ,.y4(ry[4]), .y5(ry[5]), .y6(ry[6]), .y7(ry[7])
    ,.valid(y_valid)
);

reg [16:0] res_y [0:7];
always @(posedge clk) begin
    if (y_valid) begin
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

//=================================================================
// Output streamer
//=================================================================
reg       y_act;
reg [2:0] y_idx;
reg [5:0] out_cnt;

always @(posedge clk) begin
    if (rst || img_start_i) begin
        y_act   <= 1'b0;
        y_idx   <= 3'd0;
        out_cnt <= 6'd0;
    end else begin
        if (y_valid) begin
            y_act <= 1'b1;
            y_idx <= 3'd0;
        end else if (y_act) begin
            if (y_idx == 3'd7) y_act <= 1'b0;
            y_idx <= y_idx + 3'd1;
        end
        if (y_act) out_cnt <= out_cnt + 6'd1;
    end
end

wire [16:0] out_sel = res_y[y_idx];

assign outport_valid_o = y_act;
assign outport_data_o  = {{15{out_sel[16]}}, out_sel};
assign outport_idx_o   = {out_cnt[2:0], out_cnt[5:3]};

endmodule
