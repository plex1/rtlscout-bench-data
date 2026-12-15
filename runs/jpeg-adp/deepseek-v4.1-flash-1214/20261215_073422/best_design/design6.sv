//-----------------------------------------------------------------
// jpeg_idct_2d — full 8x8 2-D IDCT, bit-exact with core_jpeg
//
//  * 1-D pass: fully parallel constant-coefficient multipliers,
//    5 pipeline stages:
//      Q : partial products a*K_lo, a*K_hi   (K = K_hi*64 + K_lo)
//      S : s values (combine + butterfly sum)
//      T : t values
//      U : pre-combine + 1/sqrt2 pre-adds + shift
//      V : *181
//      W : scale / shift (combinational into output)
//  * Corner turn: 2 banks x 8 columns x 8 entries x 20b, each column
//    an 8-deep shift register.
//-----------------------------------------------------------------

module idct1d_pipe
#(
  parameter IW = 16,
  parameter QW = 23,
  parameter SW = 29,
  parameter TW = 30,
  parameter UW = 31,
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

// K = K_hi*64 + K_lo
localparam signed [7:0] K1L = 8'sd49,  K1H = 8'sd62;  // 4017
localparam signed [7:0] K2L = 8'sd8,   K2H = 8'sd59;  // 3784
localparam signed [7:0] K3L = 8'sd14,  K3H = 8'sd53;  // 3406
localparam signed [7:0] K4L = 8'sd16,  K4H = 8'sd45;  // 2896
localparam signed [7:0] K5L = 8'sd36,  K5H = 8'sd35;  // 2276
localparam signed [7:0] K6L = 8'sd31,  K6H = 8'sd24;  // 1567
localparam signed [7:0] K7L = 8'sd31,  K7H = 8'sd12;  // 799

// ---------------- stage Q : partial products --------------------
reg signed [QW-1:0] qlo [0:13];
reg signed [QW-1:0] qhi [0:13];
always @(posedge clk) begin
    qlo[0]  <= a0*K4L;  qhi[0]  <= a0*K4H;
    qlo[1]  <= a4*K4L;  qhi[1]  <= a4*K4H;
    qlo[2]  <= a2*K2L;  qhi[2]  <= a2*K2H;
    qlo[3]  <= a6*K6L;  qhi[3]  <= a6*K6H;
    qlo[4]  <= a2*K6L;  qhi[4]  <= a2*K6H;
    qlo[5]  <= a6*K2L;  qhi[5]  <= a6*K2H;
    qlo[6]  <= a1*K1L;  qhi[6]  <= a1*K1H;
    qlo[7]  <= a7*K7L;  qhi[7]  <= a7*K7H;
    qlo[8]  <= a1*K7L;  qhi[8]  <= a1*K7H;
    qlo[9]  <= a7*K1L;  qhi[9]  <= a7*K1H;
    qlo[10] <= a5*K5L;  qhi[10] <= a5*K5H;
    qlo[11] <= a3*K3L;  qhi[11] <= a3*K3H;
    qlo[12] <= a5*K3L;  qhi[12] <= a5*K3H;
    qlo[13] <= a3*K5L;  qhi[13] <= a3*K5H;
end

// combine partial products into 32-bit products
wire signed [31:0] q [0:13];
genvar gq;
generate
for (gq = 0; gq < 14; gq = gq + 1) begin : g_qcomb
    wire signed [31:0] lo32 = {{(32-QW){qlo[gq][QW-1]}}, qlo[gq]};
    wire signed [31:0] hi32 = {{(32-QW){qhi[gq][QW-1]}}, qhi[gq]};
    assign q[gq] = lo32 + (hi32 <<< 6);
end
endgenerate

// ---------------- stage S : s values ----------------------------
reg signed [SW-1:0] s [0:7];
always @(posedge clk) begin
    s[0] <= q[0]  + q[1];    // (c0+c4)*K4
    s[1] <= q[0]  - q[1];    // (c0-c4)*K4
    s[2] <= q[4]  - q[5];    // c2*K6 - c6*K2
    s[3] <= q[2]  + q[3];    // c2*K2 + c6*K6
    s[4] <= q[8]  - q[9];    // c1*K7 - c7*K1
    s[5] <= q[12] - q[13];   // c5*K3 - c3*K5
    s[6] <= q[10] + q[11];   // c5*K5 + c3*K3
    s[7] <= q[6]  + q[7];    // c1*K1 + c7*K7
end

// ---------------- stage T : t values ----------------------------
reg signed [TW-1:0] t [0:7];
always @(posedge clk) begin
    t[0] <= s[0] + s[3];
    t[3] <= s[0] - s[3];
    t[1] <= s[1] + s[2];
    t[2] <= s[1] - s[2];
    t[4] <= s[4] + s[5];
    t[5] <= s[4] - s[5];
    t[6] <= s[7] - s[6];
    t[7] <= s[6] + s[7];
end

// ---------------- stage U : pre-combine + u/v -------------------
wire signed [31:0] t0w = {{(32-TW){t[0][TW-1]}}, t[0]};
wire signed [31:0] t1w = {{(32-TW){t[1][TW-1]}}, t[1]};
wire signed [31:0] t2w = {{(32-TW){t[2][TW-1]}}, t[2]};
wire signed [31:0] t3w = {{(32-TW){t[3][TW-1]}}, t[3]};
wire signed [31:0] t4w = {{(32-TW){t[4][TW-1]}}, t[4]};
wire signed [31:0] t5w = {{(32-TW){t[5][TW-1]}}, t[5]};
wire signed [31:0] t6w = {{(32-TW){t[6][TW-1]}}, t[6]};
wire signed [31:0] t7w = {{(32-TW){t[7][TW-1]}}, t[7]};

reg signed [OW-1:0] p0r, p7r, p3r, p4r;
reg signed [UW-1:0] ur, vr;
reg signed [TW-1:0] t1r, t2r;
always @(posedge clk) begin
    p0r <= (t0w + t7w) >>> SH;
    p7r <= (t0w - t7w) >>> SH;
    p3r <= (t3w + t4w) >>> SH;
    p4r <= (t3w - t4w) >>> SH;
    ur  <= t6w - t5w;
    vr  <= t5w + t6w;
    t1r <= t1w[TW-1:0];
    t2r <= t2w[TW-1:0];
end

// ---------------- stage V : multiply by 181 ---------------------
reg signed [31:0]   pur, pvr;
reg signed [OW-1:0] m0, m7, m3, m4;
reg signed [TW-1:0] m1, m2;
wire signed [31:0] u32 = {{(32-UW){ur[UW-1]}}, ur};
wire signed [31:0] v32 = {{(32-UW){vr[UW-1]}}, vr};
always @(posedge clk) begin
    pur <= u32 * 32'sd181;
    pvr <= v32 * 32'sd181;
    m0  <= p0r; m7 <= p7r; m3 <= p3r; m4 <= p4r;
    m1  <= t1r; m2 <= t2r;
end

// ---------------- stage W : scale + shift (combinational) -------
wire signed [31:0] qa = (pur + (pur[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] qb = (pvr + (pvr[31] ? 32'sd255 : 32'sd0)) >>> 8;

wire signed [31:0] m1w = {{(32-TW){m1[TW-1]}}, m1};
wire signed [31:0] m2w = {{(32-TW){m2[TW-1]}}, m2};

wire signed [31:0] r1w = (m1w + qb) >>> SH;
wire signed [31:0] r6w = (m1w - qb) >>> SH;
wire signed [31:0] r2w = (m2w + qa) >>> SH;
wire signed [31:0] r5w = (m2w - qa) >>> SH;

assign y0 = m0;
assign y7 = m7;
assign y3 = m3;
assign y4 = m4;
assign y1 = r1w[OW-1:0];
assign y2 = r2w[OW-1:0];
assign y5 = r5w[OW-1:0];
assign y6 = r6w[OW-1:0];

reg [4:0] vld;
always @(posedge clk) begin
    if (rst) vld <= 5'b0;
    else     vld <= {vld[3:0], en};
end
assign valid = vld[4];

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

idct1d_pipe #(.IW(16), .QW(23), .SW(29), .TW(30), .UW(31), .OW(20), .SH(11)) u_xpass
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

idct1d_pipe #(.IW(20), .QW(27), .SW(32), .TW(32), .UW(32), .OW(17), .SH(15)) u_ypass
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
