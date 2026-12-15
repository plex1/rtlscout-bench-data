//-----------------------------------------------------------------
// jpeg_idct_2d — full 8x8 2-D IDCT, bit-exact with core_jpeg
//
//   * 1-D pass: fully parallel constant-coefficient multipliers,
//     4 register stages (products / s-sums / pre-combine / 181-mul)
//   * Corner turn: 2 x (8 cols x 8 entries x 20b) shift registers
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

localparam signed [31:0] K1 = 32'sd4017;
localparam signed [31:0] K2 = 32'sd3784;
localparam signed [31:0] K3 = 32'sd3406;
localparam signed [31:0] K4 = 32'sd2896;
localparam signed [31:0] K5 = 32'sd2276;
localparam signed [31:0] K6 = 32'sd1567;
localparam signed [31:0] K7 = 32'sd799;

//=================================================================
// X pass : input capture
//=================================================================
reg signed [15:0] ev0, ev1, ev2, ev3;   // c0, c2, c4, c6
reg signed [15:0] od0, od1, od2, od3;   // c1, c3, c5, c7
reg signed [16:0] p04, m04;             // c0+c4, c0-c4
reg               x_go;

always @(posedge clk) begin
    if (inport_valid_i && (inport_idx_i == 3'd0)) begin
        ev0 <= inport_data0_i; ev1 <= inport_data1_i;
        ev2 <= inport_data2_i; ev3 <= inport_data3_i;
    end
    if (inport_valid_i && (inport_idx_i == 3'd1)) begin
        od0 <= inport_data0_i; od1 <= inport_data1_i;
        od2 <= inport_data2_i; od3 <= inport_data3_i;
        p04 <= ev0 + ev2;
        m04 <= ev0 - ev2;
    end
end

always @(posedge clk) begin
    if (rst || img_start_i) x_go <= 1'b0;
    else                    x_go <= inport_valid_i && (inport_idx_i == 3'd1);
end

wire signed [31:0] c2 = {{16{ev1[15]}}, ev1};
wire signed [31:0] c6 = {{16{ev3[15]}}, ev3};
wire signed [31:0] c1 = {{16{od0[15]}}, od0};
wire signed [31:0] c3 = {{16{od1[15]}}, od1};
wire signed [31:0] c5 = {{16{od2[15]}}, od2};
wire signed [31:0] c7 = {{16{od3[15]}}, od3};
wire signed [31:0] w04p = {{15{p04[16]}}, p04};
wire signed [31:0] w04m = {{15{m04[16]}}, m04};

reg [3:0] xv;
always @(posedge clk) begin
    if (rst || img_start_i) xv <= 4'b0;
    else                    xv <= {xv[2:0], x_go};
end

// ---- Stage Q : products -----------------------------------------
reg signed [27:0] xq0,xq1,xq2,xq3,xq4,xq5,xq6,xq7,xq8,xq9,xq10,xq11,xq12,xq13;
always @(posedge clk) begin
    xq0  <= w04p * K4;      // s0
    xq1  <= w04m * K4;      // s1
    xq2  <= c2 * K2;        // s3 part
    xq3  <= c6 * K6;
    xq4  <= c2 * K6;        // s2 part
    xq5  <= c6 * K2;
    xq6  <= c1 * K1;        // s7 part
    xq7  <= c7 * K7;
    xq8  <= c1 * K7;        // s4 part
    xq9  <= c7 * K1;
    xq10 <= c5 * K5;        // s6 part
    xq11 <= c3 * K3;
    xq12 <= c5 * K3;        // s5 part
    xq13 <= c3 * K5;
end

// ---- Stage S : s values -----------------------------------------
reg signed [31:0] xs0,xs1,xs2,xs3,xs4,xs5,xs6,xs7;
always @(posedge clk) begin
    xs0 <= {{4{xq0[27]}},  xq0};
    xs1 <= {{4{xq1[27]}},  xq1};
    xs2 <= {{4{xq4[27]}},  xq4} - {{4{xq5[27]}},  xq5};
    xs3 <= {{4{xq2[27]}},  xq2} + {{4{xq3[27]}},  xq3};
    xs4 <= {{4{xq8[27]}},  xq8} - {{4{xq9[27]}},  xq9};
    xs5 <= {{4{xq12[27]}}, xq12} - {{4{xq13[27]}}, xq13};
    xs6 <= {{4{xq10[27]}}, xq10} + {{4{xq11[27]}}, xq11};
    xs7 <= {{4{xq6[27]}},  xq6} + {{4{xq7[27]}},  xq7};
end

// ---- Stage P : pre-combined outputs + u/v + t1/t2 ----------------
wire signed [31:0] t0w = xs0 + xs3;
wire signed [31:0] t3w = xs0 - xs3;
wire signed [31:0] t4w = xs4 + xs5;
wire signed [31:0] t5w = xs4 - xs5;
wire signed [31:0] t6w = xs7 - xs6;
wire signed [31:0] t7w = xs6 + xs7;

wire signed [31:0] p0w = t0w + t7w;
wire signed [31:0] p7w = t0w - t7w;
wire signed [31:0] p3w = t3w + t4w;
wire signed [31:0] p4w = t3w - t4w;
wire signed [31:0] uw  = t6w - t5w;
wire signed [31:0] vw  = t5w + t6w;
wire signed [31:0] t1w = xs1 + xs2;
wire signed [31:0] t2w = xs1 - xs2;

reg signed [19:0] xp0, xp7, xp3, xp4;
reg signed [31:0] xpu0, xpv0, xt1, xt2;
always @(posedge clk) begin
    xp0  <= p0w >>> 11;
    xp7  <= p7w >>> 11;
    xp3  <= p3w >>> 11;
    xp4  <= p4w >>> 11;
    xpu0 <= uw;
    xpv0 <= vw;
    xt1  <= t1w;
    xt2  <= t2w;
end

// ---- Stage M : multiply by 181 ----------------------------------
reg signed [31:0] xpu, xpv;
reg signed [19:0] xm0, xm7, xm3, xm4;
reg signed [31:0] xm1, xm2;
always @(posedge clk) begin
    xpu <= xpu0 * 32'sd181;
    xpv <= xpv0 * 32'sd181;
    xm0 <= xp0; xm7 <= xp7; xm3 <= xp3; xm4 <= xp4;
    xm1 <= xt1; xm2 <= xt2;
end

wire signed [31:0] xqa = (xpu + (xpu[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] xqb = (xpv + (xpv[31] ? 32'sd255 : 32'sd0)) >>> 8;

wire signed [31:0] xr1 = (xm1 + xqb) >>> 11;
wire signed [31:0] xr6 = (xm1 - xqb) >>> 11;
wire signed [31:0] xr2 = (xm2 + xqa) >>> 11;
wire signed [31:0] xr5 = (xm2 - xqa) >>> 11;

wire [19:0] rx [0:7];
assign rx[0] = xm0;
assign rx[7] = xm7;
assign rx[3] = xm3;
assign rx[4] = xm4;
assign rx[1] = xr1[19:0];
assign rx[2] = xr2[19:0];
assign rx[5] = xr5[19:0];
assign rx[6] = xr6[19:0];

//=================================================================
// Corner turn : 2 sets x 8 cols x 8 entries of 20 bits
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

wire wr_en    = xv[3];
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
            if ((wr_en && (wr_blk == si[0])) ||
                (rd_shift && (rd_blk == si[0]) && (rd_col == ji[2:0]))) begin
                for (ki = 7; ki > 0; ki = ki - 1)
                    tr[si*64 + ji*8 + ki] <= tr[si*64 + ji*8 + ki - 1];
                tr[si*64 + ji*8] <= rx[ji];
            end
        end
    end
end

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

reg signed [16:0] yp04, ym04;
reg [4:0] yv;

always @(posedge clk) begin
    if (rst || img_start_i) yv <= 5'b0;
    else                    yv <= {yv[3:0], y_go};
end

wire signed [31:0] d0 = {{12{g[0][19]}}, g[0]};
wire signed [31:0] d1 = {{12{g[1][19]}}, g[1]};
wire signed [31:0] d2 = {{12{g[2][19]}}, g[2]};
wire signed [31:0] d3 = {{12{g[3][19]}}, g[3]};
wire signed [31:0] d4 = {{12{g[4][19]}}, g[4]};
wire signed [31:0] d5 = {{12{g[5][19]}}, g[5]};
wire signed [31:0] d6 = {{12{g[6][19]}}, g[6]};
wire signed [31:0] d7 = {{12{g[7][19]}}, g[7]};

always @(posedge clk) begin
    yp04 <= d0 + d4;
    ym04 <= d0 - d4;
end

wire signed [31:0] y04p = {{15{yp04[16]}}, yp04};
wire signed [31:0] y04m = {{15{ym04[16]}}, ym04};

reg signed [27:0] yq0,yq1,yq2,yq3,yq4,yq5,yq6,yq7,yq8,yq9,yq10,yq11,yq12,yq13;
always @(posedge clk) begin
    yq0  <= y04p * K4;
    yq1  <= y04m * K4;
    yq2  <= d2 * K2;
    yq3  <= d6 * K6;
    yq4  <= d2 * K6;
    yq5  <= d6 * K2;
    yq6  <= d1 * K1;
    yq7  <= d7 * K7;
    yq8  <= d1 * K7;
    yq9  <= d7 * K1;
    yq10 <= d5 * K5;
    yq11 <= d3 * K3;
    yq12 <= d5 * K3;
    yq13 <= d3 * K5;
end

reg signed [31:0] ys0,ys1,ys2,ys3,ys4,ys5,ys6,ys7;
always @(posedge clk) begin
    ys0 <= {{4{yq0[27]}},  yq0};
    ys1 <= {{4{yq1[27]}},  yq1};
    ys2 <= {{4{yq4[27]}},  yq4} - {{4{yq5[27]}},  yq5};
    ys3 <= {{4{yq2[27]}},  yq2} + {{4{yq3[27]}},  yq3};
    ys4 <= {{4{yq8[27]}},  yq8} - {{4{yq9[27]}},  yq9};
    ys5 <= {{4{yq12[27]}}, yq12} - {{4{yq13[27]}}, yq13};
    ys6 <= {{4{yq10[27]}}, yq10} + {{4{yq11[27]}}, yq11};
    ys7 <= {{4{yq6[27]}},  yq6} + {{4{yq7[27]}},  yq7};
end

wire signed [31:0] u_t0 = ys0 + ys3;
wire signed [31:0] u_t3 = ys0 - ys3;
wire signed [31:0] u_t4 = ys4 + ys5;
wire signed [31:0] u_t5 = ys4 - ys5;
wire signed [31:0] u_t6 = ys7 - ys6;
wire signed [31:0] u_t7 = ys6 + ys7;

reg signed [19:0] yp0, yp7, yp3, yp4;
reg signed [31:0] ypu0, ypv0, yt1, yt2;
always @(posedge clk) begin
    yp0  <= (u_t0 + u_t7) >>> 15;
    yp7  <= (u_t0 - u_t7) >>> 15;
    yp3  <= (u_t3 + u_t4) >>> 15;
    yp4  <= (u_t3 - u_t4) >>> 15;
    ypu0 <= u_t6 - u_t5;
    ypv0 <= u_t5 + u_t6;
    yt1  <= ys1 + ys2;
    yt2  <= ys1 - ys2;
end

reg signed [31:0] ypu, ypv;
reg signed [19:0] ym0, ym7, ym3, ym4;
reg signed [31:0] ym1, ym2;
always @(posedge clk) begin
    ypu <= ypu0 * 32'sd181;
    ypv <= ypv0 * 32'sd181;
    ym0 <= yp0; ym7 <= yp7; ym3 <= yp3; ym4 <= yp4;
    ym1 <= yt1; ym2 <= yt2;
end

wire signed [31:0] yqa = (ypu + (ypu[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] yqb = (ypv + (ypv[31] ? 32'sd255 : 32'sd0)) >>> 8;

wire signed [31:0] yr1 = (ym1 + yqb) >>> 15;
wire signed [31:0] yr6 = (ym1 - yqb) >>> 15;
wire signed [31:0] yr2 = (ym2 + yqa) >>> 15;
wire signed [31:0] yr5 = (ym2 - yqa) >>> 15;

reg signed [16:0] res_y [0:7];
always @(posedge clk) begin
    if (yv[4]) begin
        res_y[0] <= ym0[16:0];
        res_y[7] <= ym7[16:0];
        res_y[3] <= ym3[16:0];
        res_y[4] <= ym4[16:0];
        res_y[1] <= yr1[16:0];
        res_y[2] <= yr2[16:0];
        res_y[5] <= yr5[16:0];
        res_y[6] <= yr6[16:0];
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
        if (yv[4]) begin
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
