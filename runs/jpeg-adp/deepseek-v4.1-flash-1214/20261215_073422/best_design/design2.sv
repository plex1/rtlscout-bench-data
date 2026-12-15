//-----------------------------------------------------------------
// jpeg_idct_2d — full 8x8 2-D IDCT, bit-exact with core_jpeg
// Pipelined fully-parallel 1-D passes + shift-register corner turn.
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
// Input capture
//=================================================================
reg signed [15:0] ev0, ev1, ev2, ev3;   // c0, c2, c4, c6
reg signed [15:0] od0, od1, od2, od3;   // c1, c3, c5, c7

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

reg x_go;
always @(posedge clk) begin
    if (rst || img_start_i) x_go <= 1'b0;
    else                    x_go <= inport_valid_i && (inport_idx_i == 3'd1);
end

// sign-extended operands
wire signed [31:0] c0 = {{16{ev0[15]}}, ev0};
wire signed [31:0] c2 = {{16{ev1[15]}}, ev1};
wire signed [31:0] c4 = {{16{ev2[15]}}, ev2};
wire signed [31:0] c6 = {{16{ev3[15]}}, ev3};
wire signed [31:0] c1 = {{16{od0[15]}}, od0};
wire signed [31:0] c3 = {{16{od1[15]}}, od1};
wire signed [31:0] c5 = {{16{od2[15]}}, od2};
wire signed [31:0] c7 = {{16{od3[15]}}, od3};

//=================================================================
// X pass pipeline (5 stages)
//=================================================================
reg [4:0] xv;
always @(posedge clk) begin
    if (rst || img_start_i) xv <= 5'b0;
    else                    xv <= {xv[3:0], x_go};
end

// stage 1 : products
reg signed [31:0] q0,q1,q2,q3,q4,q5,q6,q7,q8,q9,q10,q11,q12,q13;
always @(posedge clk) begin
    q0  <= c0*K4;   q1  <= c4*K4;     // s0 = q0+q1, s1 = q0-q1
    q2  <= c2*K2;   q3  <= c6*K6;     // s3 = q2+q3
    q4  <= c2*K6;   q5  <= c6*K2;     // s2 = q4-q5
    q6  <= c1*K1;   q7  <= c7*K7;     // s7 = q6+q7
    q8  <= c1*K7;   q9  <= c7*K1;     // s4 = q8-q9
    q10 <= c5*K5;   q11 <= c3*K3;     // s6 = q10+q11
    q12 <= c5*K3;   q13 <= c3*K5;     // s5 = q12-q13
end

// stage 2 : s values
reg signed [31:0] xs0,xs1,xs2,xs3,xs4,xs5,xs6,xs7;
always @(posedge clk) begin
    xs0 <= q0 + q1;
    xs1 <= q0 - q1;
    xs2 <= q4 - q5;
    xs3 <= q2 + q3;
    xs4 <= q8 - q9;
    xs5 <= q12 - q13;
    xs6 <= q10 + q11;
    xs7 <= q6 + q7;
end

// stage 3 : t values
reg signed [31:0] xt0,xt1,xt2,xt3,xt4,xt5,xt6,xt7;
always @(posedge clk) begin
    xt0 <= xs0 + xs3;
    xt3 <= xs0 - xs3;
    xt1 <= xs1 + xs2;
    xt2 <= xs1 - xs2;
    xt4 <= xs4 + xs5;
    xt5 <= xs4 - xs5;
    xt6 <= xs7 - xs6;
    xt7 <= xs6 + xs7;
end

// stage 4 : 1/sqrt(2) pre-multiply + hold t
reg signed [31:0] xpu, xpv;
reg signed [31:0] xh0,xh1,xh2,xh3,xh4,xh5,xh6,xh7;
always @(posedge clk) begin
    xpu <= (xt6 - xt5) * 32'sd181;
    xpv <= (xt5 + xt6) * 32'sd181;
    xh0 <= xt0; xh1 <= xt1; xh2 <= xt2; xh3 <= xt3;
    xh4 <= xt4; xh5 <= xt5; xh6 <= xt6; xh7 <= xt7;
end

// stage 5 : scale + shift
wire signed [31:0] xqa = (xpu + (xpu[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] xqb = (xpv + (xpv[31] ? 32'sd255 : 32'sd0)) >>> 8;

wire signed [31:0] xr0 = (xh0 + xh7) >>> 11;
wire signed [31:0] xr1 = (xh1 + xqb) >>> 11;
wire signed [31:0] xr2 = (xh2 + xqa) >>> 11;
wire signed [31:0] xr3 = (xh3 + xh4) >>> 11;
wire signed [31:0] xr4 = (xh3 - xh4) >>> 11;
wire signed [31:0] xr5 = (xh2 - xqa) >>> 11;
wire signed [31:0] xr6 = (xh1 - xqb) >>> 11;
wire signed [31:0] xr7 = (xh0 - xh7) >>> 11;

wire [19:0] rx [0:7];
assign rx[0] = xr0[19:0];
assign rx[1] = xr1[19:0];
assign rx[2] = xr2[19:0];
assign rx[3] = xr3[19:0];
assign rx[4] = xr4[19:0];
assign rx[5] = xr5[19:0];
assign rx[6] = xr6[19:0];
assign rx[7] = xr7[19:0];

//=================================================================
// Corner turn : 2 sets x 8 cols x 8 entries of 20 bits
// index = set*64 + col*8 + entry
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
wire rd_last  = rd_busy && (rd_cnt == 3'd7) && (rd_col == 3'd7);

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
// Y pass pipeline (5 stages)
//=================================================================
reg [19:0] g [0:7];
always @(posedge clk) begin
    if (rd_shift) g[rd_cnt] <= rd_data;
end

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

reg signed [31:0] y0p,y1p,y2p,y3p,y4p,y5p,y6p,y7p,y8p,y9p,y10p,y11p,y12p,y13p;
always @(posedge clk) begin
    y0p  <= d0*K4;   y1p  <= d4*K4;
    y2p  <= d2*K2;   y3p  <= d6*K6;
    y4p  <= d2*K6;   y5p  <= d6*K2;
    y6p  <= d1*K1;   y7p  <= d7*K7;
    y8p  <= d1*K7;   y9p  <= d7*K1;
    y10p <= d5*K5;   y11p <= d3*K3;
    y12p <= d5*K3;   y13p <= d3*K5;
end

reg signed [31:0] ys0,ys1,ys2,ys3,ys4,ys5,ys6,ys7;
always @(posedge clk) begin
    ys0 <= y0p + y1p;
    ys1 <= y0p - y1p;
    ys2 <= y4p - y5p;
    ys3 <= y2p + y3p;
    ys4 <= y8p - y9p;
    ys5 <= y12p - y13p;
    ys6 <= y10p + y11p;
    ys7 <= y6p + y7p;
end

reg signed [31:0] yt0,yt1,yt2,yt3,yt4,yt5,yt6,yt7;
always @(posedge clk) begin
    yt0 <= ys0 + ys3;
    yt3 <= ys0 - ys3;
    yt1 <= ys1 + ys2;
    yt2 <= ys1 - ys2;
    yt4 <= ys4 + ys5;
    yt5 <= ys4 - ys5;
    yt6 <= ys7 - ys6;
    yt7 <= ys6 + ys7;
end

reg signed [31:0] ypu, ypv;
reg signed [31:0] yh0,yh1,yh2,yh3,yh4,yh5,yh6,yh7;
always @(posedge clk) begin
    ypu <= (yt6 - yt5) * 32'sd181;
    ypv <= (yt5 + yt6) * 32'sd181;
    yh0 <= yt0; yh1 <= yt1; yh2 <= yt2; yh3 <= yt3;
    yh4 <= yt4; yh5 <= yt5; yh6 <= yt6; yh7 <= yt7;
end

wire signed [31:0] yqa = (ypu + (ypu[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] yqb = (ypv + (ypv[31] ? 32'sd255 : 32'sd0)) >>> 8;

wire signed [31:0] yr0 = (yh0 + yh7) >>> 15;
wire signed [31:0] yr1 = (yh1 + yqb) >>> 15;
wire signed [31:0] yr2 = (yh2 + yqa) >>> 15;
wire signed [31:0] yr3 = (yh3 + yh4) >>> 15;
wire signed [31:0] yr4 = (yh3 - yh4) >>> 15;
wire signed [31:0] yr5 = (yh2 - yqa) >>> 15;
wire signed [31:0] yr6 = (yh1 - yqb) >>> 15;
wire signed [31:0] yr7 = (yh0 - yh7) >>> 15;

reg [16:0] res_y [0:7];
always @(posedge clk) begin
    if (yv[3]) begin
        res_y[0] <= yr0[16:0];
        res_y[1] <= yr1[16:0];
        res_y[2] <= yr2[16:0];
        res_y[3] <= yr3[16:0];
        res_y[4] <= yr4[16:0];
        res_y[5] <= yr5[16:0];
        res_y[6] <= yr6[16:0];
        res_y[7] <= yr7[16:0];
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
        if (yv[3]) begin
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
