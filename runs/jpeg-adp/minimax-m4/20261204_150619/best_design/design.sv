//-----------------------------------------------------------------
// jpeg_idct_2d — bit-exact, area/delay optimized re-implementation
//
//  row pass  : AAN-style 1-D IDCT, 5 shared 17x13 multipliers,
//              31-bit accumulator datapath (never wraps), out = v>>>11 (20b)
//  transpose : 2 buffers x 4 lanes x 16 words x 20 bit register files,
//              written 8 words/cycle (a full row) directly from the row
//              pass, read 4 lanes/cycle in transposed order
//  col pass  : same 1-D IDCT, 5 shared 21x13 multipliers, 32-bit wrap
//              datapath, out = v>>>15 (17b), 8-deep shift-register streamer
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

localparam signed [12:0] C1 = 13'sd4017;
localparam signed [12:0] C2 = 13'sd3784;
localparam signed [12:0] C3 = 13'sd3406;
localparam signed [12:0] C4 = 13'sd2896;
localparam signed [12:0] C5 = 13'sd2276;
localparam signed [12:0] C6 = 13'sd1567;
localparam signed [12:0] C7 = 13'sd799;

wire unused_ok = &{1'b0, img_end_i};

//====================================================================
// ROW PASS
//====================================================================
wire signed [16:0] xd0 = {inport_data0_i[15], inport_data0_i};
wire signed [16:0] xd1 = {inport_data1_i[15], inport_data1_i};
wire signed [16:0] xd2 = {inport_data2_i[15], inport_data2_i};
wire signed [16:0] xd3 = {inport_data3_i[15], inport_data3_i};

wire [2:0] xi = inport_idx_i;
wire x_sel = (xi==3'd1)||(xi==3'd3)||(xi==3'd4);

wire signed [16:0] xa0 = x_sel ? xd0 : xd1;
wire signed [12:0] xb0 = (xi==3'd0) ? C2 : (xi==3'd1) ? C1 : (xi==3'd5) ? C6 : C7;
wire signed [12:0] xb1 = (xi==3'd0) ? C6 : (xi==3'd1) ? C7 : (xi==3'd5) ? C2 : C1;
wire signed [12:0] xb2 = (xi==3'd1) ? C5 : C3;
wire signed [12:0] xb3 = (xi==3'd1) ? C3 : C5;

reg signed [16:0] xi0;
always @(posedge clk)
if (rst) xi0 <= 17'sd0;
else if (xi==3'd0) xi0 <= xd0 + xd2;
else if (xi==3'd2) xi0 <= xd0 - xd2;

reg signed [28:0] xp0, xp1, xp2, xp3, xp4;
always @(posedge clk) begin
    xp0 <= xa0 * xb0;
    xp1 <= xd3 * xb1;
    xp2 <= xd2 * xb2;
    xp3 <= xd1 * xb3;
    xp4 <= xi0 * C4;
end

reg [2:0] xj1;
reg       xv0;
reg [5:0] xcnt;
always @(posedge clk)
if (rst || img_start_i) begin
    xj1  <= 3'd0;
    xv0  <= 1'b0;
    xcnt <= 6'd0;
end else begin
    xj1  <= xi;
    xv0  <= inport_valid_i;
    if (inport_valid_i) xcnt <= xcnt + 6'd1;
end

reg signed [30:0] xaccA, xaccB, xaccC, xaccD, xaccF, xaccG, xaccT1, xaccT2;
reg signed [30:0] xt65, xt56;
reg signed [31:0] xm65, xm56;
reg signed [23:0] xs5, xs6;

always @(posedge clk) begin
    if (xj1==3'd0) xaccA <= xp0 + xp1;
    if (xj1==3'd1) begin
        xaccA <= xaccA + xp4;
        xaccD <= xp4 - xaccA;
        xaccB <= xp0 + xp1 + xp2 + xp3;
        xaccF <= (xp0 + xp1) - (xp2 + xp3);
    end
    if (xj1==3'd3) begin
        xaccC <= (xp0 - xp1) + (xp2 - xp3);
        xaccG <= (xp0 - xp1) - (xp2 - xp3);
    end
    if (xj1==3'd4) begin
        xt65 <= xaccF - xaccG;
        xt56 <= xaccF + xaccG;
    end
    if (xj1==3'd5) begin
        xaccT1 <= xp4 + (xp0 - xp1);
        xaccT2 <= xp4 - (xp0 - xp1);
        xm65 <= xt65 * 181;
        xm56 <= xt56 * 181;
    end
    if (xj1==3'd6) begin
        xs5 <= xm65[31:8] + (xm65[31] & (|xm65[7:0]));
        xs6 <= xm56[31:8] + (xm56[31] & (|xm56[7:0]));
    end
end

// row outputs (col 0..7) of the current row, all available at beat 7
wire signed [30:0] xo0s = xaccA + xaccB;
wire signed [30:0] xo1s = xaccT1 + xs6;
wire signed [30:0] xo2s = xaccT2 + xs5;
wire signed [30:0] xo3s = xaccD + xaccC;
wire signed [30:0] xo4s = xaccD - xaccC;
wire signed [30:0] xo5s = xaccT2 - xs5;
wire signed [30:0] xo6s = xaccT1 - xs6;
wire signed [30:0] xo7s = xaccA - xaccB;

wire [19:0] xo [0:7];
assign xo[0] = xo0s[30:11];
assign xo[1] = xo1s[30:11];
assign xo[2] = xo2s[30:11];
assign xo[3] = xo3s[30:11];
assign xo[4] = xo4s[30:11];
assign xo[5] = xo5s[30:11];
assign xo[6] = xo6s[30:11];
assign xo[7] = xo7s[30:11];

wire       xw_en = xv0 & (xj1==3'd7);

reg [2:0] xrow;
always @(posedge clk)
if (rst || img_start_i) xrow <= 3'd0;
else if (xw_en) xrow <= xrow + 3'd1;

wire [2:0] xr = xrow;

//====================================================================
// TRANSPOSE BUFFER
//====================================================================
reg        xwr, yrd;
reg [1:0]  xready;
reg [5:0]  yk;
reg        yactive;

wire y_odd = (yk[2:0]==3'd1)||(yk[2:0]==3'd3)||(yk[2:0]==3'd4)||(yk[2:0]==3'd6);
wire [3:0] yra = {y_odd, yk[5:3]};

reg [19:0] yrdat [0:3];

genvar gl, gc;
generate
for (gl=0; gl<4; gl=gl+1) begin : glane
    reg [19:0] m0 [0:15];
    reg [19:0] m1 [0:15];
    for (gc=0; gc<8; gc=gc+1) begin : gcol
        always @(posedge clk) begin
            if (xw_en && !xwr && (xr[2:1]==gl[1:0])) begin
                if (!xr[0]) m0[gc]   <= xo[gc];
                else        m0[gc+8] <= xo[gc];
            end
            if (xw_en && xwr && (xr[2:1]==gl[1:0])) begin
                if (!xr[0]) m1[gc]   <= xo[gc];
                else        m1[gc+8] <= xo[gc];
            end
        end
    end
    always @(posedge clk)
        yrdat[gl] <= yrd ? m1[yra] : m0[yra];
end
endgenerate

always @(posedge clk)
if (rst || img_start_i) begin
    xwr <= 1'b0; yrd <= 1'b0; xready <= 2'b00;
end else begin
    if (xw_en && xr==3'd7) begin
        xready[xwr] <= 1'b1;
        xwr <= ~xwr;
    end
    if (yactive && yk==6'd63) begin
        xready[yrd] <= 1'b0;
        yrd <= ~yrd;
    end
end

always @(posedge clk)
if (rst || img_start_i) begin
    yactive <= 1'b0; yk <= 6'd0;
end else if (!yactive) begin
    if (xready[yrd]) yactive <= 1'b1;
end else begin
    yk <= yk + 6'd1;
    if (yk==6'd63) yactive <= 1'b0;
end

//====================================================================
// COLUMN PASS
//====================================================================
reg [2:0] ybj;
always @(posedge clk)
if (rst) ybj <= 3'd0;
else ybj <= yk[2:0];

wire signed [20:0] yd0 = {yrdat[0][19], yrdat[0]};
wire signed [20:0] yd1 = {yrdat[1][19], yrdat[1]};
wire signed [20:0] yd2 = {yrdat[2][19], yrdat[2]};
wire signed [20:0] yd3 = {yrdat[3][19], yrdat[3]};

wire y_sel = (ybj==3'd1)||(ybj==3'd3)||(ybj==3'd4);
wire signed [20:0] ya0 = y_sel ? yd0 : yd1;
wire signed [12:0] yb0c = (ybj==3'd0) ? C2 : (ybj==3'd1) ? C1 : (ybj==3'd5) ? C6 : C7;
wire signed [12:0] yb1c = (ybj==3'd0) ? C6 : (ybj==3'd1) ? C7 : (ybj==3'd5) ? C2 : C1;
wire signed [12:0] yb2c = (ybj==3'd1) ? C5 : C3;
wire signed [12:0] yb3c = (ybj==3'd1) ? C3 : C5;

reg signed [20:0] yi0;
always @(posedge clk)
if (rst) yi0 <= 21'sd0;
else if (ybj==3'd0) yi0 <= yd0 + yd2;
else if (ybj==3'd2) yi0 <= yd0 - yd2;

reg signed [31:0] yp0, yp1, yp2, yp3, yp4;
always @(posedge clk) begin
    yp0 <= ya0 * yb0c;
    yp1 <= yd3 * yb1c;
    yp2 <= yd2 * yb2c;
    yp3 <= yd1 * yb3c;
    yp4 <= yi0 * C4;
end

reg [2:0] yj1;
always @(posedge clk)
if (rst) yj1 <= 3'd0;
else yj1 <= ybj;

reg signed [31:0] yaccA, yaccB, yaccC, yaccD, yaccF, yaccG, yaccT1, yaccT2;
reg signed [31:0] yt65, yt56;
reg signed [31:0] ym65, ym56;
reg signed [23:0] ys5, ys6;

always @(posedge clk) begin
    if (yj1==3'd0) yaccA <= yp0 + yp1;
    if (yj1==3'd1) begin
        yaccA <= yaccA + yp4;
        yaccD <= yp4 - yaccA;
        yaccB <= yp0 + yp1 + yp2 + yp3;
        yaccF <= (yp0 + yp1) - (yp2 + yp3);
    end
    if (yj1==3'd3) begin
        yaccC <= (yp0 - yp1) + (yp2 - yp3);
        yaccG <= (yp0 - yp1) - (yp2 - yp3);
    end
    if (yj1==3'd4) begin
        yt65 <= yaccF - yaccG;
        yt56 <= yaccF + yaccG;
    end
    if (yj1==3'd5) begin
        yaccT1 <= yp4 + (yp0 - yp1);
        yaccT2 <= yp4 - (yp0 - yp1);
        ym65 <= yt65 * 181;
        ym56 <= yt56 * 181;
    end
    if (yj1==3'd6) begin
        ys5 <= ym65[31:8] + (ym65[31] & (|ym65[7:0]));
        ys6 <= ym56[31:8] + (ym56[31] & (|ym56[7:0]));
    end
end

// output shift register: loaded at beat 7, shifted out over the next 8 beats
reg [16:0] ybo [0:7];
wire signed [31:0] yo0s = yaccA + yaccB;
wire signed [31:0] yo1s = yaccT1 + ys6;
wire signed [31:0] yo2s = yaccT2 + ys5;
wire signed [31:0] yo3s = yaccD + yaccC;
wire signed [31:0] yo4s = yaccD - yaccC;
wire signed [31:0] yo5s = yaccT2 - ys5;
wire signed [31:0] yo6s = yaccT1 - ys6;
wire signed [31:0] yo7s = yaccA - yaccB;

always @(posedge clk)
if (yj1==3'd7) begin
    ybo[0] <= yo0s[31:15];
    ybo[1] <= yo1s[31:15];
    ybo[2] <= yo2s[31:15];
    ybo[3] <= yo3s[31:15];
    ybo[4] <= yo4s[31:15];
    ybo[5] <= yo5s[31:15];
    ybo[6] <= yo6s[31:15];
    ybo[7] <= yo7s[31:15];
end

reg [9:0] yv;
always @(posedge clk)
if (rst || img_start_i) yv <= 10'b0;
else yv <= {yv[8:0], yactive};

reg [5:0] ok;
always @(posedge clk)
if (rst || img_start_i) ok <= 6'd0;
else if (yv[9]) ok <= ok + 6'd1;

assign outport_valid_o = yv[9];
assign outport_idx_o   = {ok[2:0], ok[5:3]};
assign outport_data_o  = {{15{ybo[ok[2:0]][16]}}, ybo[ok[2:0]]};

endmodule
