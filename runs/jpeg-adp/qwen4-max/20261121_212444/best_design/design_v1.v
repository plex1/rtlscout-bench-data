// jpeg_idct_2d - optimized 2-D IDCT, bit-exact with core_jpeg original.
// Row pass (OUT_SHIFT=11) -> double-buffered corner turn -> column pass
// (OUT_SHIFT=15). All arithmetic mod 2^32 signed; (x*181)/256 wraps at 32
// bits then divides truncating toward zero.
module jpeg_idct_2d
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [15:0]   inport_data0_i
    ,input  [15:0]   inport_data1_i
    ,input  [15:0]   inport_data2_i
    ,input  [15:0]   inport_data3_i
    ,input  [ 2:0]   inport_idx_i
    ,output          outport_valid_o
    ,output [31:0]   outport_data_o
    ,output [ 5:0]   outport_idx_o
);

/* verilator lint_off WIDTH */
/* verilator lint_off UNUSED */
localparam signed [12:0] C1 = 13'sd4017;
localparam signed [12:0] C2 = 13'sd3784;
localparam signed [12:0] C3 = 13'sd3406;
localparam signed [12:0] C4 = 13'sd2896;
localparam signed [12:0] C5 = 13'sd2276;
localparam signed [12:0] C6 = 13'sd1567;
localparam signed [12:0] C7 = 13'sd799;

integer i;

//=================================================================
// Row pass input capture: even set at idx0, odd set at idx1
//=================================================================
reg signed [15:0] xe0, xe2, xe4, xe6, xo1, xo3, xo5, xo7;
always @(posedge clk) begin
    if (inport_valid_i && inport_idx_i == 3'd0) begin
        xe0 <= inport_data0_i; xe2 <= inport_data1_i;
        xe4 <= inport_data2_i; xe6 <= inport_data3_i;
    end
    if (inport_valid_i && inport_idx_i == 3'd1) begin
        xo1 <= inport_data0_i; xo3 <= inport_data1_i;
        xo5 <= inport_data2_i; xo7 <= inport_data3_i;
    end
end

//=================================================================
// Row pass stage 1: constant products (no wrap possible here)
//=================================================================
wire signed [16:0] xu = xe0 + xe4;
wire signed [16:0] xv = xe0 - xe4;

wire signed [29:0] xp0w = xu * C4;
wire signed [29:0] xp1w = xv * C4;
wire signed [28:0] xp2w = xe2 * C2;
wire signed [28:0] xp3w = xe6 * C6;
wire signed [28:0] xp4w = xe2 * C6;
wire signed [28:0] xp5w = xe6 * C2;
wire signed [28:0] xp6w = xo1 * C1;
wire signed [28:0] xp7w = xo7 * C7;
wire signed [28:0] xp8w = xo5 * C5;
wire signed [28:0] xp9w = xo3 * C3;
wire signed [28:0] xp10w = xo1 * C7;
wire signed [28:0] xp11w = xo7 * C1;
wire signed [28:0] xp12w = xo5 * C3;
wire signed [28:0] xp13w = xo3 * C5;

reg signed [29:0] xp0, xp1;
reg signed [28:0] xp2, xp3, xp4, xp5, xp6, xp7, xp8, xp9, xp10, xp11, xp12, xp13;
always @(posedge clk) begin
    xp0 <= xp0w; xp1 <= xp1w;
    xp2 <= xp2w; xp3 <= xp3w; xp4 <= xp4w; xp5 <= xp5w;
    xp6 <= xp6w; xp7 <= xp7w; xp8 <= xp8w; xp9 <= xp9w;
    xp10 <= xp10w; xp11 <= xp11w; xp12 <= xp12w; xp13 <= xp13w;
end

//=================================================================
// Row pass stage 2: butterflies (values < 2^31, no wrap)
//=================================================================
wire signed [31:0] xs0 = xp0;
wire signed [31:0] xs1 = xp1;
wire signed [31:0] xs2 = xp4 - xp5;
wire signed [31:0] xs3 = xp2 + xp3;
wire signed [31:0] xs7 = xp6 + xp7;
wire signed [31:0] xs6 = xp8 + xp9;
wire signed [31:0] xs4 = xp10 - xp11;
wire signed [31:0] xs5 = xp12 - xp13;
wire signed [31:0] xa = xs7 - xs6;   // t6
wire signed [31:0] xb = xs4 - xs5;   // t5

wire signed [31:0] xt0w = xs0 + xs3;
wire signed [31:0] xt3w = xs0 - xs3;
wire signed [31:0] xt7w = xs7 + xs6;
wire signed [31:0] xt4w = xs4 + xs5;
wire signed [31:0] xt1w = xs1 + xs2;
wire signed [31:0] xt2w = xs1 - xs2;
wire signed [31:0] xu5w = xa - xb;
wire signed [31:0] xu6w = xb + xa;

reg signed [31:0] xt0, xt3, xt7, xt4, xt1, xt2, xu5, xu6;
always @(posedge clk) begin
    xt0 <= xt0w; xt3 <= xt3w; xt7 <= xt7w; xt4 <= xt4w;
    xt1 <= xt1w; xt2 <= xt2w; xu5 <= xu5w; xu6 <= xu6w;
end

//=================================================================
// Row pass stage 3: *181 (wraps mod 2^32), even outputs >>> 11
//=================================================================
wire signed [31:0] xw5w = xu5 * 32'sd181;
wire signed [31:0] xw6w = xu6 * 32'sd181;
reg signed [31:0] xw5, xw6;
reg signed [20:0] xr [0:7];
always @(posedge clk) begin
    xw5 <= xw5w; xw6 <= xw6w;
    xr[0] <= (xt0 + xt7) >>> 11;
    xr[7] <= (xt0 - xt7) >>> 11;
    xr[3] <= (xt3 + xt4) >>> 11;
    xr[4] <= (xt3 - xt4) >>> 11;
end

//=================================================================
// Row pass stage 4: /256 trunc-toward-zero, odd outputs >>> 11
//=================================================================
wire signed [31:0] xq5 = (xw5 + (xw5[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] xq6 = (xw6 + (xw6[31] ? 32'sd255 : 32'sd0)) >>> 8;
always @(posedge clk) begin
    xr[2] <= (xt2 + xq5) >>> 11;
    xr[5] <= (xt2 - xq5) >>> 11;
    xr[1] <= (xt1 + xq6) >>> 11;
    xr[6] <= (xt1 - xq6) >>> 11;
end

//=================================================================
// Row pass control: beat counter + pipeline valid/beat delay
//=================================================================
reg [5:0] beat;
reg v1, v2, v3, v4, v5;
reg [5:0] b1, b2, b3, b4, b5;
always @(posedge clk) begin
    if (rst || img_start_i) begin
        beat <= 6'd0;
        v1 <= 1'b0; v2 <= 1'b0; v3 <= 1'b0; v4 <= 1'b0; v5 <= 1'b0;
        b1 <= 6'd0; b2 <= 6'd0; b3 <= 6'd0; b4 <= 6'd0; b5 <= 6'd0;
    end else begin
        if (inport_valid_i) beat <= beat + 6'd1;
        v1 <= inport_valid_i && (inport_idx_i == 3'd1);
        b1 <= beat;
        v2 <= v1; b2 <= b1;
        v3 <= v2; b3 <= b2;
        v4 <= v3; b4 <= b3;
        v5 <= v4; b5 <= b4;
    end
end

wire       xwr  = v5 && (b5[2:0] == 3'd1);
wire [2:0] xrow = b5[5:3];

//=================================================================
// Corner-turn double buffer: parallel row load, column read
//=================================================================
reg wr_buf, rd_buf;
reg [1:0] ready;
reg run;
reg [5:0] cnt;

reg signed [20:0] buf0 [0:63];
reg signed [20:0] buf1 [0:63];

always @(posedge clk) begin
    if (xwr) begin
        for (i = 0; i < 8; i = i + 1) begin
            if (wr_buf == 1'b0) buf0[{xrow, i[2:0]}] <= xr[i];
            else                buf1[{xrow, i[2:0]}] <= xr[i];
        end
    end
end

wire       ycap = (!run && ready[rd_buf]) ||
                  (run && (cnt[2:0] == 3'd7) && (cnt != 6'd63));
wire [2:0] rcol = (!run) ? 3'd0 : (cnt[5:3] + 3'd1);

//=================================================================
// Column pass capture (sign-extend 21-bit stored values)
//=================================================================
reg signed [20:0] yd [0:7];
always @(posedge clk) begin
    if (ycap) begin
        for (i = 0; i < 8; i = i + 1)
            yd[i] <= rd_buf ? buf1[{i[2:0], rcol}] : buf0[{i[2:0], rcol}];
    end
end

//=================================================================
// Column pass stage 1: constant products, low 32 bits (wrap-exact)
//=================================================================
wire signed [21:0] yu = yd[0] + yd[4];
wire signed [21:0] yv = yd[0] - yd[4];

wire signed [34:0] yp0w = yu * C4;
wire signed [34:0] yp1w = yv * C4;
wire signed [33:0] yp2w = yd[2] * C2;
wire signed [33:0] yp3w = yd[6] * C6;
wire signed [33:0] yp4w = yd[2] * C6;
wire signed [33:0] yp5w = yd[6] * C2;
wire signed [33:0] yp6w = yd[1] * C1;
wire signed [33:0] yp7w = yd[7] * C7;
wire signed [33:0] yp8w = yd[5] * C5;
wire signed [33:0] yp9w = yd[3] * C3;
wire signed [33:0] yp10w = yd[1] * C7;
wire signed [33:0] yp11w = yd[7] * C1;
wire signed [33:0] yp12w = yd[5] * C3;
wire signed [33:0] yp13w = yd[3] * C5;

reg signed [31:0] yp0, yp1, yp2, yp3, yp4, yp5, yp6, yp7;
reg signed [31:0] yp8, yp9, yp10, yp11, yp12, yp13;
always @(posedge clk) begin
    yp0 <= yp0w[31:0]; yp1 <= yp1w[31:0];
    yp2 <= yp2w[31:0]; yp3 <= yp3w[31:0];
    yp4 <= yp4w[31:0]; yp5 <= yp5w[31:0];
    yp6 <= yp6w[31:0]; yp7 <= yp7w[31:0];
    yp8 <= yp8w[31:0]; yp9 <= yp9w[31:0];
    yp10 <= yp10w[31:0]; yp11 <= yp11w[31:0];
    yp12 <= yp12w[31:0]; yp13 <= yp13w[31:0];
end

//=================================================================
// Column pass stage 2: butterflies mod 2^32
//=================================================================
wire signed [31:0] ys0 = yp0;
wire signed [31:0] ys1 = yp1;
wire signed [31:0] ys2 = yp4 - yp5;
wire signed [31:0] ys3 = yp2 + yp3;
wire signed [31:0] ys7 = yp6 + yp7;
wire signed [31:0] ys6 = yp8 + yp9;
wire signed [31:0] ys4 = yp10 - yp11;
wire signed [31:0] ys5 = yp12 - yp13;
wire signed [31:0] ya = ys7 - ys6;
wire signed [31:0] yb = ys4 - ys5;

wire signed [31:0] yt0w = ys0 + ys3;
wire signed [31:0] yt3w = ys0 - ys3;
wire signed [31:0] yt7w = ys7 + ys6;
wire signed [31:0] yt4w = ys4 + ys5;
wire signed [31:0] yt1w = ys1 + ys2;
wire signed [31:0] yt2w = ys1 - ys2;
wire signed [31:0] yu5w = ya - yb;
wire signed [31:0] yu6w = yb + ya;

reg signed [31:0] yt0, yt3, yt7, yt4, yt1, yt2, yu5, yu6;
always @(posedge clk) begin
    yt0 <= yt0w; yt3 <= yt3w; yt7 <= yt7w; yt4 <= yt4w;
    yt1 <= yt1w; yt2 <= yt2w; yu5 <= yu5w; yu6 <= yu6w;
end

//=================================================================
// Column pass stage 3: *181 wrap, even outputs >>> 15
//=================================================================
wire signed [31:0] yw5w = yu5 * 32'sd181;
wire signed [31:0] yw6w = yu6 * 32'sd181;
reg signed [31:0] yw5, yw6;
reg signed [16:0] yr [0:7];
always @(posedge clk) begin
    yw5 <= yw5w; yw6 <= yw6w;
    yr[0] <= (yt0 + yt7) >>> 15;
    yr[7] <= (yt0 - yt7) >>> 15;
    yr[3] <= (yt3 + yt4) >>> 15;
    yr[4] <= (yt3 - yt4) >>> 15;
end

//=================================================================
// Column pass stage 4: /256 trunc-toward-zero, odd outputs >>> 15
//=================================================================
wire signed [31:0] yq5 = (yw5 + (yw5[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] yq6 = (yw6 + (yw6[31] ? 32'sd255 : 32'sd0)) >>> 8;
always @(posedge clk) begin
    yr[2] <= (yt2 + yq5) >>> 15;
    yr[5] <= (yt2 - yq5) >>> 15;
    yr[1] <= (yt1 + yq6) >>> 15;
    yr[6] <= (yt1 - yq6) >>> 15;
end

//=================================================================
// Column pass control + output holding / streaming
//=================================================================
reg yv1, yv2, yv3, yv4, yv5;
reg signed [16:0] hold [0:7];
reg od1, od2, od3, od4, od5;
reg [5:0] oc1, oc2, oc3, oc4, oc5;

always @(posedge clk) begin
    if (rst || img_start_i) begin
        wr_buf <= 1'b0; rd_buf <= 1'b0; ready <= 2'b0;
        run <= 1'b0; cnt <= 6'd0;
        yv1 <= 1'b0; yv2 <= 1'b0; yv3 <= 1'b0; yv4 <= 1'b0; yv5 <= 1'b0;
        od1 <= 1'b0; od2 <= 1'b0; od3 <= 1'b0; od4 <= 1'b0; od5 <= 1'b0;
        oc1 <= 6'd0; oc2 <= 6'd0; oc3 <= 6'd0; oc4 <= 6'd0; oc5 <= 6'd0;
    end else begin
        // write side block completion
        if (xwr && (b5 == 6'd57)) begin
            ready[wr_buf] <= 1'b1;
            wr_buf <= ~wr_buf;
        end
        // read side FSM
        if (!run) begin
            if (ready[rd_buf]) begin
                run <= 1'b1;
                cnt <= 6'd0;
            end
        end else begin
            cnt <= cnt + 6'd1;
            if (cnt == 6'd63) begin
                run <= 1'b0;
                rd_buf <= ~rd_buf;
                ready[rd_buf] <= 1'b0;
            end
        end
        yv1 <= ycap; yv2 <= yv1; yv3 <= yv2; yv4 <= yv3; yv5 <= yv4;
        od1 <= run; oc1 <= cnt;
        od2 <= od1; oc2 <= oc1;
        od3 <= od2; oc3 <= oc2;
        od4 <= od3; oc4 <= oc3;
        od5 <= od4; oc5 <= oc4;
    end
end

always @(posedge clk) begin
    if (yv5)
        for (i = 0; i < 8; i = i + 1) hold[i] <= yr[i];
end

assign outport_valid_o = od5;
assign outport_idx_o   = {oc5[2:0], oc5[5:3]};
wire signed [16:0] od = hold[oc5[2:0]];
assign outport_data_o  = {{15{od[16]}}, od};

endmodule
