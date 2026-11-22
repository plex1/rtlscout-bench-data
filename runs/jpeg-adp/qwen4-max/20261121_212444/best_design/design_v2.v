// jpeg_idct_2d - optimized 2-D IDCT, bit-exact with core_jpeg original.
// v2: column-pass constant products precomputed at buffer-write time.
/* verilator lint_off WIDTH */
/* verilator lint_off UNUSED */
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
reg signed [20:0] xr1, xr2, xr5, xr6;
always @(posedge clk) begin
    xr1 <= (xt1 + xq6) >>> 11;
    xr6 <= (xt1 - xq6) >>> 11;
    xr2 <= (xt2 + xq5) >>> 11;
    xr5 <= (xt2 - xq5) >>> 11;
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
// Column products precomputed on row results (exact widths:
// 21-bit value * 13-bit const < 2^34; u,v sums < 2^23)
//=================================================================
wire signed [22:0] yu = xr[0] + xr[4];
wire signed [22:0] yv = xr[0] - xr[4];

wire signed [34:0] pp4a = yu * C4;
wire signed [34:0] pp4b = yv * C4;
wire signed [33:0] pp2a = xr[2] * C2;
wire signed [33:0] pp6a = xr[6] * C6;
wire signed [33:0] pp2b = xr[2] * C6;
wire signed [33:0] pp6b = xr[6] * C2;
wire signed [33:0] pp1a = xr1 * C1;
wire signed [33:0] pp7a = xr[7] * C7;
wire signed [33:0] pp5a = xr5 * C5;
wire signed [33:0] pp3a = xr[3] * C3;
wire signed [33:0] pp1b = xr1 * C7;
wire signed [33:0] pp7b = xr[7] * C1;
wire signed [33:0] pp5b = xr5 * C3;
wire signed [33:0] pp3b = xr[3] * C5;

//=================================================================
// Corner-turn double buffer: values + precomputed products.
// Address = {row, col}; row r written with its own products;
// column read gathers one product per row.
//=================================================================
reg wr_buf, rd_buf;
reg [1:0] ready;
reg run;
reg [5:0] cnt;

reg signed [20:0] b0v [0:63];
reg signed [20:0] b1v [0:63];
reg signed [34:0] b0p4a [0:63]; reg signed [34:0] b1p4a [0:63];
reg signed [34:0] b0p4b [0:63]; reg signed [34:0] b1p4b [0:63];
reg signed [33:0] b0p2a [0:63]; reg signed [33:0] b1p2a [0:63];
reg signed [33:0] b0p6a [0:63]; reg signed [33:0] b1p6a [0:63];
reg signed [33:0] b0p2b [0:63]; reg signed [33:0] b1p2b [0:63];
reg signed [33:0] b0p6b [0:63]; reg signed [33:0] b1p6b [0:63];
reg signed [33:0] b0p1a [0:63]; reg signed [33:0] b1p1a [0:63];
reg signed [33:0] b0p7a [0:63]; reg signed [33:0] b1p7a [0:63];
reg signed [33:0] b0p5a [0:63]; reg signed [33:0] b1p5a [0:63];
reg signed [33:0] b0p3a [0:63]; reg signed [33:0] b1p3a [0:63];
reg signed [33:0] b0p1b [0:63]; reg signed [33:0] b1p1b [0:63];
reg signed [33:0] b0p7b [0:63]; reg signed [33:0] b1p7b [0:63];
reg signed [33:0] b0p5b [0:63]; reg signed [33:0] b1p5b [0:63];
reg signed [33:0] b0p3b [0:63]; reg signed [33:0] b1p3b [0:63];

`define WRROW(NAME, DATA) \
    if (wr_buf == 1'b0) b0``NAME[{xrow, i[2:0]}] <= DATA; \
    else                b1``NAME[{xrow, i[2:0]}] <= DATA;

always @(posedge clk) begin
    if (xwr) begin
        for (i = 0; i < 8; i = i + 1) begin
            case (i)
            0: begin `WRROW(v, xr[0])  `WRROW(p4a, pp4a) `WRROW(p4b, pp4b) end
            1: begin `WRROW(v, xr1)    `WRROW(p1a, pp1a) `WRROW(p1b, pp1b) end
            2: begin `WRROW(v, xr2)    `WRROW(p2a, pp2a) `WRROW(p2b, pp2b) end
            3: begin `WRROW(v, xr[3])  `WRROW(p3a, pp3a) `WRROW(p3b, pp3b) end
            4: begin `WRROW(v, xr[4])  `WRROW(p4a, pp4a) `WRROW(p4b, pp4b) end
            5: begin `WRROW(v, xr5)    `WRROW(p5a, pp5a) `WRROW(p5b, pp5b) end
            6: begin `WRROW(v, xr6)    `WRROW(p6a, pp6a) `WRROW(p6b, pp6b) end
            default: begin `WRROW(v, xr[7]) `WRROW(p7a, pp7a) `WRROW(p7b, pp7b) end
            endcase
        end
    end
end

wire       ycap = (!run && ready[rd_buf]) ||
                  (run && (cnt[2:0] == 3'd7) && (cnt != 6'd63));
wire [2:0] rcol = (!run) ? 3'd0 : (cnt[5:3] + 3'd1);

//=================================================================
// Column pass stage 1: select precomputed products per column
//=================================================================
reg signed [34:0] yp0, yp1;
reg signed [33:0] yp2, yp3, yp4, yp5, yp6, yp7;
reg signed [33:0] yp8, yp9, yp10, yp11, yp12, yp13;

`define RDCOL(NAME, R) \
    yp``NAME <= rd_buf ? b1p``NAME[{3'd``R, rcol}] : b0p``NAME[{3'd``R, rcol}];

always @(posedge clk) begin
    if (ycap) begin
        // row 0 -> s0 (p4a); row 4 -> s1 (p4b)
        yp0 <= rd_buf ? b1p4a[{3'd0, rcol}] : b0p4a[{3'd0, rcol}];
        yp1 <= rd_buf ? b1p4b[{3'd4, rcol}] : b0p4b[{3'd4, rcol}];
        // row 2 -> s3 (p2a), s2 (p2b)
        `RDCOL(2a, 2) `RDCOL(2b, 2)
        // row 6 -> s3 (p6a), s2 (p6b)
        `RDCOL(6a, 6) `RDCOL(6b, 6)
        // row 1 -> s7 (p1a), s4 (p1b)
        `RDCOL(1a, 1) `RDCOL(1b, 1)
        // row 7 -> s7 (p7a), s4 (p7b)
        `RDCOL(7a, 7) `RDCOL(7b, 7)
        // row 5 -> s6 (p5a), s5 (p5b)
        `RDCOL(5a, 5) `RDCOL(5b, 5)
        // row 3 -> s6 (p3a), s5 (p3b)
        `RDCOL(3a, 3) `RDCOL(3b, 3)
    end
end

//=================================================================
// Column pass stage 2: butterflies mod 2^32 (true bounds < 2^35)
//=================================================================
wire signed [34:0] ys2 = yp2b - yp6b;
wire signed [34:0] ys3 = yp2a + yp6a;
wire signed [34:0] ys7 = yp1a + yp7a;
wire signed [34:0] ys6 = yp5a + yp3a;
wire signed [34:0] ys4 = yp1b - yp7b;
wire signed [34:0] ys5 = yp5b - yp3b;

wire signed [35:0] yt0w = yp0 + ys3;
wire signed [35:0] yt3w = yp0 - ys3;
wire signed [35:0] yt7w = ys7 + ys6;
wire signed [35:0] yt4w = ys4 + ys5;
wire signed [35:0] yt1w = yp1 + ys2;
wire signed [35:0] yt2w = yp1 - ys2;
wire signed [35:0] yu5w = (ys7 - ys6) - (ys4 - ys5);
wire signed [35:0] yu6w = (ys4 - ys5) + (ys7 - ys6);

reg signed [35:0] yt0, yt3, yt7, yt4, yt1, yt2;
reg signed [31:0] yu5, yu6;
always @(posedge clk) begin
    yt0 <= yt0w; yt3 <= yt3w; yt7 <= yt7w; yt4 <= yt4w;
    yt1 <= yt1w; yt2 <= yt2w;
    yu5 <= yu5w[31:0]; yu6 <= yu6w[31:0];
end

//=================================================================
// Column pass stage 3: *181 wrap, even outputs >>> 15
//=================================================================
wire signed [31:0] yw5w = yu5 * 32'sd181;
wire signed [31:0] yw6w = yu6 * 32'sd181;
reg signed [31:0] yw5, yw6;
reg signed [20:0] yr [0:7];
always @(posedge clk) begin
    yw5 <= yw5w; yw6 <= yw6w;
    yr[0] <= yt0 + yt7 >>> 15;
    yr[7] <= yt0 - yt7 >>> 15;
    yr[3] <= yt3 + yt4 >>> 15;
    yr[4] <= yt3 - yt4 >>> 15;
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
        if (xwr && (b5 == 6'd57)) begin
            ready[wr_buf] <= 1'b1;
            wr_buf <= ~wr_buf;
        end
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
