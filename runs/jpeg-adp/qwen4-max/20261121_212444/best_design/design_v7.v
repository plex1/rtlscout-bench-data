// jpeg_idct_2d - optimized 2-D IDCT, bit-exact with core_jpeg original.
// v7: parallel x pass (balanced trees), unified corner-turn buffer,
// sequential y pass with 2 lanes of 4-constant folded multipliers.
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
// Row pass input capture
//=================================================================
wire signed [16:0] xu_w = $signed(inport_data0_i) + $signed(inport_data2_i);
wire signed [16:0] xv_w = $signed(inport_data0_i) - $signed(inport_data2_i);

reg signed [16:0] xu, xv;
reg signed [15:0] xe2, xe6, xo1, xo3, xo5, xo7;
always @(posedge clk) begin
    if (inport_valid_i && inport_idx_i == 3'd0) begin
        xu <= xu_w; xv <= xv_w;
        xe2 <= inport_data1_i; xe6 <= inport_data3_i;
    end
    if (inport_valid_i && inport_idx_i == 3'd1) begin
        xo1 <= inport_data0_i; xo3 <= inport_data1_i;
        xo5 <= inport_data2_i; xo7 <= inport_data3_i;
    end
end

//=================================================================
// Row pass stage 1: constant products
//=================================================================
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
// Row pass stage 2: butterflies, balanced trees (no wrap: < 2^31)
//=================================================================
wire signed [31:0] xpA = xp6  + xp7;   // s7
wire signed [31:0] xnA = xp8  + xp9;   // s6
wire signed [31:0] xpB = xp10 + xp13;  // c7*x1 + c5*x3
wire signed [31:0] xnB = xp11 + xp12;  // c1*x7 + c3*x5

wire signed [31:0] xsumP = xpA + xpB;
wire signed [31:0] xsumN = xnA + xnB;
wire signed [31:0] xdifP = xpA + xnB;
wire signed [31:0] xdifN = xnA + xpB;

wire signed [31:0] xu5w = xdifP - xdifN;  // t6 - t5
wire signed [31:0] xu6w = xsumP - xsumN;  // t5 + t6
wire signed [31:0] xt7w = xpA + xnA;      // s7 + s6

wire signed [31:0] xt0w = xp0 + (xp2 + xp3);
wire signed [31:0] xt3w = xp0 - (xp2 + xp3);
wire signed [31:0] xt4w = (xp10 + xp12) - (xp11 + xp13); // s4 + s5
wire signed [31:0] xt1w = xp1 + (xp4 - xp5);
wire signed [31:0] xt2w = xp1 - (xp4 - xp5);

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
// Row pass control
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
// Corner-turn double buffer
//=================================================================
reg wr_buf;
reg [3:0] rdptr;
reg [1:0] ready;
reg run;
reg [5:0] cnt;

reg signed [20:0] cbuf [0:127];

always @(posedge clk) begin
    if (xwr) begin
        for (i = 0; i < 128; i = i + 1)
            if ((i[6] == wr_buf) && (i[5:3] == xrow))
                cbuf[i] <= xr[i[2:0]];
    end
end

wire       ycap = (!run && ready[rdptr[3]]) ||
                  (run && (cnt[2:0] == 3'd7) && (cnt != 6'd63));

reg signed [20:0] yd [0:7];
always @(posedge clk) begin
    if (ycap) begin
        for (i = 0; i < 8; i = i + 1)
            yd[i] <= cbuf[{rdptr[3], i[2:0], rdptr[2:0]}];
    end
end

//=================================================================
// Sequential column engine: 2 lanes, folded constant multiplies.
// Issue at phase p -> product valid during p+1 -> consume at p+1 edge.
//=================================================================
wire [2:0] ph = cnt[2:0];

reg signed [33:0] mA, mB;
always @(posedge clk) begin
    case (ph)
    3'd0: begin mA <= yd[0] * C4; mB <= yd[4] * C4; end
    3'd1: begin mA <= yd[2] * C2; mB <= yd[6] * C6; end
    3'd2: begin mA <= yd[6] * C2; mB <= yd[2] * C6; end
    3'd3: begin mA <= yd[1] * C1; mB <= yd[7] * C7; end
    3'd4: begin mA <= yd[5] * C5; mB <= yd[3] * C3; end
    3'd5: begin mA <= yd[7] * C1; mB <= yd[1] * C7; end
    3'd6: begin mA <= yd[3] * C5; mB <= yd[5] * C3; end
    default: begin mA <= 34'sd0; mB <= 34'sd0; end
    endcase
end

reg signed [34:0] s0, s1, s2, s3, s4, s5, s6, s7;
reg signed [35:0] t0, t3, t7, t1, t2, t4, aa, bb;
reg signed [31:0] u5, u6, w5, w6;
reg signed [16:0] yr [0:7];

wire signed [31:0] q5 = (w5 + (w5[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] q6 = (w6 + (w6[31] ? 32'sd255 : 32'sd0)) >>> 8;

wire signed [31:0] ye0 = t0 + t7;
wire signed [31:0] ye7 = t0 - t7;
wire signed [31:0] ye3 = t3 + t4;
wire signed [31:0] ye4 = t3 - t4;
wire signed [31:0] yo2 = t2 + q5;
wire signed [31:0] yo5 = t2 - q5;
wire signed [31:0] yo1 = t1 + q6;
wire signed [31:0] yo6 = t1 - q6;

reg [13:1] ydl;
always @(posedge clk) begin
    if (rst || img_start_i) ydl <= 13'b0;
    else ydl <= {ydl[12:1], ycap};
end

always @(posedge clk) begin
    if (run) begin
        case (ph)
        3'd1: begin s0 <= mA + mB; s1 <= mA - mB; end
        3'd2: s3 <= mA + mB;
        3'd3: begin s2 <= mB - mA; t0 <= s0 + s3; t3 <= s0 - s3; end
        3'd4: begin s7 <= mA + mB; t1 <= s1 + s2; t2 <= s1 - s2; end
        3'd5: s6 <= mA + mB;
        3'd6: begin s4 <= mB - mA; t7 <= s7 + s6; aa <= s7 - s6; end
        3'd7: s5 <= mB - mA;
        default: ;
        endcase
    end
    if (ydl[9]) begin t4 <= s4 + s5; bb <= s4 - s5; end
    if (ydl[10]) begin
        u5 <= aa - bb;
        u6 <= aa + bb;
        yr[0] <= ye0 >>> 15;
        yr[7] <= ye7 >>> 15;
        yr[3] <= ye3 >>> 15;
        yr[4] <= ye4 >>> 15;
    end
    if (ydl[11]) begin
        w5 <= u5 * 32'sd181;
        w6 <= u6 * 32'sd181;
    end
    if (ydl[12]) begin
        yr[2] <= yo2 >>> 15;
        yr[5] <= yo5 >>> 15;
        yr[1] <= yo1 >>> 15;
        yr[6] <= yo6 >>> 15;
    end
end

//=================================================================
// Control + output holding / streaming
//=================================================================
reg signed [16:0] hold [0:7];
reg [12:0] odv;
reg [5:0] ocd [0:12];

always @(posedge clk) begin
    if (rst || img_start_i) begin
        wr_buf <= 1'b0; rdptr <= 4'd0; ready <= 2'b0;
        run <= 1'b0; cnt <= 6'd0;
        odv <= 13'b0;
        for (i = 0; i < 13; i = i + 1) ocd[i] <= 6'd0;
    end else begin
        if (xwr && (b5 == 6'd57)) begin
            ready[wr_buf] <= 1'b1;
            wr_buf <= ~wr_buf;
        end
        if (!run) begin
            if (ready[rdptr[3]]) begin
                run <= 1'b1;
                cnt <= 6'd0;
                rdptr[2:0] <= 3'd0;
            end
        end else begin
            cnt <= cnt + 6'd1;
            if (cnt[2:0] == 3'd6) rdptr[2:0] <= rdptr[2:0] + 3'd1;
            if (cnt == 6'd63) begin
                run <= 1'b0;
                ready[rdptr[3]] <= 1'b0;
                rdptr[3] <= ~rdptr[3];
                rdptr[2:0] <= 3'd0;
            end
        end
        odv <= {odv[11:0], run};
        ocd[0] <= cnt;
        for (i = 1; i < 13; i = i + 1) ocd[i] <= ocd[i-1];
    end
end

always @(posedge clk) begin
    if (ydl[13])
        for (i = 0; i < 8; i = i + 1) hold[i] <= yr[i];
end

assign outport_valid_o = odv[12];
assign outport_idx_o   = {ocd[12][2:0], ocd[12][5:3]};
wire signed [16:0] od = hold[ocd[12][2:0]];
assign outport_data_o  = {{15{od[16]}}, od};

endmodule
