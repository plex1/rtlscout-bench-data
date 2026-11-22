// jpeg_idct_2d - optimized 2-D IDCT, bit-exact with core_jpeg original.
// v9 = v4 with CSD-coded constant multiplies (fewer partial terms).
// CSD: C1=2^12-2^6+2^4+1; C2=2^12-2^8+2^3; C3=2^12-2^8+2^4-2;
//      C4=2^12-2^10-2^7+2^4; C5=2^11+2^8-2^2; C6=2^10+2^9+2^4-1;
//      C7=2^10-2^7-1; 181=2^8-2^6+2^4-2^2+1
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
// Row pass stage 1: CSD constant products (no wrap: < 2^29)
//=================================================================
// C1=4017=4096-64-16+1; C2=3784=4096-256-64+8;
// C3=3406=2048+1024+256+64+16-2; C4=2896=2048+512+256+64+16;
// C5=2276=2048+256-32+4; C6=1567=1024+512+32-1; C7=799=512+256+32-1
wire signed [29:0] xp0w = (xu <<< 11) + (xu <<< 9) + (xu <<< 8) + (xu <<< 6) + (xu <<< 4);
wire signed [29:0] xp1w = (xv <<< 11) + (xv <<< 9) + (xv <<< 8) + (xv <<< 6) + (xv <<< 4);
wire signed [28:0] xp2w = (xe2 <<< 12) - (xe2 <<< 8) - (xe2 <<< 6) + (xe2 <<< 3);
wire signed [28:0] xp3w = (xe6 <<< 10) + (xe6 <<< 9) + (xe6 <<< 5) - xe6;
wire signed [28:0] xp4w = (xe2 <<< 10) + (xe2 <<< 9) + (xe2 <<< 5) - xe2;
wire signed [28:0] xp5w = (xe6 <<< 12) - (xe6 <<< 8) - (xe6 <<< 6) + (xe6 <<< 3);
wire signed [28:0] xp6w = (xo1 <<< 12) - (xo1 <<< 6) - (xo1 <<< 4) + xo1;
wire signed [28:0] xp7w = (xo7 <<< 9) + (xo7 <<< 8) + (xo7 <<< 5) - xo7;
wire signed [28:0] xp8w = (xo5 <<< 11) + (xo5 <<< 8) - (xo5 <<< 5) + (xo5 <<< 2);
wire signed [28:0] xp9w = (xo3 <<< 12) - (xo3 <<< 9) - (xo3 <<< 8) + (xo3 <<< 6) + (xo3 <<< 4) - (xo3 <<< 1);
wire signed [28:0] xp10w = (xo1 <<< 9) + (xo1 <<< 8) + (xo1 <<< 5) - xo1;
wire signed [28:0] xp11w = (xo7 <<< 12) - (xo7 <<< 6) - (xo7 <<< 4) + xo7;
wire signed [28:0] xp12w = (xo5 <<< 12) - (xo5 <<< 9) - (xo5 <<< 8) + (xo5 <<< 6) + (xo5 <<< 4) - (xo5 <<< 1);
wire signed [28:0] xp13w = (xo3 <<< 11) + (xo3 <<< 8) - (xo3 <<< 5) + (xo3 <<< 2);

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
wire signed [31:0] xpB = xp10 + xp13;
wire signed [31:0] xnB = xp11 + xp12;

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
wire signed [31:0] xw5w = (xu5 <<< 7) + (xu5 <<< 5) + (xu5 <<< 4) + (xu5 <<< 2) + xu5;
wire signed [31:0] xw6w = (xu6 <<< 7) + (xu6 <<< 5) + (xu6 <<< 4) + (xu6 <<< 2) + xu6;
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
// Sequential column engine: 2 lanes, CSD constants.
// issue ph p -> product@p+1 -> consume edge p+1
//=================================================================
wire [2:0] ph = cnt[2:0];

wire signed [33:0] t4a = (yd[0] <<< 11) + (yd[0] <<< 9) + (yd[0] <<< 8) + (yd[0] <<< 6) + (yd[0] <<< 4);
wire signed [33:0] t4b = (yd[4] <<< 11) + (yd[4] <<< 9) + (yd[4] <<< 8) + (yd[4] <<< 6) + (yd[4] <<< 4);
wire signed [33:0] t2a = (yd[2] <<< 12) - (yd[2] <<< 8) - (yd[2] <<< 6) + (yd[2] <<< 3);
wire signed [33:0] t6a = (yd[6] <<< 10) + (yd[6] <<< 9) + (yd[6] <<< 5) - yd[6];
wire signed [33:0] t6b = (yd[6] <<< 12) - (yd[6] <<< 8) - (yd[6] <<< 6) + (yd[6] <<< 3);
wire signed [33:0] t2b = (yd[2] <<< 10) + (yd[2] <<< 9) + (yd[2] <<< 5) - yd[2];
wire signed [33:0] t1a = (yd[1] <<< 12) - (yd[1] <<< 6) - (yd[1] <<< 4) + yd[1];
wire signed [33:0] t7a = (yd[7] <<< 9) + (yd[7] <<< 8) + (yd[7] <<< 5) - yd[7];
wire signed [33:0] t5a = (yd[5] <<< 11) + (yd[5] <<< 8) - (yd[5] <<< 5) + (yd[5] <<< 2);
wire signed [33:0] t3a = (yd[3] <<< 12) - (yd[3] <<< 9) - (yd[3] <<< 8) + (yd[3] <<< 6) + (yd[3] <<< 4) - (yd[3] <<< 1);
wire signed [33:0] t7b = (yd[7] <<< 12) - (yd[7] <<< 6) - (yd[7] <<< 4) + yd[7];
wire signed [33:0] t1b = (yd[1] <<< 9) + (yd[1] <<< 8) + (yd[1] <<< 5) - yd[1];
wire signed [33:0] t3b = (yd[3] <<< 11) + (yd[3] <<< 8) - (yd[3] <<< 5) + (yd[3] <<< 2);
wire signed [33:0] t5b = (yd[5] <<< 12) - (yd[5] <<< 9) - (yd[5] <<< 8) + (yd[5] <<< 6) + (yd[5] <<< 4) - (yd[5] <<< 1);

reg signed [33:0] mA, mB;
always @(posedge clk) begin
    case (ph)
    3'd0: begin mA <= t4a; mB <= t4b; end
    3'd1: begin mA <= t2a; mB <= t6a; end
    3'd2: begin mA <= t2b; mB <= t6b; end
    3'd3: begin mA <= t1a; mB <= t7a; end
    3'd4: begin mA <= t5a; mB <= t3a; end
    3'd5: begin mA <= t1b; mB <= t7b; end
    3'd6: begin mA <= t5b; mB <= t3b; end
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
        3'd3: begin s2 <= mA - mB; t0 <= s0 + s3; t3 <= s0 - s3; end
        3'd4: begin s7 <= mA + mB; t1 <= s1 + s2; t2 <= s1 - s2; end
        3'd5: s6 <= mA + mB;
        3'd6: begin s4 <= mA - mB; t7 <= s7 + s6; aa <= s7 - s6; end
        3'd7: s5 <= mA - mB;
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
        w5 <= (u5 <<< 7) + (u5 <<< 5) + (u5 <<< 4) + (u5 <<< 2) + u5;
        w6 <= (u6 <<< 7) + (u6 <<< 5) + (u6 <<< 4) + (u6 <<< 2) + u6;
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
