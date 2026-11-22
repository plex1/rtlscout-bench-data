// jpeg_idct_2d - optimized 2-D IDCT, bit-exact with core_jpeg original.
// v8: all constant multiplies split into registered hi/lo 6-bit halves.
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

// C = hi*64 + lo: C1=(62,49) C2=(59,8) C3=(53,14) C4=(45,16)
//                C5=(35,36) C6=(24,31) C7=(12,31)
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
// Row pass stage 1a: hi/lo partial products
//=================================================================
reg signed [22:0] xh0,xh1,xh2,xh3,xh4,xh5,xh6,xh7,xh8,xh9,xh10,xh11,xh12,xh13;
reg signed [22:0] xl0,xl1,xl2,xl3,xl4,xl5,xl6,xl7,xl8,xl9,xl10,xl11,xl12,xl13;
always @(posedge clk) begin
    xh0 <= xu * 7'sd45;  xl0 <= xu * 7'sd16;
    xh1 <= xv * 7'sd45;  xl1 <= xv * 7'sd16;
    xh2 <= xe2 * 7'sd59; xl2 <= xe2 * 7'sd8;
    xh3 <= xe6 * 7'sd24; xl3 <= xe6 * 7'sd31;
    xh4 <= xe2 * 7'sd24; xl4 <= xe2 * 7'sd31;
    xh5 <= xe6 * 7'sd59; xl5 <= xe6 * 7'sd8;
    xh6 <= xo1 * 7'sd62; xl6 <= xo1 * 7'sd49;
    xh7 <= xo7 * 7'sd12; xl7 <= xo7 * 7'sd31;
    xh8 <= xo5 * 7'sd35; xl8 <= xo5 * 7'sd36;
    xh9 <= xo3 * 7'sd53; xl9 <= xo3 * 7'sd14;
    xh10 <= xo1 * 7'sd12; xl10 <= xo1 * 7'sd31;
    xh11 <= xo7 * 7'sd62; xl11 <= xo7 * 7'sd49;
    xh12 <= xo5 * 7'sd53; xl12 <= xo5 * 7'sd14;
    xh13 <= xo3 * 7'sd35; xl13 <= xo3 * 7'sd36;
end

//=================================================================
// Row pass stage 1b: combine halves (exact, < 2^29)
//=================================================================
wire signed [29:0] xp0w = (xh0 <<< 6) + xl0;
wire signed [29:0] xp1w = (xh1 <<< 6) + xl1;
wire signed [29:0] xp2w = (xh2 <<< 6) + xl2;
wire signed [29:0] xp3w = (xh3 <<< 6) + xl3;
wire signed [29:0] xp4w = (xh4 <<< 6) + xl4;
wire signed [29:0] xp5w = (xh5 <<< 6) + xl5;
wire signed [29:0] xp6w = (xh6 <<< 6) + xl6;
wire signed [29:0] xp7w = (xh7 <<< 6) + xl7;
wire signed [29:0] xp8w = (xh8 <<< 6) + xl8;
wire signed [29:0] xp9w = (xh9 <<< 6) + xl9;
wire signed [29:0] xp10w = (xh10 <<< 6) + xl10;
wire signed [29:0] xp11w = (xh11 <<< 6) + xl11;
wire signed [29:0] xp12w = (xh12 <<< 6) + xl12;
wire signed [29:0] xp13w = (xh13 <<< 6) + xl13;

reg signed [29:0] xp0, xp1, xp2, xp3, xp4, xp5, xp6, xp7;
reg signed [29:0] xp8, xp9, xp10, xp11, xp12, xp13;
always @(posedge clk) begin
    xp0 <= xp0w; xp1 <= xp1w; xp2 <= xp2w; xp3 <= xp3w;
    xp4 <= xp4w; xp5 <= xp5w; xp6 <= xp6w; xp7 <= xp7w;
    xp8 <= xp8w; xp9 <= xp9w; xp10 <= xp10w; xp11 <= xp11w;
    xp12 <= xp12w; xp13 <= xp13w;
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
// Row pass stage 3: even outputs >>> 11; *181 hi/lo partials
// 181 = 2*64 + 53 ; only low 32 bits matter
//=================================================================
reg [25:0] xg5, xg6;          // (u*2) low 26 bits
reg signed [31:0] xk5, xk6;   // u*53 mod 2^32
reg signed [20:0] xr [0:7];
always @(posedge clk) begin
    xg5 <= (xu5 * 32'sd2);
    xg6 <= (xu6 * 32'sd2);
    xk5 <= xu5 * 32'sd53;
    xk6 <= xu6 * 32'sd53;
    xr[0] <= (xt0 + xt7) >>> 11;
    xr[7] <= (xt0 - xt7) >>> 11;
    xr[3] <= (xt3 + xt4) >>> 11;
    xr[4] <= (xt3 - xt4) >>> 11;
end

//=================================================================
// Row pass stage 3b: combine *181 halves (mod 2^32)
//=================================================================
reg signed [31:0] xw5, xw6;
always @(posedge clk) begin
    xw5 <= {xg5, 6'b0} + xk5;
    xw6 <= {xg6, 6'b0} + xk6;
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
// Row pass control (7-stage valid/beat delay)
//=================================================================
reg [5:0] beat;
reg v1, v2, v3, v4, v5, v6, v7;
reg [5:0] b1, b2, b3, b4, b5, b6, b7;
always @(posedge clk) begin
    if (rst || img_start_i) begin
        beat <= 6'd0;
        v1 <= 0; v2 <= 0; v3 <= 0; v4 <= 0; v5 <= 0; v6 <= 0; v7 <= 0;
        b1 <= 0; b2 <= 0; b3 <= 0; b4 <= 0; b5 <= 0; b6 <= 0; b7 <= 0;
    end else begin
        if (inport_valid_i) beat <= beat + 6'd1;
        v1 <= inport_valid_i && (inport_idx_i == 3'd1);
        b1 <= beat;
        v2 <= v1; b2 <= b1;
        v3 <= v2; b3 <= b2;
        v4 <= v3; b4 <= b3;
        v5 <= v4; b5 <= b4;
        v6 <= v5; b6 <= b5;
        v7 <= v6; b7 <= b6;
    end
end

wire       xwr  = v7 && (b7[2:0] == 3'd1);
wire [2:0] xrow = b7[5:3];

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
// Sequential column engine: 2 lanes, hi/lo split constants.
// issue ph p -> partials@p+1 -> product@p+2 -> consume edge p+2
//=================================================================
wire [2:0] ph = cnt[2:0];

reg signed [26:0] hA, lA, hB, lB;
always @(posedge clk) begin
    case (ph)
    3'd0: begin hA <= yd[0]*7'sd45; lA <= yd[0]*7'sd16;
                hB <= yd[4]*7'sd45; lB <= yd[4]*7'sd16; end
    3'd1: begin hA <= yd[2]*7'sd59; lA <= yd[2]*7'sd8;
                hB <= yd[6]*7'sd24; lB <= yd[6]*7'sd31; end
    3'd2: begin hA <= yd[6]*7'sd59; lA <= yd[6]*7'sd8;
                hB <= yd[2]*7'sd24; lB <= yd[2]*7'sd31; end
    3'd3: begin hA <= yd[1]*7'sd62; lA <= yd[1]*7'sd49;
                hB <= yd[7]*7'sd12; lB <= yd[7]*7'sd31; end
    3'd4: begin hA <= yd[5]*7'sd35; lA <= yd[5]*7'sd36;
                hB <= yd[3]*7'sd53; lB <= yd[3]*7'sd14; end
    3'd5: begin hA <= yd[7]*7'sd62; lA <= yd[7]*7'sd49;
                hB <= yd[1]*7'sd12; lB <= yd[1]*7'sd31; end
    3'd6: begin hA <= yd[3]*7'sd35; lA <= yd[3]*7'sd36;
                hB <= yd[5]*7'sd53; lB <= yd[5]*7'sd14; end
    default: begin hA <= 0; lA <= 0; hB <= 0; lB <= 0; end
    endcase
end

wire signed [33:0] mAw = (hA <<< 6) + lA;
wire signed [33:0] mBw = (hB <<< 6) + lB;
reg signed [33:0] mA, mB;
always @(posedge clk) begin
    mA <= mAw;
    mB <= mBw;
end

reg signed [34:0] s0, s1, s2, s3, s4, s5, s6, s7;
reg signed [35:0] t0, t3, t7, t1, t2, t4, aa, bb;
reg signed [31:0] u5, u6, w5, w6;
reg [25:0] g5, g6;
reg signed [31:0] k5, k6;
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

reg [15:1] ydl;
always @(posedge clk) begin
    if (rst || img_start_i) ydl <= 15'b0;
    else ydl <= {ydl[14:1], ycap};
end

always @(posedge clk) begin
    if (run) begin
        case (ph)
        3'd2: begin s0 <= mA + mB; s1 <= mA - mB; end
        3'd3: s3 <= mA + mB;
        3'd4: begin s2 <= mB - mA; t0 <= s0 + s3; t3 <= s0 - s3; end
        3'd5: begin s7 <= mA + mB; t1 <= s1 + s2; t2 <= s1 - s2; end
        3'd6: s6 <= mA + mB;
        3'd7: begin s4 <= mB - mA; t7 <= s7 + s6; aa <= s7 - s6; end
        default: ;
        endcase
    end
    if (ydl[9]) s5 <= mB - mA;
    if (ydl[10]) begin t4 <= s4 + s5; bb <= s4 - s5; end
    if (ydl[11]) begin
        u5 <= aa - bb;
        u6 <= aa + bb;
        yr[0] <= ye0 >>> 15;
        yr[7] <= ye7 >>> 15;
        yr[3] <= ye3 >>> 15;
        yr[4] <= ye4 >>> 15;
    end
    if (ydl[12]) begin
        g5 <= (u5 * 32'sd2);
        g6 <= (u6 * 32'sd2);
        k5 <= u5 * 32'sd53;
        k6 <= u6 * 32'sd53;
    end
    if (ydl[13]) begin
        w5 <= {g5, 6'b0} + k5;
        w6 <= {g6, 6'b0} + k6;
    end
    if (ydl[14]) begin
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
reg [14:0] odv;
reg [5:0] ocd [0:14];

always @(posedge clk) begin
    if (rst || img_start_i) begin
        wr_buf <= 1'b0; rdptr <= 4'd0; ready <= 2'b0;
        run <= 1'b0; cnt <= 6'd0;
        odv <= 15'b0;
        for (i = 0; i < 15; i = i + 1) ocd[i] <= 6'd0;
    end else begin
        if (xwr && (b7 == 6'd57)) begin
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
        odv <= {odv[13:0], run};
        ocd[0] <= cnt;
        for (i = 1; i < 15; i = i + 1) ocd[i] <= ocd[i-1];
    end
end

always @(posedge clk) begin
    if (ydl[15])
        for (i = 0; i < 8; i = i + 1) hold[i] <= yr[i];
end

assign outport_valid_o = odv[14];
assign outport_idx_o   = {ocd[14][2:0], ocd[14][5:3]};
wire signed [16:0] od = hold[ocd[14][2:0]];
assign outport_data_o  = {{15{od[16]}}, od};

endmodule
