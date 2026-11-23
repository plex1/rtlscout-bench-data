// jpeg_idct_2d — optimized full 8x8 2-D IDCT (baseline JPEG decoder).
// Behaviorally exact re-implementation of core_jpeg x-pass -> corner turn ->
// y-pass: same fixed-point arithmetic (32-bit wrap, >>>11 / >>>15,
// (x*181)/256 truncating toward zero), same output order/idx labels.
// Structure: fully-parallel constant-multiplier row engine, single 64x20
// transposed register buffer, fully-parallel column engine, ping-pong
// output bank + streamer.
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

localparam signed [15:0] C1 = 16'sd4017;
localparam signed [15:0] C2 = 16'sd3784;
localparam signed [15:0] C3 = 16'sd3406;
localparam signed [15:0] C4 = 16'sd2896;
localparam signed [15:0] C5 = 16'sd2276;
localparam signed [15:0] C6 = 16'sd1567;
localparam signed [15:0] C7 = 16'sd799;

wire signed [15:0] d0 = inport_data0_i;
wire signed [15:0] d1 = inport_data1_i;
wire signed [15:0] d2 = inport_data2_i;
wire signed [15:0] d3 = inport_data3_i;

wire tv0 = inport_valid_i && (inport_idx_i == 3'd0);
wire tv1 = inport_valid_i && (inport_idx_i == 3'd1);

//-----------------------------------------------------------------
// Control
//-----------------------------------------------------------------
reg [2:0] rc;          // row counter (writes)
reg v1,v2,v3,v4,v5,v6; // row-engine strobes
reg colactive;
reg [2:0] colcnt;
reg s0,s1,s2,s3,s4,s5,s6; // column-engine strobes
reg [2:0] colwr_cnt;
reg out_active;
reg [5:0] k;

wire we = v6;                    // row result write (beat7 edge)
wire blockdone = we && (rc==3'd7);
wire cw = s5;                    // column result write

always @(posedge clk) begin
    if (rst || img_start_i) begin
        rc <= 3'd0;
        v1<=0; v2<=0; v3<=0; v4<=0; v5<=0; v6<=0;
        colactive <= 1'b0;
        colcnt <= 3'd0;
        s0<=0; s1<=0; s2<=0; s3<=0; s4<=0; s5<=0; s6<=0;
        colwr_cnt <= 3'd0;
        out_active <= 1'b0;
        k <= 6'd0;
    end else begin
        if (we) rc <= rc + 3'd1;
        v1<=tv1; v2<=v1; v3<=v2; v4<=v3; v5<=v4; v6<=v5;

        if (blockdone) begin
            colactive <= 1'b1;
            colcnt <= 3'd0;
        end else if (colactive) begin
            colcnt <= colcnt + 3'd1;
            if (colcnt == 3'd7) colactive <= 1'b0;
        end
        s0<=colactive; s1<=s0; s2<=s1; s3<=s2; s4<=s3; s5<=s4; s6<=s5;

        if (cw) colwr_cnt <= colwr_cnt + 3'd1;

        if (cw && colwr_cnt == 3'd0) begin
            out_active <= 1'b1;
            k <= 6'd0;
        end else if (out_active) begin
            k <= k + 6'd1;
            if (k == 6'd63) out_active <= 1'b0;
        end
    end
end

//-----------------------------------------------------------------
// Row engine (1-D IDCT, OUT_SHIFT=11), constant multiplies.
// Even-lane products sampled at beat0 edge, odd-lane at beat1 edge.
//-----------------------------------------------------------------
reg signed [27:0] rpe1,rpe2,rpe4,rpe5;
reg signed [28:0] rpe3,rpe6;
reg signed [27:0] rpo1,rpo2,rpo3,rpo4,rpo5,rpo6,rpo7,rpo8;
reg signed [28:0] rs0,rs1,rs2,rs3,rs4,rs5,rs6,rs7;
reg signed [29:0] rt0,rt3,rt7,rt4,rt5,rt6;
reg signed [29:0] rt1,rt2;   // held (enable v1)
reg signed [19:0] re0,re7,re3,re4; // held (enable v2)
reg signed [31:0] ru,rv;
reg signed [31:0] rw1,rw2;
reg signed [23:0] rq1,rq2;

wire signed [30:0] rt7w = rs6 + rs7;
wire signed [30:0] rt4w = rs4 + rs5;

always @(posedge clk) begin
    // E0: even products (lanes = c0,c2,c4,c6)
    rpe1 <= d1 * C2;
    rpe2 <= d3 * C6;
    rpe3 <= (d0 + d2) * C4;
    rpe4 <= d1 * C6;
    rpe5 <= d3 * C2;
    rpe6 <= (d0 - d2) * C4;
    // E1: odd products (lanes = c1,c3,c5,c7)
    rpo1 <= d0 * C1;
    rpo2 <= d3 * C7;
    rpo3 <= d2 * C5;
    rpo4 <= d1 * C3;
    rpo5 <= d0 * C7;
    rpo6 <= d3 * C1;
    rpo7 <= d2 * C3;
    rpo8 <= d1 * C5;
    // E1: even sums (from E0 products)
    rs0 <= rpe3;
    rs1 <= rpe6;
    rs3 <= rpe1 + rpe2;
    rs2 <= rpe4 - rpe5;
    // E2: odd sums (from E1 products)
    rs7 <= rpo1 + rpo2;
    rs6 <= rpo3 + rpo4;
    rs4 <= rpo5 - rpo6;
    rs5 <= rpo7 - rpo8;
    // E2: even butterflies
    rt0 <= rs0 + rs3;
    rt3 <= rs0 - rs3;
    if (v1) begin
        rt1 <= rs1 + rs2;
        rt2 <= rs1 - rs2;
    end
    // E3: odd butterflies
    rt7 <= rs6 + rs7;
    rt4 <= rs4 + rs5;
    rt5 <= rs4 - rs5;
    rt6 <= rs7 - rs6;
    if (v2) begin
        re0 <= (rt0 + rt7w) >>> 11;
        re7 <= (rt0 - rt7w) >>> 11;
        re3 <= (rt3 + rt4w) >>> 11;
        re4 <= (rt3 - rt4w) >>> 11;
    end
    // E4
    ru <= rt6 - rt5;
    rv <= rt5 + rt6;
    // E5 (wrap at 32 bits)
    rw1 <= ru * 32'sd181;
    rw2 <= rv * 32'sd181;
    // E6: signed divide by 256, truncating toward zero
    rq1 <= (rw1 + (rw1[31] ? 32'sd255 : 32'sd0)) >>> 8;
    rq2 <= (rw2 + (rw2[31] ? 32'sd255 : 32'sd0)) >>> 8;
end

//-----------------------------------------------------------------
// Transpose buffer: 64 x 20, stored transposed [col][row].
// Written one row per 8 beats (beat7 edge); read one column per cycle
// for 8 cycles right after the block's last row write.
//-----------------------------------------------------------------
reg signed [19:0] mem_t [0:63];

always @(posedge clk) begin
    if (we) begin
        mem_t[{3'd0, rc}] <= re0;
        mem_t[{3'd1, rc}] <= (rt1 + rq2) >>> 11;
        mem_t[{3'd2, rc}] <= (rt2 + rq1) >>> 11;
        mem_t[{3'd3, rc}] <= re3;
        mem_t[{3'd4, rc}] <= re4;
        mem_t[{3'd5, rc}] <= (rt2 - rq1) >>> 11;
        mem_t[{3'd6, rc}] <= (rt1 - rq2) >>> 11;
        mem_t[{3'd7, rc}] <= re7;
    end
end

wire signed [19:0] a0 = mem_t[{colcnt, 3'd0}];
wire signed [19:0] a1 = mem_t[{colcnt, 3'd1}];
wire signed [19:0] a2 = mem_t[{colcnt, 3'd2}];
wire signed [19:0] a3 = mem_t[{colcnt, 3'd3}];
wire signed [19:0] a4 = mem_t[{colcnt, 3'd4}];
wire signed [19:0] a5 = mem_t[{colcnt, 3'd5}];
wire signed [19:0] a6 = mem_t[{colcnt, 3'd6}];
wire signed [19:0] a7 = mem_t[{colcnt, 3'd7}];

//-----------------------------------------------------------------
// Column engine (1-D IDCT, OUT_SHIFT=15), 32-bit modular arithmetic.
// All 14 products sampled at E'0 from the column read mux.
//-----------------------------------------------------------------
reg signed [31:0] ce1,ce2,ce3,ce4,ce5,ce6;
reg signed [31:0] co1,co2,co3,co4,co5,co6,co7,co8;
reg signed [31:0] cs0,cs1,cs2,cs3,cs4,cs5,cs6,cs7;
reg signed [31:0] ct0,ct3,ct7,ct4,ct5,ct6;
reg signed [31:0] ct1,ct2;
reg signed [17:0] cf0,cf7,cf3,cf4;
reg signed [31:0] cu,cv;
reg signed [31:0] cw1,cw2;
reg signed [23:0] cq1,cq2;
// delay lines to align t1/t2 and f* with the odd-part (cq) path
reg signed [31:0] t1_u,t2_u, t1_w,t2_w, t1_q,t2_q;
reg signed [17:0] f0_w,f7_w,f3_w,f4_w, f0_q,f7_q,f3_q,f4_q;

always @(posedge clk) begin
    // E'0: all products
    ce1 <= a2 * C2;
    ce2 <= a6 * C6;
    ce3 <= (a0 + a4) * C4;
    ce4 <= a2 * C6;
    ce5 <= a6 * C2;
    ce6 <= (a0 - a4) * C4;
    co1 <= a1 * C1;
    co2 <= a7 * C7;
    co3 <= a5 * C5;
    co4 <= a3 * C3;
    co5 <= a1 * C7;
    co6 <= a7 * C1;
    co7 <= a5 * C3;
    co8 <= a3 * C5;
    // E'1: sums
    cs0 <= ce3;
    cs1 <= ce6;
    cs3 <= ce1 + ce2;
    cs2 <= ce4 - ce5;
    cs7 <= co1 + co2;
    cs6 <= co3 + co4;
    cs4 <= co5 - co6;
    cs5 <= co7 - co8;
    // E'2: butterflies
    ct0 <= cs0 + cs3;
    ct3 <= cs0 - cs3;
    ct1 <= cs1 + cs2;
    ct2 <= cs1 - cs2;
    ct7 <= cs6 + cs7;
    ct4 <= cs4 + cs5;
    ct5 <= cs4 - cs5;
    ct6 <= cs7 - cs6;
    // E'3
    cf0 <= (ct0 + ct7) >>> 15;
    cf7 <= (ct0 - ct7) >>> 15;
    cf3 <= (ct3 + ct4) >>> 15;
    cf4 <= (ct3 - ct4) >>> 15;
    cu <= ct6 - ct5;
    cv <= ct5 + ct6;
    t1_u <= ct1; t2_u <= ct2;
    // E'4
    cw1 <= cu * 32'sd181;
    cw2 <= cv * 32'sd181;
    t1_w <= t1_u; t2_w <= t2_u;
    f0_w <= cf0; f7_w <= cf7; f3_w <= cf3; f4_w <= cf4;
    // E'5
    cq1 <= (cw1 + (cw1[31] ? 32'sd255 : 32'sd0)) >>> 8;
    cq2 <= (cw2 + (cw2[31] ? 32'sd255 : 32'sd0)) >>> 8;
    t1_q <= t1_w; t2_q <= t2_w;
    f0_q <= f0_w; f7_q <= f7_w; f3_q <= f3_w; f4_q <= f4_w;
end

//-----------------------------------------------------------------
// Output bank (64x18, row-major) + streamer. Single bank is safe:
// next block's first column write comes >=2 cycles after the last
// read of the current stream (inter-block gap >=2 idle cycles).
//-----------------------------------------------------------------
reg signed [17:0] obank [0:63];

always @(posedge clk) begin
    if (cw) begin
        obank[{colwr_cnt,3'd0}] <= f0_q;
        obank[{colwr_cnt,3'd1}] <= (t1_q + cq2) >>> 15;
        obank[{colwr_cnt,3'd2}] <= (t2_q + cq1) >>> 15;
        obank[{colwr_cnt,3'd3}] <= f3_q;
        obank[{colwr_cnt,3'd4}] <= f4_q;
        obank[{colwr_cnt,3'd5}] <= (t2_q - cq1) >>> 15;
        obank[{colwr_cnt,3'd6}] <= (t1_q - cq2) >>> 15;
        obank[{colwr_cnt,3'd7}] <= f7_q;
    end
end

wire signed [17:0] oval = obank[k];

assign outport_valid_o = out_active;
assign outport_data_o  = {{14{oval[17]}}, oval};
assign outport_idx_o   = {k[2:0], k[5:3]};

endmodule
