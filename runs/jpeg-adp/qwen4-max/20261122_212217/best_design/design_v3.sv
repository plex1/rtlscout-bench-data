// jpeg_idct_2d — optimized full 8x8 2-D IDCT (baseline JPEG decoder).
// v3 = v2 (CSD constant mults, row-banked transpose) + output shift-register
// streamer (8 parallel-load shift regs + 8:1 mux instead of 64:1 RAM mux).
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

function signed [31:0] mC1(input signed [31:0] x);
    mC1 = ((x<<<12) - (x<<<6)) - ((x<<<4) - x);
endfunction
function signed [31:0] mC2(input signed [31:0] x);
    mC2 = ((x<<<12) - (x<<<8)) - ((x<<<6) - (x<<<3));
endfunction
function signed [31:0] mC3(input signed [31:0] x);
    mC3 = ((x<<<12) - (x<<<10)) + (((x<<<8) + (x<<<6)) + ((x<<<4) - (x<<<1)));
endfunction
function signed [31:0] mC4(input signed [31:0] x);
    mC4 = ((x<<<12) - (x<<<10)) - (((x<<<7) + (x<<<6)) - (x<<<4));
endfunction
function signed [31:0] mC5(input signed [31:0] x);
    mC5 = ((x<<<11) + (x<<<8)) - ((x<<<5) - (x<<<2));
endfunction
function signed [31:0] mC6(input signed [31:0] x);
    mC6 = ((x<<<10) + (x<<<9)) + ((x<<<5) - x);
endfunction
function signed [31:0] mC7(input signed [31:0] x);
    mC7 = ((x<<<10) - (x<<<8)) + ((x<<<5) - x);
endfunction
function signed [31:0] m181(input signed [31:0] x);
    m181 = ((x<<<8) - (x<<<6)) - (((x<<<3) + (x<<<1)) + x);
endfunction

wire signed [31:0] d0 = {{16{inport_data0_i[15]}}, inport_data0_i};
wire signed [31:0] d1 = {{16{inport_data1_i[15]}}, inport_data1_i};
wire signed [31:0] d2 = {{16{inport_data2_i[15]}}, inport_data2_i};
wire signed [31:0] d3 = {{16{inport_data3_i[15]}}, inport_data3_i};

wire tv1 = inport_valid_i && (inport_idx_i == 3'd1);

//-----------------------------------------------------------------
// Control
//-----------------------------------------------------------------
reg [2:0] rc;
reg v1,v2,v3,v4,v5,v6;
reg colactive;
reg [2:0] colcnt;
reg s0,s1,s2,s3,s4,s5,s6;
reg [2:0] colwr_cnt;
reg out_active;
reg [5:0] k;

wire we = v6;
wire blockdone = we && (rc==3'd7);
wire cw = s5;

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
// Row engine (1-D IDCT, OUT_SHIFT=11)
//-----------------------------------------------------------------
reg signed [27:0] rpe1,rpe2,rpe4,rpe5;
reg signed [28:0] rpe3,rpe6;
reg signed [27:0] rpo1,rpo2,rpo3,rpo4,rpo5,rpo6,rpo7,rpo8;
reg signed [28:0] rs0,rs1,rs2,rs3,rs4,rs5,rs6,rs7;
reg signed [29:0] rt0,rt3,rt7,rt4,rt5,rt6;
reg signed [29:0] rt1,rt2;
reg signed [19:0] re0,re7,re3,re4;
reg signed [31:0] ru,rv;
reg signed [31:0] rw1,rw2;
reg signed [23:0] rq1,rq2;

wire signed [30:0] rt7w = rs6 + rs7;
wire signed [30:0] rt4w = rs4 + rs5;

always @(posedge clk) begin
    rpe1 <= mC2(d1);
    rpe2 <= mC6(d3);
    rpe3 <= mC4(d0 + d2);
    rpe4 <= mC6(d1);
    rpe5 <= mC2(d3);
    rpe6 <= mC4(d0 - d2);
    rpo1 <= mC1(d0);
    rpo2 <= mC7(d3);
    rpo3 <= mC5(d2);
    rpo4 <= mC3(d1);
    rpo5 <= mC7(d0);
    rpo6 <= mC1(d3);
    rpo7 <= mC3(d2);
    rpo8 <= mC5(d1);
    rs0 <= rpe3;
    rs1 <= rpe6;
    rs3 <= rpe1 + rpe2;
    rs2 <= rpe4 - rpe5;
    rs7 <= rpo1 + rpo2;
    rs6 <= rpo3 + rpo4;
    rs4 <= rpo5 - rpo6;
    rs5 <= rpo7 - rpo8;
    rt0 <= rs0 + rs3;
    rt3 <= rs0 - rs3;
    if (v1) begin
        rt1 <= rs1 + rs2;
        rt2 <= rs1 - rs2;
    end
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
    ru <= rt6 - rt5;
    rv <= rt5 + rt6;
    rw1 <= m181(ru);
    rw2 <= m181(rv);
    rq1 <= (rw1 + (rw1[31] ? 32'sd255 : 32'sd0)) >>> 8;
    rq2 <= (rw2 + (rw2[31] ? 32'sd255 : 32'sd0)) >>> 8;
end

//-----------------------------------------------------------------
// Transpose memory: 8 row banks x 8 words x 20 bits.
//-----------------------------------------------------------------
reg signed [19:0] mb0[0:7];
reg signed [19:0] mb1[0:7];
reg signed [19:0] mb2[0:7];
reg signed [19:0] mb3[0:7];
reg signed [19:0] mb4[0:7];
reg signed [19:0] mb5[0:7];
reg signed [19:0] mb6[0:7];
reg signed [19:0] mb7[0:7];

wire signed [19:0] wv0 = re0;
wire signed [19:0] wv1 = (rt1 + rq2) >>> 11;
wire signed [19:0] wv2 = (rt2 + rq1) >>> 11;
wire signed [19:0] wv3 = re3;
wire signed [19:0] wv4 = re4;
wire signed [19:0] wv5 = (rt2 - rq1) >>> 11;
wire signed [19:0] wv6 = (rt1 - rq2) >>> 11;
wire signed [19:0] wv7 = re7;

always @(posedge clk) if (we && rc==3'd0) begin
    mb0[0]<=wv0; mb0[1]<=wv1; mb0[2]<=wv2; mb0[3]<=wv3;
    mb0[4]<=wv4; mb0[5]<=wv5; mb0[6]<=wv6; mb0[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd1) begin
    mb1[0]<=wv0; mb1[1]<=wv1; mb1[2]<=wv2; mb1[3]<=wv3;
    mb1[4]<=wv4; mb1[5]<=wv5; mb1[6]<=wv6; mb1[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd2) begin
    mb2[0]<=wv0; mb2[1]<=wv1; mb2[2]<=wv2; mb2[3]<=wv3;
    mb2[4]<=wv4; mb2[5]<=wv5; mb2[6]<=wv6; mb2[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd3) begin
    mb3[0]<=wv0; mb3[1]<=wv1; mb3[2]<=wv2; mb3[3]<=wv3;
    mb3[4]<=wv4; mb3[5]<=wv5; mb3[6]<=wv6; mb3[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd4) begin
    mb4[0]<=wv0; mb4[1]<=wv1; mb4[2]<=wv2; mb4[3]<=wv3;
    mb4[4]<=wv4; mb4[5]<=wv5; mb4[6]<=wv6; mb4[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd5) begin
    mb5[0]<=wv0; mb5[1]<=wv1; mb5[2]<=wv2; mb5[3]<=wv3;
    mb5[4]<=wv4; mb5[5]<=wv5; mb5[6]<=wv6; mb5[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd6) begin
    mb6[0]<=wv0; mb6[1]<=wv1; mb6[2]<=wv2; mb6[3]<=wv3;
    mb6[4]<=wv4; mb6[5]<=wv5; mb6[6]<=wv6; mb6[7]<=wv7;
end
always @(posedge clk) if (we && rc==3'd7) begin
    mb7[0]<=wv0; mb7[1]<=wv1; mb7[2]<=wv2; mb7[3]<=wv3;
    mb7[4]<=wv4; mb7[5]<=wv5; mb7[6]<=wv6; mb7[7]<=wv7;
end

// replicated per-bank column read counters (fanout reduction)
reg [2:0] cc0,cc1,cc2,cc3,cc4,cc5,cc6,cc7;
always @(posedge clk) begin
    if (rst || img_start_i) begin
        cc0<=0; cc1<=0; cc2<=0; cc3<=0; cc4<=0; cc5<=0; cc6<=0; cc7<=0;
    end else if (blockdone) begin
        cc0<=0; cc1<=0; cc2<=0; cc3<=0; cc4<=0; cc5<=0; cc6<=0; cc7<=0;
    end else if (colactive) begin
        cc0<=cc0+3'd1; cc1<=cc1+3'd1; cc2<=cc2+3'd1; cc3<=cc3+3'd1;
        cc4<=cc4+3'd1; cc5<=cc5+3'd1; cc6<=cc6+3'd1; cc7<=cc7+3'd1;
    end
end

wire signed [31:0] a0 = {{12{mb0[cc0][19]}}, mb0[cc0]};
wire signed [31:0] a1 = {{12{mb1[cc1][19]}}, mb1[cc1]};
wire signed [31:0] a2 = {{12{mb2[cc2][19]}}, mb2[cc2]};
wire signed [31:0] a3 = {{12{mb3[cc3][19]}}, mb3[cc3]};
wire signed [31:0] a4 = {{12{mb4[cc4][19]}}, mb4[cc4]};
wire signed [31:0] a5 = {{12{mb5[cc5][19]}}, mb5[cc5]};
wire signed [31:0] a6 = {{12{mb6[cc6][19]}}, mb6[cc6]};
wire signed [31:0] a7 = {{12{mb7[cc7][19]}}, mb7[cc7]};

//-----------------------------------------------------------------
// Column engine (1-D IDCT, OUT_SHIFT=15)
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
reg signed [31:0] t1_u,t2_u, t1_w,t2_w, t1_q,t2_q;
reg signed [17:0] f0_w,f7_w,f3_w,f4_w, f0_q,f7_q,f3_q,f4_q;

always @(posedge clk) begin
    ce1 <= mC2(a2);
    ce2 <= mC6(a6);
    ce3 <= mC4(a0 + a4);
    ce4 <= mC6(a2);
    ce5 <= mC2(a6);
    ce6 <= mC4(a0 - a4);
    co1 <= mC1(a1);
    co2 <= mC7(a7);
    co3 <= mC5(a5);
    co4 <= mC3(a3);
    co5 <= mC7(a1);
    co6 <= mC1(a7);
    co7 <= mC3(a5);
    co8 <= mC5(a3);
    cs0 <= ce3;
    cs1 <= ce6;
    cs3 <= ce1 + ce2;
    cs2 <= ce4 - ce5;
    cs7 <= co1 + co2;
    cs6 <= co3 + co4;
    cs4 <= co5 - co6;
    cs5 <= co7 - co8;
    ct0 <= cs0 + cs3;
    ct3 <= cs0 - cs3;
    ct1 <= cs1 + cs2;
    ct2 <= cs1 - cs2;
    ct7 <= cs6 + cs7;
    ct4 <= cs4 + cs5;
    ct5 <= cs4 - cs5;
    ct6 <= cs7 - cs6;
    cf0 <= (ct0 + ct7) >>> 15;
    cf7 <= (ct0 - ct7) >>> 15;
    cf3 <= (ct3 + ct4) >>> 15;
    cf4 <= (ct3 - ct4) >>> 15;
    cu <= ct6 - ct5;
    cv <= ct5 + ct6;
    t1_u <= ct1; t2_u <= ct2;
    cw1 <= m181(cu);
    cw2 <= m181(cv);
    t1_w <= t1_u; t2_w <= t2_u;
    f0_w <= cf0; f7_w <= cf7; f3_w <= cf3; f4_w <= cf4;
    cq1 <= (cw1 + (cw1[31] ? 32'sd255 : 32'sd0)) >>> 8;
    cq2 <= (cw2 + (cw2[31] ? 32'sd255 : 32'sd0)) >>> 8;
    t1_q <= t1_w; t2_q <= t2_w;
    f0_q <= f0_w; f7_q <= f7_w; f3_q <= f3_w; f4_q <= f4_w;
end

//-----------------------------------------------------------------
// Output shift-register streamer: 8 rows x 8 pixels, parallel load
// per column write, shift along columns during streaming.
//-----------------------------------------------------------------
reg signed [17:0] sr0[0:7];
reg signed [17:0] sr1[0:7];
reg signed [17:0] sr2[0:7];
reg signed [17:0] sr3[0:7];
reg signed [17:0] sr4[0:7];
reg signed [17:0] sr5[0:7];
reg signed [17:0] sr6[0:7];
reg signed [17:0] sr7[0:7];

wire signed [17:0] nv0 = f0_q;
wire signed [17:0] nv1 = (t1_q + cq2) >>> 15;
wire signed [17:0] nv2 = (t2_q + cq1) >>> 15;
wire signed [17:0] nv3 = f3_q;
wire signed [17:0] nv4 = f4_q;
wire signed [17:0] nv5 = (t2_q - cq1) >>> 15;
wire signed [17:0] nv6 = (t1_q - cq2) >>> 15;
wire signed [17:0] nv7 = f7_q;

always @(posedge clk) if (cw) sr0[colwr_cnt] <= nv0;
always @(posedge clk) if (cw) sr1[colwr_cnt] <= nv1;
always @(posedge clk) if (cw) sr2[colwr_cnt] <= nv2;
always @(posedge clk) if (cw) sr3[colwr_cnt] <= nv3;
always @(posedge clk) if (cw) sr4[colwr_cnt] <= nv4;
always @(posedge clk) if (cw) sr5[colwr_cnt] <= nv5;
always @(posedge clk) if (cw) sr6[colwr_cnt] <= nv6;
always @(posedge clk) if (cw) sr7[colwr_cnt] <= nv7;

// replicated output column counters + one-hot row selector
reg [2:0] oc0,oc1,oc2,oc3,oc4,oc5,oc6,oc7;
reg [7:0] rowoh;
always @(posedge clk) begin
    if (rst || img_start_i) begin
        oc0<=0; oc1<=0; oc2<=0; oc3<=0; oc4<=0; oc5<=0; oc6<=0; oc7<=0;
        rowoh <= 8'h01;
    end else if (cw && colwr_cnt == 3'd0) begin
        oc0<=0; oc1<=0; oc2<=0; oc3<=0; oc4<=0; oc5<=0; oc6<=0; oc7<=0;
        rowoh <= 8'h01;
    end else if (out_active) begin
        rowoh <= {rowoh[6:0], rowoh[7]};
        if (k[2:0] == 3'd7) begin
            oc0<=oc0+3'd1; oc1<=oc1+3'd1; oc2<=oc2+3'd1; oc3<=oc3+3'd1;
            oc4<=oc4+3'd1; oc5<=oc5+3'd1; oc6<=oc6+3'd1; oc7<=oc7+3'd1;
        end
    end
end

wire signed [17:0] oval =
      ({18{rowoh[0]}} & sr0[oc0])
    | ({18{rowoh[1]}} & sr1[oc1])
    | ({18{rowoh[2]}} & sr2[oc2])
    | ({18{rowoh[3]}} & sr3[oc3])
    | ({18{rowoh[4]}} & sr4[oc4])
    | ({18{rowoh[5]}} & sr5[oc5])
    | ({18{rowoh[6]}} & sr6[oc6])
    | ({18{rowoh[7]}} & sr7[oc7]);

assign outport_valid_o = out_active;
assign outport_data_o  = {{14{oval[17]}}, oval};
assign outport_idx_o   = {k[2:0], k[5:3]};

endmodule
