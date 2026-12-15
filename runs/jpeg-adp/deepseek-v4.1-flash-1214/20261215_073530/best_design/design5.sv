`timescale 1ns/1ps
//-----------------------------------------------------------------------------
// jpeg_idct_2d : optimized 2-D IDCT, bit-exact vs. ultraembedded core_jpeg
//   row pass (x, OUT_SHIFT=11) -> shift-register transpose -> col pass (y, 15)
//-----------------------------------------------------------------------------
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

//=============================================================================
// Row pass
//=============================================================================
wire               x_valid;
wire        [5:0]  x_k;
wire signed [19:0] x_val;

idct_pass #(.DW(16), .AW(18), .PW(29), .OW(32), .SHIFT(11), .OWW(20)) u_x
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.in_valid_i(inport_valid_i)
    ,.in_idx_i(inport_idx_i)
    ,.d0_i(inport_data0_i)
    ,.d1_i(inport_data1_i)
    ,.d2_i(inport_data2_i)
    ,.d3_i(inport_data3_i)
    ,.out_valid_o(x_valid)
    ,.out_k_o(x_k)
    ,.out_val_o(x_val)
);

//=============================================================================
// Transpose : two 8x8x20 shift-register banks
//=============================================================================
reg [19:0] bank0 [0:7][0:7];
reg [19:0] bank1 [0:7][0:7];

reg        blk_ready0, blk_ready1;
reg        wr_blk, rd_blk;
reg        rd_active;
reg [5:0]  rd_cnt;

wire [2:0] wr_row  = x_k[5:3];
wire       wr_done = x_valid && (x_k == 6'd63);

wire wr_b0 = x_valid && !wr_blk;
wire wr_b1 = x_valid &&  wr_blk;

wire rd_shift = rd_active && (rd_cnt[2:0] == 3'd7) && (rd_cnt != 6'd63);
wire sh_b0 = rd_shift && !rd_blk;
wire sh_b1 = rd_shift &&  rd_blk;

genvar gr, gc;
generate
for (gr = 0; gr < 8; gr = gr + 1) begin : g_row
    wire w0 = wr_b0 && (wr_row == gr[2:0]);
    wire w1 = wr_b1 && (wr_row == gr[2:0]);
    wire e0 = w0 | sh_b0;
    wire e1 = w1 | sh_b1;
    for (gc = 0; gc < 8; gc = gc + 1) begin : g_col
        if (gc == 7) begin : g_last
            always @(posedge clk) begin
                if (e0) bank0[gr][7] <= w0 ? x_val : 20'sd0;
                if (e1) bank1[gr][7] <= w1 ? x_val : 20'sd0;
            end
        end else begin : g_mid
            always @(posedge clk) begin
                if (e0) bank0[gr][gc] <= bank0[gr][gc+1];
                if (e1) bank1[gr][gc] <= bank1[gr][gc+1];
            end
        end
    end
end
endgenerate

// ---- block handshake / read FSM ----
reg        blk_ready0_n, blk_ready1_n, wr_blk_n;
reg        rd_active_n, rd_blk_n;
reg [5:0]  rd_cnt_n;

always @ *
begin
    blk_ready0_n = blk_ready0;
    blk_ready1_n = blk_ready1;
    wr_blk_n     = wr_blk;
    rd_active_n  = rd_active;
    rd_blk_n     = rd_blk;
    rd_cnt_n     = rd_cnt;

    if (wr_done) begin
        if (!wr_blk) blk_ready0_n = 1'b1; else blk_ready1_n = 1'b1;
        wr_blk_n = ~wr_blk;
    end

    if (rd_active) begin
        if (rd_cnt == 6'd63) begin
            rd_active_n = 1'b0;
            if (!rd_blk) blk_ready0_n = 1'b0; else blk_ready1_n = 1'b0;
            rd_blk_n = ~rd_blk;
        end else
            rd_cnt_n = rd_cnt + 6'd1;
    end else begin
        if (rd_blk ? blk_ready1_n : blk_ready0_n) begin
            rd_active_n = 1'b1;
            rd_cnt_n    = 6'd0;
        end
    end
end

always @(posedge clk)
if (rst) begin
    blk_ready0 <= 1'b0; blk_ready1 <= 1'b0;
    wr_blk     <= 1'b0; rd_blk      <= 1'b0;
    rd_active  <= 1'b0; rd_cnt      <= 6'd0;
end else if (img_start_i) begin
    blk_ready0 <= 1'b0; blk_ready1 <= 1'b0;
    wr_blk     <= 1'b0; rd_blk      <= 1'b0;
    rd_active  <= 1'b0; rd_cnt      <= 6'd0;
end else begin
    blk_ready0 <= blk_ready0_n;
    blk_ready1 <= blk_ready1_n;
    wr_blk     <= wr_blk_n;
    rd_blk     <= rd_blk_n;
    rd_active  <= rd_active_n;
    rd_cnt     <= rd_cnt_n;
end

// ---- column registers : loaded at handoff and at each shift ----
reg signed [19:0] col_r [0:7];

wire handoff   = rd_active_n && !rd_active;
wire wr_rdbank = wr_done && (wr_blk == rd_blk);

integer ci;
always @(posedge clk)
if (rst) begin
    for (ci = 0; ci < 8; ci = ci + 1) col_r[ci] <= 20'sd0;
end else if (handoff) begin
    for (ci = 0; ci < 8; ci = ci + 1)
        col_r[ci] <= (wr_rdbank && (ci == 7))
                     ? (rd_blk ? bank1[7][1] : bank0[7][1])
                     : (rd_blk ? bank1[ci][0] : bank0[ci][0]);
end else if (rd_shift) begin
    for (ci = 0; ci < 8; ci = ci + 1)
        col_r[ci] <= rd_blk ? bank1[ci][1] : bank0[ci][1];
end

wire [2:0] y_beat = rd_cnt[2:0];
wire       y_even = (y_beat == 3'd0) | (y_beat == 3'd2) |
                    (y_beat == 3'd5) | (y_beat == 3'd7);

wire signed [19:0] y_d0 = y_even ? col_r[0] : col_r[1];
wire signed [19:0] y_d1 = y_even ? col_r[2] : col_r[3];
wire signed [19:0] y_d2 = y_even ? col_r[4] : col_r[5];
wire signed [19:0] y_d3 = y_even ? col_r[6] : col_r[7];

//=============================================================================
// Column pass
//=============================================================================
wire        [5:0]  y_k;
wire signed [17:0] y_val;

idct_pass #(.DW(20), .AW(21), .PW(32), .OW(32), .SHIFT(15), .OWW(18)) u_y
(
     .clk(clk)
    ,.rst(rst)
    ,.img_start_i(img_start_i)
    ,.in_valid_i(rd_active)
    ,.in_idx_i(y_beat)
    ,.d0_i(y_d0)
    ,.d1_i(y_d1)
    ,.d2_i(y_d2)
    ,.d3_i(y_d3)
    ,.out_valid_o(outport_valid_o)
    ,.out_k_o(y_k)
    ,.out_val_o(y_val)
);

assign outport_data_o = {{14{y_val[17]}}, y_val};
assign outport_idx_o  = {y_k[2:0], y_k[5:3]};

endmodule

//=============================================================================
// 3:2 compressor
//=============================================================================
module csa3 #(parameter W = 32)
(
     input  [W-1:0] a
    ,input  [W-1:0] b
    ,input  [W-1:0] c
    ,output [W-1:0] s
    ,output [W-1:0] co
);
assign s  = a ^ b ^ c;
assign co = ((a & b) | (a & c) | (b & c)) << 1;
endmodule

//=============================================================================
// constant x signed multiply -> carry-save pair
//=============================================================================
module csa_mul #(parameter AW = 21, parameter PW = 32)
(
     input  signed [AW-1:0] a
    ,input  [12:0]          b
    ,output [PW-1:0]        s_o
    ,output [PW-1:0]        c_o
);
wire [PW-1:0] ae = {{(PW-AW){a[AW-1]}}, a};

wire [PW-1:0] pp [0:12];
genvar i;
generate
for (i = 0; i < 13; i = i + 1) begin : g_pp
    assign pp[i] = {PW{b[i]}} & (ae << i);
end
endgenerate

wire [PW-1:0] l1s [0:3];
wire [PW-1:0] l1c [0:3];
generate
for (i = 0; i < 4; i = i + 1) begin : g_l1
    csa3 #(.W(PW)) u (.a(pp[3*i]), .b(pp[3*i+1]), .c(pp[3*i+2]),
                      .s(l1s[i]), .co(l1c[i]));
end
endgenerate

wire [PW-1:0] l2s [0:2];
wire [PW-1:0] l2c [0:2];
csa3 #(.W(PW)) u_l2a (.a(l1s[0]), .b(l1c[0]), .c(l1s[1]), .s(l2s[0]), .co(l2c[0]));
csa3 #(.W(PW)) u_l2b (.a(l1c[1]), .b(l1s[2]), .c(l1c[2]), .s(l2s[1]), .co(l2c[1]));
csa3 #(.W(PW)) u_l2c (.a(l1s[3]), .b(l1c[3]), .c(pp[12]), .s(l2s[2]), .co(l2c[2]));

wire [PW-1:0] l3s [0:1];
wire [PW-1:0] l3c [0:1];
csa3 #(.W(PW)) u_l3a (.a(l2s[0]), .b(l2c[0]), .c(l2s[1]), .s(l3s[0]), .co(l3c[0]));
csa3 #(.W(PW)) u_l3b (.a(l2c[1]), .b(l2s[2]), .c(l2c[2]), .s(l3s[1]), .co(l3c[1]));

wire [PW-1:0] l4s, l4c;
csa3 #(.W(PW)) u_l4 (.a(l3s[0]), .b(l3c[0]), .c(l3s[1]), .s(l4s), .co(l4c));

csa3 #(.W(PW)) u_l5 (.a(l4s), .b(l4c), .c(l3c[1]), .s(s_o), .co(c_o));
endmodule

//=============================================================================
// 1-D pass core
//=============================================================================
module idct_pass #(
     parameter DW    = 16,
     parameter AW    = 18,
     parameter PW    = 29,
     parameter OW    = 32,
     parameter SHIFT = 11,
     parameter OWW   = 20
)(
     input                    clk
    ,input                    rst
    ,input                    img_start_i
    ,input                    in_valid_i
    ,input  [2:0]             in_idx_i
    ,input  signed [DW-1:0]   d0_i
    ,input  signed [DW-1:0]   d1_i
    ,input  signed [DW-1:0]   d2_i
    ,input  signed [DW-1:0]   d3_i
    ,output                   out_valid_o
    ,output [5:0]             out_k_o
    ,output signed [OWW-1:0]  out_val_o
);

localparam [12:0] C1 = 13'd4017;
localparam [12:0] C2 = 13'd3784;
localparam [12:0] C3 = 13'd3406;
localparam [12:0] C4 = 13'd2896;
localparam [12:0] C5 = 13'd2276;
localparam [12:0] C6 = 13'd1567;
localparam [12:0] C7 = 13'd799;

wire signed [AW-1:0] b0 = d0_i;
wire signed [AW-1:0] b1 = d1_i;
wire signed [AW-1:0] b2 = d2_i;
wire signed [AW-1:0] b3 = d3_i;

// ---------------- stage 0 : operand capture ----------------
reg signed [AW-1:0] i0;
reg signed [AW-1:0] ma0, ma1, ma2, ma3, ma4;
reg        [12:0]   mb0, mb1, mb2, mb3, mb4;

always @(posedge clk)
if (rst) begin
    i0  <= 0;
    ma0 <= 0; ma1 <= 0; ma2 <= 0; ma3 <= 0; ma4 <= 0;
    mb0 <= 0; mb1 <= 0; mb2 <= 0; mb3 <= 0; mb4 <= 0;
end else begin
    case (in_idx_i)
    3'd0: begin
        i0  <= b0 + b2;
        ma0 <= b1; mb0 <= C2;
        ma1 <= b3; mb1 <= C6;
    end
    3'd1: begin
        ma0 <= b0; mb0 <= C1;
        ma1 <= b3; mb1 <= C7;
        ma2 <= b2; mb2 <= C5;
        ma3 <= b1; mb3 <= C3;
        ma4 <= i0; mb4 <= C4;
    end
    3'd2: begin
        i0 <= b0 - b2;
    end
    3'd3, 3'd4: begin
        ma0 <= b0; mb0 <= C7;
        ma1 <= b3; mb1 <= C1;
        ma2 <= b2; mb2 <= C3;
        ma3 <= b1; mb3 <= C5;
    end
    3'd5: begin
        ma0 <= b1; mb0 <= C6;
        ma1 <= b3; mb1 <= C2;
        ma4 <= i0; mb4 <= C4;
    end
    default: ;
    endcase
end

// ---------------- stage 1 : carry-save multiply ----------------
wire [PW-1:0] ms0, mc0, ms1, mc1, ms2, mc2, ms3, mc3, ms4, mc4;

csa_mul #(.AW(AW), .PW(PW)) u_m0 (.a(ma0), .b(mb0), .s_o(ms0), .c_o(mc0));
csa_mul #(.AW(AW), .PW(PW)) u_m1 (.a(ma1), .b(mb1), .s_o(ms1), .c_o(mc1));
csa_mul #(.AW(AW), .PW(PW)) u_m2 (.a(ma2), .b(mb2), .s_o(ms2), .c_o(mc2));
csa_mul #(.AW(AW), .PW(PW)) u_m3 (.a(ma3), .b(mb3), .s_o(ms3), .c_o(mc3));
csa_mul #(.AW(AW), .PW(PW)) u_m4 (.a(ma4), .b(mb4), .s_o(ms4), .c_o(mc4));

reg [PW-1:0] mq_s0, mq_c0, mq_s1, mq_c1, mq_s2, mq_c2, mq_s3, mq_c3, mq_s4, mq_c4;
reg signed [PW-1:0] m0, m1, m2, m3, m4;

always @(posedge clk)
if (rst) begin
    mq_s0<=0; mq_c0<=0; mq_s1<=0; mq_c1<=0; mq_s2<=0; mq_c2<=0;
    mq_s3<=0; mq_c3<=0; mq_s4<=0; mq_c4<=0;
    m0<=0; m1<=0; m2<=0; m3<=0; m4<=0;
end else begin
    mq_s0 <= ms0; mq_c0 <= mc0;
    mq_s1 <= ms1; mq_c1 <= mc1;
    mq_s2 <= ms2; mq_c2 <= mc2;
    mq_s3 <= ms3; mq_c3 <= mc3;
    mq_s4 <= ms4; mq_c4 <= mc4;
    m0 <= $signed(mq_s0) + $signed(mq_c0);
    m1 <= $signed(mq_s1) + $signed(mq_c1);
    m2 <= $signed(mq_s2) + $signed(mq_c2);
    m3 <= $signed(mq_s3) + $signed(mq_c3);
    m4 <= $signed(mq_s4) + $signed(mq_c4);
end

// ---------------- valid / index pipeline ----------------
reg       v0, v1, v2, v3;
reg [2:0] x0, x1, x2, x3;

always @(posedge clk)
if (rst) begin
    v0<=1'b0; v1<=1'b0; v2<=1'b0; v3<=1'b0;
    x0<=3'd0; x1<=3'd0; x2<=3'd0; x3<=3'd0;
end else begin
    v0 <= in_valid_i; x0 <= in_idx_i;
    v1 <= v0;         x1 <= x0;
    v2 <= v1;         x2 <= x1;
    v3 <= v2;         x3 <= x2;
end

// ---------------- stage 3 : butterfly ----------------
reg signed [OW-1:0] o_s5, o_s6, o_s7;
reg signed [OW-1:0] o_t0, o_t1, o_t2, o_t3, o_t4, o_t7;

wire signed [OW-1:0] mw0 = m0;
wire signed [OW-1:0] mw1 = m1;
wire signed [OW-1:0] mw2 = m2;
wire signed [OW-1:0] mw3 = m3;
wire signed [OW-1:0] mw4 = m4;

wire signed [OW-1:0] p1 = o_s7 + o_s5;
wire signed [OW-1:0] p2 = o_s6 + o_t0;
wire signed [OW-1:0] p3 = o_s7 + o_t0;
wire signed [OW-1:0] p4 = o_s6 + o_s5;
wire signed [OW-1:0] d65_c = p1 - p2;
wire signed [OW-1:0] d56_c = p3 - p4;

reg signed [OW-1:0] d65, d56;

function automatic [63:0] csa181(input signed [31:0] x);
    reg [31:0] t1, t2, t3, t4, t5;
    reg [31:0] s1, c1, s2, c2, s3, c3;
    begin
        t1 = x <<< 7;
        t2 = x <<< 5;
        t3 = x <<< 4;
        t4 = x <<< 2;
        t5 = x;
        s1 = t1 ^ t2 ^ t3;
        c1 = ((t1 & t2) | (t1 & t3) | (t2 & t3)) << 1;
        s2 = s1 ^ c1 ^ t4;
        c2 = ((s1 & c1) | (s1 & t4) | (c1 & t4)) << 1;
        s3 = s2 ^ c2 ^ t5;
        c3 = ((s2 & c2) | (s2 & t5) | (c2 & t5)) << 1;
        csa181 = {s3, c3};
    end
endfunction

reg  [31:0] s3_65, c3_65, s3_56, c3_56;
reg  signed [31:0] p65, p56;

wire signed [31:0] d65_e = d65;
wire signed [31:0] d56_e = d56;

always @(posedge clk)
if (rst) begin
    o_s5 <= 0; o_s6 <= 0; o_s7 <= 0;
    o_t0 <= 0; o_t1 <= 0; o_t2 <= 0; o_t3 <= 0;
    o_t4 <= 0; o_t7 <= 0;
    d65 <= 0; d56 <= 0;
    s3_65 <= 0; c3_65 <= 0; s3_56 <= 0; c3_56 <= 0;
    p65 <= 0; p56 <= 0;
end else begin
    case (x2)
    3'd0: begin
        o_t3 <= mw0 + mw1;
    end
    3'd1: begin
        o_s7 <= mw0 + mw1;
        o_s6 <= mw2 + mw3;
        o_t0 <= mw4;
    end
    3'd2: begin
        o_t0 <= o_t0 + o_t3;
        o_t3 <= o_t0 - o_t3;
        o_t7 <= o_s6 + o_s7;
    end
    3'd3: begin
        o_t4 <= (mw0 - mw1) + (mw2 - mw3);
    end
    3'd4: begin
        o_t0 <= mw0 - mw1;
        o_s5 <= mw2 - mw3;
    end
    3'd5: begin
        o_t3 <= mw0 - mw1;
        o_t4 <= mw4;
        d65  <= d65_c;
        d56  <= d56_c;
    end
    3'd6: begin
        o_t1 <= o_t4 + o_t3;
        o_t2 <= o_t4 - o_t3;
        {s3_65, c3_65} <= csa181(d65_e);
        {s3_56, c3_56} <= csa181(d56_e);
    end
    default: begin
        p65 <= s3_65 + c3_65;
        p56 <= s3_56 + c3_56;
    end
    endcase
end

// ---------------- stage 4 : output capture ----------------
reg signed [OWW-1:0] bout [0:7];
reg signed [OWW-1:0] bout_tmp;

wire signed [31:0] q65 = p65 >>> 8;
wire signed [31:0] q56 = p56 >>> 8;
wire               i65 = p65[31] & (|p65[7:0]);
wire               i56 = p56[31] & (|p56[7:0]);

wire signed [31:0] r_s5 = q65 + {31'd0, i65};
wire signed [31:0] r_s6 = q56 + {31'd0, i56};

wire signed [OW-1:0] sum0 = o_t0 + o_t7;
wire signed [OW-1:0] sum1 = o_t0 - o_t7;
wire signed [OW-1:0] sum2 = o_t3 + o_t4;
wire signed [OW-1:0] sum3 = o_t3 - o_t4;
wire signed [OW-1:0] sum4 = o_t2 + r_s5;
wire signed [OW-1:0] sum5 = o_t2 - r_s5;
wire signed [OW-1:0] sum6 = o_t1 + r_s6;
wire signed [OW-1:0] sum7 = o_t1 - r_s6;

always @(posedge clk)
if (rst) begin
    bout[0]<=0; bout[1]<=0; bout[2]<=0; bout[3]<=0;
    bout[4]<=0; bout[5]<=0; bout[6]<=0; bout[7]<=0;
    bout_tmp <= 0;
end else if (v3) begin
    if (x3 == 3'd3) begin
        bout[0]  <= sum0 >>> SHIFT;
        bout_tmp <= sum1 >>> SHIFT;
        bout[3]  <= sum2 >>> SHIFT;
        bout[4]  <= sum3 >>> SHIFT;
    end
    if (x3 == 3'd6)
        bout[7] <= bout_tmp;
    if (x3 == 3'd7) begin
        bout[2] <= sum4 >>> SHIFT;
        bout[5] <= sum5 >>> SHIFT;
        bout[1] <= sum6 >>> SHIFT;
        bout[6] <= sum7 >>> SHIFT;
    end
end

reg [7:0] valid_q;
reg [5:0] ptr_q;

always @(posedge clk)
if (rst) begin
    valid_q <= 8'b0;
    ptr_q   <= 6'd0;
end else if (img_start_i) begin
    valid_q <= 8'b0;
    ptr_q   <= 6'd0;
end else begin
    valid_q <= {valid_q[6:0], v3};
    if (valid_q[6])
        ptr_q <= ptr_q + 6'd1;
end

assign out_valid_o = valid_q[6];
assign out_k_o     = ptr_q;
assign out_val_o   = bout[ptr_q[2:0]];

endmodule
