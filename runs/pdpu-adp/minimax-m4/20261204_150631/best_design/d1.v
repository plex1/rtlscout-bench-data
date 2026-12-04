// Pipelined 16-lane posit(8,2) dot-product-accumulate, posit(16,2) accumulator.
// 5 register stages, reset-less.  Bit-exact with pdpu_dot16 combinational ref.
//
// Structure (5 flops -> 6 logic regions):
//   R0: decode 32x posit(8,2) + acc, exponent add        -> r1
//   R1: 4x4 mantissa multiply + max-exponent tree        -> r2
//   R2: exponent diff, clamp, align shift, sign-xor, popcount -> r3
//   R3: carry-save accumulate + final add                -> r4
//   R4: abs, LZC, normalize, exponent adjust             -> r5
//   R5: posit encode + round                              -> result_o

module csa3 #(parameter int unsigned W = 20) (
    input  logic [W-1:0] a, b, c,
    output logic [W-1:0] s,
    output logic [W-1:0] co
);
    assign s  = a ^ b ^ c;
    assign co = {((a[W-2:0] & b[W-2:0]) | (a[W-2:0] & c[W-2:0]) | (b[W-2:0] & c[W-2:0])), 1'b0};
endmodule

// 20-bit Sklansky parallel-prefix adder
module sklansky20 (
    input  logic [19:0] a, b,
    output logic [19:0] s
);
    logic [19:0] g, p, x;
    assign g = a & b;
    assign x = a ^ b;
    assign p = x;

    logic [19:0] g1, p1, g2, p2, g3, p3, g4, p4, g5, p5;
    genvar i;
    generate
        for (i=0;i<20;i++) begin : l1
            if (i % 2 == 1) begin : b
                assign g1[i] = g[i] | (p[i] & g[i-1]);
                assign p1[i] = p[i] & p[i-1];
            end else begin : w
                assign g1[i] = g[i]; assign p1[i] = p[i];
            end
        end
        for (i=0;i<20;i++) begin : l2
            if (i % 4 >= 2) begin : b
                assign g2[i] = g1[i] | (p1[i] & g1[(i/4)*4+1]);
                assign p2[i] = p1[i] & p1[(i/4)*4+1];
            end else begin : w
                assign g2[i] = g1[i]; assign p2[i] = p1[i];
            end
        end
        for (i=0;i<20;i++) begin : l3
            if (i % 8 >= 4) begin : b
                assign g3[i] = g2[i] | (p2[i] & g2[(i/8)*8+3]);
                assign p3[i] = p2[i] & p2[(i/8)*8+3];
            end else begin : w
                assign g3[i] = g2[i]; assign p3[i] = p2[i];
            end
        end
        for (i=0;i<20;i++) begin : l4
            if (i % 16 >= 8) begin : b
                assign g4[i] = g3[i] | (p3[i] & g3[(i/16)*16+7]);
                assign p4[i] = p3[i] & p3[(i/16)*16+7];
            end else begin : w
                assign g4[i] = g3[i]; assign p4[i] = p3[i];
            end
        end
        for (i=0;i<20;i++) begin : l5
            if (i >= 16) begin : b
                assign g5[i] = g4[i] | (p4[i] & g4[15]);
                assign p5[i] = p4[i] & p4[15];
            end else begin : w
                assign g5[i] = g4[i]; assign p5[i] = p4[i];
            end
        end
    endgenerate
    assign s = x ^ {g5[18:0], 1'b0};
endmodule

module pdpu_top_pipelined #(
    parameter int unsigned N = 16,
    parameter int unsigned n_i = 8,
    parameter int unsigned es_i = 2,
    parameter int unsigned n_o = 16,
    parameter int unsigned es_o = 2,
    parameter int unsigned ALIGN_WIDTH = 14
)(
    input  logic clk,
    input  logic [N*n_i-1:0] operands_a,
    input  logic [N*n_i-1:0] operands_b,
    input  logic [n_o-1:0]   acc,
    output logic [n_o-1:0]   result_o
);

    // ---------------- posit(8,2) decode ----------------
    // returns {sign, rg_exp[5:0], mant[3:0]}  (mant = {implicit, 3 frac})
    function automatic [10:0] dec8(input logic [7:0] x);
        logic s;
        logic [6:0] v, w, sh;
        logic [2:0] r;
        logic [5:0] k;
        begin
            s = x[7];
            v = s ? (7'd0 - x[6:0]) : x[6:0];
            w = v ^ {7{v[6]}};
            if      (w[6]) r = 3'd0;
            else if (w[5]) r = 3'd1;
            else if (w[4]) r = 3'd2;
            else if (w[3]) r = 3'd3;
            else if (w[2]) r = 3'd4;
            else if (w[1]) r = 3'd5;
            else if (w[0]) r = 3'd6;
            else           r = 3'd7;
            sh = v << ({1'b0,r} + 4'd1);
            if (v[6]) k = {1'b0,r,2'b00} - 6'd4 + {4'b0000,sh[6:5]};
            else      k = 6'd0 - {1'b0,r,2'b00} + {4'b0000,sh[6:5]};
            dec8 = {s, k, |x[6:0], sh[4:2]};
        end
    endfunction

    // ---------------- posit(16,2) decode ----------------
    // returns {sign, rg_exp[6:0], mant[11:0]} (mant = {implicit, 11 frac})
    function automatic [19:0] dec16(input logic [15:0] x);
        logic s;
        logic [14:0] v, w, sh;
        logic [3:0] r;
        logic [6:0] k;
        begin
            s = x[15];
            v = s ? (15'd0 - x[14:0]) : x[14:0];
            w = v ^ {15{v[14]}};
            if      (w[14]) r = 4'd0;
            else if (w[13]) r = 4'd1;
            else if (w[12]) r = 4'd2;
            else if (w[11]) r = 4'd3;
            else if (w[10]) r = 4'd4;
            else if (w[9])  r = 4'd5;
            else if (w[8])  r = 4'd6;
            else if (w[7])  r = 4'd7;
            else if (w[6])  r = 4'd8;
            else if (w[5])  r = 4'd9;
            else if (w[4])  r = 4'd10;
            else if (w[3])  r = 4'd11;
            else if (w[2])  r = 4'd12;
            else if (w[1])  r = 4'd13;
            else if (w[0])  r = 4'd14;
            else            r = 4'd15;
            sh = v << ({1'b0,r} + 5'd1);
            if (v[14]) k = {1'b0,r,2'b00} - 7'd4 + {5'b00000,sh[14:13]};
            else       k = 7'd0 - {1'b0,r,2'b00} + {5'b00000,sh[14:13]};
            dec16 = {s, k, |x[14:0], sh[12:2]};
        end
    endfunction

    function automatic logic gt7(input logic [6:0] a, input logic [6:0] b);
        logic [6:0] au, bu, g, p;
        logic g10,p10,g32,p32,g54,p54,g2a,p2a,g2b,p2b;
        begin
            au = {~a[6], a[5:0]};
            bu = {~b[6], b[5:0]};
            g  = au & ~bu;
            p  = ~(au ^ bu);
            g10 = g[1] | (p[1] & g[0]);   p10 = p[1] & p[0];
            g32 = g[3] | (p[3] & g[2]);   p32 = p[3] & p[2];
            g54 = g[5] | (p[5] & g[4]);   p54 = p[5] & p[4];
            g2a = g32  | (p32 & g10);     p2a = p32 & p10;
            g2b = g[6] | (p[6] & g54);    p2b = p[6] & p54;
            gt7 = g2b | (p2b & g2a);
        end
    endfunction

    // max2 with the SAME tie-break as the reference comparator (a>b ? a : b)
    function automatic [6:0] max2(input logic [6:0] a, input logic [6:0] b);
        max2 = gt7(a,b) ? a : b;
    endfunction

    function automatic [6:0] max3(input logic [6:0] a, input logic [6:0] b, input logic [6:0] c);
        logic ab, ac, bc;
        begin
            ab = gt7(a,b); ac = gt7(a,c); bc = gt7(b,c);
            max3 = (ab & ac) ? a : (bc ? b : c);
        end
    endfunction

    genvar gi;

    // =====================================================================
    // Region 0 : decode + exponent add
    // =====================================================================
    logic [N*11-1:0] da, db;
    logic [19:0]     dacc;
    logic [N*7-1:0]  esum;

    generate
        for (gi=0; gi<N; gi++) begin : g_dec
            assign da[gi*11 +: 11] = dec8(operands_a[gi*8 +: 8]);
            assign db[gi*11 +: 11] = dec8(operands_b[gi*8 +: 8]);
            assign esum[gi*7 +: 7] = $signed(da[gi*11+4 +: 6]) + $signed(db[gi*11+4 +: 6]);
        end
    endgenerate
    assign dacc = dec16(acc);

    // ---------------- pipe1 ----------------
    // lane word: {s, esum[6:0], ma[3:0], mb[3:0]} = 16 bits
    logic [N*16-1:0] r1;
    logic [19:0]     r1_acc;
    always_ff @(posedge clk) begin
        for (int i=0; i<N; i++) begin
            r1[i*16 +: 16] <= {da[i*11+10]^db[i*11+10], esum[i*7 +: 7], da[i*11 +: 4], db[i*11 +: 4]};
        end
        r1_acc <= dacc;
    end

    // =====================================================================
    // Region 1 : multiply + max exponent
    // =====================================================================
    logic [N*8-1:0]   prod;
    logic [17*7-1:0]  ev;
    logic [6*7-1:0]   ml1;
    logic [2*7-1:0]   ml2;
    logic [6:0]       emax;

    generate
        for (gi=0; gi<N; gi++) begin : g_mul
            assign prod[gi*8 +: 8] = {4'b0000, r1[gi*16+4 +: 4]} * {4'b0000, r1[gi*16 +: 4]};
            assign ev[gi*7 +: 7]   = r1[gi*16+8 +: 7];
        end
    endgenerate
    assign ev[16*7 +: 7] = r1_acc[18:12];
    generate
        for (gi=0; gi<5; gi++) begin : g_m1
            assign ml1[gi*7 +: 7] = max3(ev[gi*21 +: 7], ev[gi*21+7 +: 7], ev[gi*21+14 +: 7]);
        end
    endgenerate
    assign ml1[5*7 +: 7] = max2(ev[15*7 +: 7], ev[16*7 +: 7]);
    assign ml2[0*7 +: 7] = max3(ml1[0 +: 7], ml1[7 +: 7], ml1[14 +: 7]);
    assign ml2[1*7 +: 7] = max3(ml1[21 +: 7], ml1[28 +: 7], ml1[35 +: 7]);
    assign emax          = max2(ml2[0 +: 7], ml2[7 +: 7]);

    // ---------------- pipe2 ----------------
    logic [N*8-1:0]  r2_prod;
    logic [17*7-1:0] r2_ev;
    logic [6:0]      r2_max;
    logic [19:0]     r2_acc;
    logic [16:0]     r2_sgn;
    always_ff @(posedge clk) begin
        r2_prod <= prod;
        r2_ev   <= ev;
        r2_max  <= emax;
        r2_acc  <= r1_acc;
        for (int i=0; i<N; i++) r2_sgn[i] <= r1[i*16+15];
        r2_sgn[16] <= r1_acc[19];
    end

    // =====================================================================
    // Region 2 : diff / clamp / align shift / conditional complement
    // =====================================================================
    logic [17*14-1:0] xsh;   // shifted, sign-complemented

    generate
        for (gi=0; gi<17; gi++) begin : g_al
            logic [6:0]  df;
            logic [3:0]  sa;
            logic [13:0] pv;
            logic [13:0] sv;
            if (gi < N) begin : g_pr
                assign pv = {r2_prod[gi*8 +: 8], 6'b000000};
            end else begin : g_ac
                assign pv = {1'b0, r2_acc[11:0], 1'b0};
            end
            assign df = r2_max - r2_ev[gi*7 +: 7];
            assign sa = (|df[6:4]) ? 4'b1111 : df[3:0];
            assign sv = pv >> sa;
            assign xsh[gi*14 +: 14] = sv ^ {14{r2_sgn[gi]}};
        end
    endgenerate

    // popcount of the 17 sign bits (returns 0..17)
    logic [17:0] p0;
    logic [14:0] p1;
    logic [11:0] p2;
    logic [9:0]  p3;
    logic [4:0]  pcnt;
    assign p0 = r2_sgn;
    generate
        for (gi=0; gi<4; gi++) begin : g_p1
            assign p1[gi*3 +: 3] = {2'b00,p0[gi*4]} + {2'b00,p0[gi*4+1]} + {2'b00,p0[gi*4+2]} + {2'b00,p0[gi*4+3]};
        end
    endgenerate
    assign p1[12 +: 3] = {2'b00,p0[16]};
    assign p2[0  +: 4] = {1'b0,p1[0 +: 3]} + {1'b0,p1[3 +: 3]};
    assign p2[4  +: 4] = {1'b0,p1[6 +: 3]} + {1'b0,p1[9 +: 3]};
    assign p2[8  +: 4] = {1'b0,p1[12 +: 3]};
    assign p3[0  +: 5] = {1'b0,p2[0 +: 4]} + {1'b0,p2[4 +: 4]};
    assign p3[5  +: 5] = {1'b0,p2[8 +: 4]};
    assign pcnt       = p3[0 +: 5] + p3[5 +: 5];

    // ---------------- pipe3 ----------------
    logic [17*14-1:0] r3_x;
    logic [16:0]     r3_sg;
    logic [4:0]       r3_pc;
    logic [6:0]       r3_max;
    always_ff @(posedge clk) begin
        r3_x   <= xsh;
        r3_sg  <= r2_sgn;
        r3_pc  <= pcnt;
        r3_max <= r2_max;
    end

    // =====================================================================
    // Region 3 : carry-save accumulate + final add
    // =====================================================================
    logic [18*20-1:0] op;
    generate
        for (gi=0; gi<17; gi++) begin : g_op
            assign op[gi*20 +: 20] = {{6{r3_sg[gi]}}, r3_x[gi*14 +: 14]};
        end
    endgenerate
    assign op[17*20 +: 20] = {15'd0, r3_pc};

    logic [12*20-1:0] c1;
    logic [8*20-1:0]  c2;
    logic [6*20-1:0]  c3;
    logic [4*20-1:0]  c4;
    logic [3*20-1:0]  c5;
    logic [2*20-1:0]  c6;
    generate
        for (gi=0; gi<6; gi++) begin : g_c1
            csa3 #(20) u (.a(op[gi*60 +: 20]), .b(op[gi*60+20 +: 20]), .c(op[gi*60+40 +: 20]),
                        .s(c1[gi*40 +: 20]), .co(c1[gi*40+20 +: 20]));
        end
        for (gi=0; gi<4; gi++) begin : g_c2
            csa3 #(20) u (.a(c1[gi*60 +: 20]), .b(c1[gi*60+20 +: 20]), .c(c1[gi*60+40 +: 20]),
                        .s(c2[gi*40 +: 20]), .co(c2[gi*40+20 +: 20]));
        end
        for (gi=0; gi<2; gi++) begin : g_c3
            csa3 #(20) u (.a(c2[gi*60 +: 20]), .b(c2[gi*60+20 +: 20]), .c(c2[gi*60+40 +: 20]),
                        .s(c3[gi*40 +: 20]), .co(c3[gi*40+20 +: 20]));
        end
        for (gi=0; gi<2; gi++) begin : g_c4
            csa3 #(20) u (.a(c3[gi*60 +: 20]), .b(c3[gi*60+20 +: 20]), .c(c3[gi*60+40 +: 20]),
                        .s(c4[gi*40 +: 20]), .co(c4[gi*40+20 +: 20]));
        end
    endgenerate
    assign c3[4*20 +: 20] = c2[6*20 +: 20];
    assign c3[5*20 +: 20] = c2[7*20 +: 20];
    csa3 #(20) u_c5 (.a(c4[0 +: 20]), .b(c4[20 +: 20]), .c(c4[40 +: 20]),
                     .s(c5[0 +: 20]), .co(c5[20 +: 20]));
    assign c5[40 +: 20] = c4[60 +: 20];
    csa3 #(20) u_c6 (.a(c5[0 +: 20]), .b(c5[20 +: 20]), .c(c5[40 +: 20]),
                     .s(c6[0 +: 20]), .co(c6[20 +: 20]));

    logic [19:0] sumres;
    sklansky20 u_add (.a(c6[0 +: 20]), .b(c6[20 +: 20]), .s(sumres));

    // ---------------- pipe4 ----------------
    logic [19:0] r4_sum;
    logic [6:0]  r4_max;
    always_ff @(posedge clk) begin
        r4_sum <= sumres;
        r4_max <= r3_max;
    end

    // =====================================================================
    // Region 4 : abs / LZC / normalize / exponent adjust
    // =====================================================================
    logic        fsign;
    logic [18:0] sum_c;
    logic [4:0]  cnt;
    logic        zfl;
    logic [18:0] sum_n;
    logic [6:0]  fexp;
    logic [13:0] fmant;

    assign fsign = r4_sum[19];
    assign sum_c = fsign ? (19'd0 - r4_sum[18:0]) : r4_sum[18:0];

    always_comb begin
        zfl = 1'b1;
        cnt = 5'd18;
        for (int i=0; i<19; i++) begin
            if (sum_c[i]) begin
                zfl = 1'b0;
                cnt = 18 - i;
            end
        end
    end

    assign sum_n = sum_c << cnt;
    assign fexp  = zfl ? 7'd0 : (r4_max + 7'd6 - {2'b00,cnt});
    assign fmant = {sum_n[18:6], |sum_n[5:0]};

    // ---------------- pipe5 ----------------
    logic        r5_s;
    logic [6:0]  r5_e;
    logic [13:0] r5_m;
    always_ff @(posedge clk) begin
        r5_s <= fsign;
        r5_e <= fexp;
        r5_m <= fmant;
    end

    // =====================================================================
    // Region 5 : posit(16,2) encode + round
    // =====================================================================
    logic        sk;
    logic [4:0]  rk, rbits, dd;
    logic [29:0] tt;
    logic [45:0] ww;
    logic [14:0] vbr, body;
    logic        rnd;

    assign sk    = r5_e[6];
    assign rk    = r5_e[6:2];
    assign rbits = sk ? (~rk + 5'd2) : (rk + 5'd2);
    assign dd    = (rbits >= 5'd16) ? 5'd0 : (5'd16 - rbits);
    assign tt    = {(sk ? 15'h0001 : 15'h7FFE), r5_e[1:0], r5_m[12:0]};
    assign ww    = {16'd0, tt} << dd;
    assign vbr   = ww[30:16];
    assign rnd   = ww[15] & (|ww[14:0] | vbr[0]);
    assign body  = (vbr ^ {15{r5_s}}) + (rnd ^ r5_s);

    assign result_o = r5_m[13] ? {r5_s, body} : 16'h0000;

endmodule
