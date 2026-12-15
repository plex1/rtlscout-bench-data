// ===========================================================================
// Optimized 5-stage pipelined posit(8,2) dot-product-accumulate unit  (v4)
//   Balanced segmentation of the 6 combinational segments:
//     seg1 in->p1  : posit decode + exponent add + 4x4 mantissa multiply
//     seg2 p1->p2  : exponent max tree, levels 1..3   (17 -> 9 -> 5 -> 3)
//     seg3 p2->p3  : exponent max tree, levels 4..5   (3 -> 2 -> 1)
//                    + exponent difference / saturate
//     seg4 p3->p4  : align barrel shift + sign fold + popcount + 3 CSA levels
//     seg5 p4->p5  : 3 CSA levels + carry-propagate add + abs + leading zeros
//     seg6 p5->out : normalize + exp adjust + truncate + posit(16,2) encode
// ===========================================================================

// ---------------------------------------------------------------------------
// log-depth trailing-zero counter on 32 bits
// ---------------------------------------------------------------------------
module lzc32 (
  input  logic [31:0] in,
  output logic [4:0]  cnt,
  output logic        empty
);
  logic [15:0] h1, i1;
  logic [7:0]  h2; logic [15:0] i2;
  logic [3:0]  h3; logic [11:0] i3;
  logic [1:0]  h4; logic [7:0]  i4;
  logic        h5; logic [4:0]  i5;
  genvar g;
  generate
    for (g = 0; g < 16; g = g + 1) begin : L1
      assign h1[g] = in[2*g] | in[2*g+1];
      assign i1[g] = ~in[2*g];
    end
    for (g = 0; g < 8; g = g + 1) begin : L2
      assign h2[g] = h1[2*g] | h1[2*g+1];
      assign i2[2*g +: 2] = h1[2*g] ? {1'b0, i1[2*g]} : {1'b1, i1[2*g+1]};
    end
    for (g = 0; g < 4; g = g + 1) begin : L3
      assign h3[g] = h2[2*g] | h2[2*g+1];
      assign i3[3*g +: 3] = h2[2*g] ? {1'b0, i2[4*g +: 2]}
                                    : {1'b1, i2[4*g+2 +: 2]};
    end
    for (g = 0; g < 2; g = g + 1) begin : L4
      assign h4[g] = h3[2*g] | h3[2*g+1];
      assign i4[4*g +: 4] = h3[2*g] ? {1'b0, i3[6*g +: 3]}
                                    : {1'b1, i3[6*g+3 +: 3]};
    end
  endgenerate
  assign h5    = h4[0] | h4[1];
  assign i5    = h4[0] ? {1'b0, i4[3:0]} : {1'b1, i4[7:4]};
  assign cnt   = i5;
  assign empty = ~h5;
endmodule

// ---------------------------------------------------------------------------
// posit decoder
// ---------------------------------------------------------------------------
module posit_dec #(
  parameter int unsigned n  = 8,
  parameter int unsigned es = 2,
  parameter int unsigned nd = 3,
  parameter int unsigned EW = 5,
  parameter int unsigned MW = 3
)(
  input  logic [n-1:0] op,
  output logic         sign,
  output logic [EW:0]  rg_exp,
  output logic [MW:0]  mant
);
  localparam int unsigned VW = n - 1;
  localparam int unsigned RW = EW + 1;
  logic [VW-1:0]  v, lz_in, op_no_rg;
  logic [31:0]    rv;
  logic [4:0]     lz32;
  logic           empty, regS;
  logic [nd-1:0]  runlength, regime_bits;
  logic [nd:0]    regime_k;
  logic [es:0]    exp;
  logic [RW-1:0]  rk_ext, exp_ext;

  assign sign  = op[n-1];
  assign v     = sign ? (~op[n-2:0] + {{(VW-1){1'b0}}, 1'b1}) : op[n-2:0];
  assign regS  = v[VW-1];
  assign lz_in = regS ? ~v : v;

  always_comb begin
    rv = 32'd0;
    for (int i = 0; i < VW; i++) rv[i] = lz_in[VW-1-i];
  end
  lzc32 u_lzc (.in(rv), .cnt(lz32), .empty(empty));

  assign runlength   = empty ? VW[nd-1:0] : lz32[nd-1:0];
  assign regime_bits = empty ? VW[nd-1:0] : (lz32[nd-1:0] + 1'b1);
  assign regime_k    = regS ? {1'b0, (runlength - 1'b1)}
                            : {1'b1, ((~runlength) + 1'b1)};
  assign op_no_rg    = v << regime_bits;
  assign exp         = op_no_rg[VW-1 -: es];
  assign rk_ext      = {{(RW-(nd+1)){regime_k[nd]}}, regime_k};
  assign exp_ext     = {{(RW-(es+1)){1'b0}}, exp};
  assign rg_exp      = (rk_ext << es) | exp_ext;
  assign mant        = {|op[n-2:0], op_no_rg[VW-1-es : 2]};
endmodule

// ---------------------------------------------------------------------------
// posit(16,2) encoder with fused round + conditional negate
// ---------------------------------------------------------------------------
module posit_enc16 (
  input  logic        sign_i,
  input  logic [6:0]  rg_exp_i,
  input  logic [13:0] mant_i,
  output logic [15:0] result_o
);
  logic [4:0]  regime_k, regime_bits, sh, lsh;
  logic        sign_k, round_bit, sticky_bit, round_val, cin;
  logic [14:0] regime, vbr, a_sel, vres;
  logic [29:0] f;
  logic [30:0] w;

  assign regime_k    = rg_exp_i[6:2];
  assign sign_k      = rg_exp_i[6];
  assign regime      = sign_k ? 15'h0001 : 15'h7FFE;
  assign regime_bits = sign_k ? ((~regime_k) + 5'd2) : (regime_k + 5'd2);
  assign f           = {regime, rg_exp_i[1:0], mant_i[12:0]};
  assign sh          = (regime_bits >= 5'd16) ? 5'd16 : regime_bits;
  assign lsh         = 5'd16 - sh;
  assign w           = {1'b0, f} << lsh;
  assign vbr         = w[30:16];
  assign round_bit   = w[15];
  assign sticky_bit  = |w[14:0];
  assign round_val   = round_bit & (sticky_bit | vbr[0]);
  assign a_sel       = sign_i ? ~vbr : vbr;
  assign cin         = sign_i ? ~round_val : round_val;
  assign vres        = a_sel + {14'b0, cin};
  assign result_o    = mant_i[13] ? {sign_i, vres} : 16'd0;
endmodule

// ---------------------------------------------------------------------------
// one 3:2 carry-save reduction level
// ---------------------------------------------------------------------------
module csa_step #(
  parameter int N = 18,
  parameter int W = 20,
  parameter int M = N - N/3
)(
  input  logic [N*W-1:0] ops,
  output logic [M*W-1:0] ops_o
);
  localparam int G = N / 3;
  localparam int R = N - 3*G;
  genvar g, j;
  generate
    for (g = 0; g < G; g = g + 1) begin : gg
      assign ops_o[(2*g+0)*W +: W] =
          ops[(3*g+0)*W +: W] ^ ops[(3*g+1)*W +: W] ^ ops[(3*g+2)*W +: W];
      assign ops_o[(2*g+1)*W +: W] =
          ((ops[(3*g+0)*W +: W] & ops[(3*g+1)*W +: W])
         | (ops[(3*g+0)*W +: W] & ops[(3*g+2)*W +: W])
         | (ops[(3*g+1)*W +: W] & ops[(3*g+2)*W +: W])) << 1;
    end
    for (j = 0; j < R; j = j + 1) begin : gr
      assign ops_o[(2*G+j)*W +: W] = ops[(3*G+j)*W +: W];
    end
  endgenerate
endmodule

// ===========================================================================
// top level
// ===========================================================================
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
    input  logic [n_o-1:0]  acc,
    output logic [n_o-1:0]  result_o
);
  localparam int EW_I = 5, MW_I = 3;
  localparam int EW_O = 6, MW_O = 11;
  localparam int IW   = 7;
  localparam int MULW = 8;
  localparam int AW   = ALIGN_WIDTH;
  localparam int SHW  = 4;
  localparam int CW   = 5;
  localparam int SW   = AW + CW;    // 19
  localparam int NACC = N + 1;      // 17
  localparam int SUMW = SW + 1;     // 20
  localparam int NOP  = NACC + 1;   // 18 operands into CSA

  // ============== seg1 : decode / exp-add / mantissa multiply =============
  logic [N-1:0]   sa, sb;
  logic [N*6-1:0] ea, eb;
  logic [N*4-1:0] ma, mb;
  logic           sign_acc;
  logic [6:0]     eacc;
  logic [11:0]    macc;

  genvar i;
  generate
    for (i = 0; i < N; i = i + 1) begin : g_dec
      posit_dec #(.n(n_i), .es(es_i), .nd(3), .EW(EW_I), .MW(MW_I)) ua (
        .op(operands_a[i*n_i +: n_i]), .sign(sa[i]),
        .rg_exp(ea[i*6 +: 6]), .mant(ma[i*4 +: 4]));
      posit_dec #(.n(n_i), .es(es_i), .nd(3), .EW(EW_I), .MW(MW_I)) ub (
        .op(operands_b[i*n_i +: n_i]), .sign(sb[i]),
        .rg_exp(eb[i*6 +: 6]), .mant(mb[i*4 +: 4]));
    end
  endgenerate

  posit_dec #(.n(n_o), .es(es_o), .nd(4), .EW(EW_O), .MW(MW_O)) uacc (
    .op(acc), .sign(sign_acc), .rg_exp(eacc), .mant(macc));

  logic [NACC-1:0]    signs_c;
  logic [NACC*IW-1:0] exp_items_c;
  logic [N*MULW-1:0]  prod_c;
  logic [AW-1:0]      prod_acc_c;

  assign signs_c = {sign_acc, sa ^ sb};
  generate
    for (i = 0; i < N; i = i + 1) begin : g_s0
      assign exp_items_c[i*IW +: IW] = $signed(ea[i*6 +: 6]) + $signed(eb[i*6 +: 6]);
      assign prod_c[i*MULW +: MULW]  = ma[i*4 +: 4] * mb[i*4 +: 4];
    end
  endgenerate
  assign exp_items_c[N*IW +: IW] = eacc;
  assign prod_acc_c              = {1'b0, macc, 1'b0};

  // ---- pipe1 ----
  logic [NACC-1:0]    p1_signs;
  logic [NACC*IW-1:0] p1_exp;
  logic [N*MULW-1:0]  p1_prod;
  logic [AW-1:0]      p1_prod_acc;
  always_ff @(posedge clk) begin
    p1_signs    <= signs_c;
    p1_exp      <= exp_items_c;
    p1_prod     <= prod_c;
    p1_prod_acc <= prod_acc_c;
  end

  // ===== seg2 : exponent max tree levels 1..3  (17 -> 9 -> 5 -> 3) ========
  logic [NACC*IW-1:0] t0, t1, t2, t3;
  generate
    for (i = 0; i < NACC; i = i + 1) begin : g_xf
      assign t0[i*IW +: IW] = p1_exp[i*IW +: IW] ^ 7'h40;
    end
    for (i = 0; i < 8; i = i + 1) begin : g_m1
      assign t1[i*IW +: IW] = (t0[(2*i)*IW +: IW] > t0[(2*i+1)*IW +: IW])
                            ? t0[(2*i)*IW +: IW] : t0[(2*i+1)*IW +: IW];
    end
    assign t1[8*IW +: IW] = t0[16*IW +: IW];
    for (i = 0; i < 4; i = i + 1) begin : g_m2
      assign t2[i*IW +: IW] = (t1[(2*i)*IW +: IW] > t1[(2*i+1)*IW +: IW])
                            ? t1[(2*i)*IW +: IW] : t1[(2*i+1)*IW +: IW];
    end
    assign t2[4*IW +: IW] = t1[8*IW +: IW];
    for (i = 0; i < 2; i = i + 1) begin : g_m3
      assign t3[i*IW +: IW] = (t2[(2*i)*IW +: IW] > t2[(2*i+1)*IW +: IW])
                            ? t2[(2*i)*IW +: IW] : t2[(2*i+1)*IW +: IW];
    end
    assign t3[2*IW +: IW] = t2[4*IW +: IW];
  endgenerate

  // ---- pipe2 ----
  logic [NACC-1:0]    p2_signs;
  logic [NACC*IW-1:0] p2_exp;
  logic [3*IW-1:0]    p2_max3;
  logic [N*MULW-1:0]  p2_prod;
  logic [AW-1:0]      p2_prod_acc;
  always_ff @(posedge clk) begin
    p2_signs    <= p1_signs;
    p2_exp      <= p1_exp;
    p2_max3     <= t3[3*IW-1:0];
    p2_prod     <= p1_prod;
    p2_prod_acc <= p1_prod_acc;
  end

  // ===== seg3 : max tree levels 4..5 + exponent difference ================
  logic [2*IW-1:0] t4;
  assign t4[0*IW +: IW] = (p2_max3[0*IW +: IW] > p2_max3[1*IW +: IW])
                        ? p2_max3[0*IW +: IW] : p2_max3[1*IW +: IW];
  assign t4[1*IW +: IW] = p2_max3[2*IW +: IW];

  logic [IW-1:0] exp_max_c;
  assign exp_max_c = ((t4[0*IW +: IW] > t4[1*IW +: IW])
                    ? t4[0*IW +: IW] : t4[1*IW +: IW]) ^ 7'h40;

  logic [NACC*SHW-1:0] shamt_c;
  generate
    for (i = 0; i < NACC; i = i + 1) begin : g_diff
      logic [IW-1:0] d;
      assign d = exp_max_c - p2_exp[i*IW +: IW];
      assign shamt_c[i*SHW +: SHW] = (|d[6:4]) ? 4'd14 : d[3:0];
    end
  endgenerate

  // ---- pipe3 ----
  logic [NACC-1:0]     p3_signs;
  logic [NACC*SHW-1:0] p3_shamt;
  logic [IW-1:0]       p3_exp_max;
  logic [N*MULW-1:0]   p3_prod;
  logic [AW-1:0]       p3_prod_acc;
  always_ff @(posedge clk) begin
    p3_signs    <= p2_signs;
    p3_shamt    <= shamt_c;
    p3_exp_max  <= exp_max_c;
    p3_prod     <= p2_prod;
    p3_prod_acc <= p2_prod_acc;
  end

  // ===== seg4 : align + sign fold + popcount + 3 CSA levels ===============
  logic [NACC*AW-1:0] aligned_c;
  generate
    for (i = 0; i < N; i = i + 1) begin : g_al
      assign aligned_c[i*AW +: AW] = {p3_prod[i*MULW +: MULW], 6'b0}
                                     >> p3_shamt[i*SHW +: SHW];
    end
  endgenerate
  assign aligned_c[N*AW +: AW] = p3_prod_acc >> p3_shamt[N*SHW +: SHW];

  logic [1:0] pc0, pc1, pc2, pc3, pc4, pc5, pc6, pc7;
  logic [2:0] pcA, pcB, pcC;
  logic [3:0] pcD;
  logic [4:0] ssum_c;
  assign pc0 = p3_signs[0]  + p3_signs[1];
  assign pc1 = p3_signs[2]  + p3_signs[3];
  assign pc2 = p3_signs[4]  + p3_signs[5];
  assign pc3 = p3_signs[6]  + p3_signs[7];
  assign pc4 = p3_signs[8]  + p3_signs[9];
  assign pc5 = p3_signs[10] + p3_signs[11];
  assign pc6 = p3_signs[12] + p3_signs[13];
  assign pc7 = p3_signs[14] + p3_signs[15];
  assign pcA = pc0 + pc1 + pc2;
  assign pcB = pc3 + pc4 + pc5;
  assign pcC = pc6 + pc7 + {2'b0, p3_signs[16]};
  assign pcD = pcA + pcB;
  assign ssum_c = pcD + pcC;

  logic [NOP*SUMW-1:0] ops_c;
  generate
    for (i = 0; i < NACC; i = i + 1) begin : g_fold
      assign ops_c[i*SUMW +: SUMW] =
          {{(SUMW-AW){p3_signs[i]}}, aligned_c[i*AW +: AW] ^ {AW{p3_signs[i]}}};
    end
  endgenerate
  assign ops_c[NACC*SUMW +: SUMW] = {{(SUMW-5){1'b0}}, ssum_c};

  logic [12*SUMW-1:0] cs1;
  logic [8*SUMW-1:0]  cs2;
  logic [6*SUMW-1:0]  cs3;
  csa_step #(.N(18), .W(SUMW)) u_cs1 (.ops(ops_c), .ops_o(cs1));
  csa_step #(.N(12), .W(SUMW)) u_cs2 (.ops(cs1),   .ops_o(cs2));
  csa_step #(.N(8),  .W(SUMW)) u_cs3 (.ops(cs2),   .ops_o(cs3));

  // ---- pipe4 ----
  logic [6*SUMW-1:0] p4_ops;
  logic [IW-1:0]     p4_exp_max;
  always_ff @(posedge clk) begin
    p4_ops     <= cs3;
    p4_exp_max <= p3_exp_max;
  end

  // ===== seg5 : 3 CSA levels + CPA + abs + lzc + normalize + truncate =====
  logic [4*SUMW-1:0] cs4;
  logic [3*SUMW-1:0] cs5;
  logic [2*SUMW-1:0] cs6;
  csa_step #(.N(6), .W(SUMW)) u_cs4 (.ops(p4_ops), .ops_o(cs4));
  csa_step #(.N(4), .W(SUMW)) u_cs5 (.ops(cs4),    .ops_o(cs5));
  csa_step #(.N(3), .W(SUMW)) u_cs6 (.ops(cs5),    .ops_o(cs6));
  logic [SUMW-1:0] sum_result_c;
  assign sum_result_c = cs6[0 +: SUMW] + cs6[SUMW +: SUMW];

  logic            final_sign_c;
  logic [SW-1:0]   sum_c, sum_norm;
  logic [31:0]     rv2;
  logic [4:0]      nlz_c;
  logic            nempty_c;
  logic [6:0]      eadj, final_rg_exp;
  logic [13:0]     final_mant;

  assign final_sign_c = sum_result_c[SUMW-1];
  assign sum_c        = final_sign_c ? ((~sum_result_c) + 20'd1)
                                     : sum_result_c[SW-1:0];

  always_comb begin
    rv2 = 32'd0;
    for (int j = 0; j < SW; j++) rv2[j] = sum_c[SW-1-j];
  end
  lzc32 u_lzc2 (.in(rv2), .cnt(nlz_c), .empty(nempty_c));

  assign sum_norm     = sum_c << nlz_c;
  assign eadj         = nempty_c ? 7'd0 : (7'd6 - {2'b0, nlz_c});
  assign final_rg_exp = p4_exp_max + eadj;
  assign final_mant   = {sum_norm[18:6], |sum_norm[5:0]};

  // ---- pipe5 ----
  logic        p5_sign;
  logic [6:0]  p5_rg_exp;
  logic [13:0] p5_mant;
  always_ff @(posedge clk) begin
    p5_sign   <= final_sign_c;
    p5_rg_exp <= final_rg_exp;
    p5_mant   <= final_mant;
  end

  // ===== seg6 : posit(16,2) encode ========================================
  posit_enc16 u_enc (
    .sign_i(p5_sign), .rg_exp_i(p5_rg_exp), .mant_i(p5_mant),
    .result_o(result_o));

endmodule
