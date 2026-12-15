// ===========================================================================
// Optimized 5-stage pipelined posit(8,2) dot-product-accumulate unit
//   * posit decode / encode  (n=8,es=2 inputs ; n=16,es=2 acc & result)
//   * comparator tree replaced by unsigned max of (x ^ 7'h40)
//   * 17 x 20-bit two's-complement negators folded into XOR + carry-in
//   * pipeline re-balanced (mult in stage0->1, exp-max+diff in stage1->2)
// ===========================================================================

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
  localparam int unsigned RW = EW + 1;          // rg_exp width
  logic [VW-1:0] v, lz_in, op_no_rg;
  logic [nd-1:0] lz, runlength, regime_bits;
  logic          empty, regS;
  logic [nd:0]   regime_k;
  logic [es:0]   exp;
  logic [RW-1:0] rk_ext, exp_ext;

  assign sign  = op[n-1];
  assign v     = sign ? (~op[n-2:0] + {{(VW-1){1'b0}}, 1'b1}) : op[n-2:0];
  assign regS  = v[VW-1];
  assign lz_in = regS ? ~v : v;

  always_comb begin
    lz    = VW - 1;
    empty = 1'b1;
    for (int i = 0; i < VW; i++) begin
      if (lz_in[VW-1-i] && empty) begin
        lz    = i;
        empty = 1'b0;
      end
    end
  end

  assign runlength   = empty ? VW : lz;
  assign regime_bits = empty ? VW : (lz + 1'b1);
  assign regime_k    = regS ? {1'b0, (runlength - 1'b1)}
                            : {1'b1, ((~runlength) + 1'b1)};
  assign op_no_rg    = v << regime_bits;
  assign exp         = op_no_rg[VW-1 -: es];
  // replicate reference: (regime_k << es) | exp, evaluated at rg_exp width
  assign rk_ext      = {{(RW-(nd+1)){regime_k[nd]}}, regime_k};
  assign exp_ext     = {{(RW-(es+1)){1'b0}}, exp};
  assign rg_exp      = (rk_ext << es) | exp_ext;
  assign mant        = {|op[n-2:0], op_no_rg[VW-1-es : 2]};
endmodule

// ---------------------------------------------------------------------------
// posit(16,2) encoder
// ---------------------------------------------------------------------------
module posit_enc16 (
  input  logic        sign_i,
  input  logic [6:0]  rg_exp_i,
  input  logic [13:0] mant_i,
  output logic [15:0] result_o
);
  logic [4:0]  regime_k, regime_bits, sh, lsh;
  logic        sign_k;
  logic [14:0] regime;
  logic [29:0] f;
  logic [30:0] w;
  logic [14:0] vbr, vround;
  logic        round_bit, sticky_bit, round_val;
  logic [15:0] normal_result;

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
  assign vround      = vbr + {14'b0, round_val};
  assign normal_result = sign_i ? {1'b1, (~vround) + 15'd1} : {1'b0, vround};
  assign result_o      = mant_i[13] ? normal_result : 16'd0;
endmodule

// ---------------------------------------------------------------------------
// carry-save reduction of N operands of W bits -> sum + carry (mod 2^W)
// ---------------------------------------------------------------------------
module csa_red #(
  parameter int N = 19,
  parameter int W = 20
)(
  input  logic [N*W-1:0] ops,
  output logic [W-1:0]   sum_o,
  output logic [W-1:0]   carry_o
);
  generate
    if (N == 2) begin : g2
      assign sum_o   = ops[0   +: W];
      assign carry_o = ops[W   +: W];
    end
    else if (N == 3) begin : g3
      assign sum_o   = ops[0 +: W] ^ ops[W +: W] ^ ops[2*W +: W];
      assign carry_o = ((ops[0 +: W] & ops[W +: W])
                      | (ops[0 +: W] & ops[2*W +: W])
                      | (ops[W +: W] & ops[2*W +: W])) << 1;
    end
    else begin : gn
      localparam int G  = N / 3;
      localparam int R  = N - 3*G;
      localparam int N2 = 2*G + R;
      logic [N2*W-1:0] ops2;
      genvar g, g2;
      for (g = 0; g < G; g = g + 1) begin : gg
        assign ops2[(2*g+0)*W +: W] = ops[(3*g+0)*W +: W] ^ ops[(3*g+1)*W +: W] ^ ops[(3*g+2)*W +: W];
        assign ops2[(2*g+1)*W +: W] = ((ops[(3*g+0)*W +: W] & ops[(3*g+1)*W +: W])
                                     | (ops[(3*g+0)*W +: W] & ops[(3*g+2)*W +: W])
                                     | (ops[(3*g+1)*W +: W] & ops[(3*g+2)*W +: W])) << 1;
      end
      for (g2 = 0; g2 < R; g2 = g2 + 1) begin : gr
        assign ops2[(2*G+g2)*W +: W] = ops[(3*G+g2)*W +: W];
      end
      csa_red #(.N(N2), .W(W)) u_sub (
        .ops(ops2), .sum_o(sum_o), .carry_o(carry_o)
      );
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
  localparam int EW_I = 5;
  localparam int MW_I = 3;
  localparam int EW_O = 6;
  localparam int MW_O = 11;
  localparam int IW   = 7;                 // exponent item width
  localparam int MW   = 4;                 // input mantissa width (incl. implicit)
  localparam int MWO  = 12;                // acc mantissa width (incl. implicit)
  localparam int MULW = 8;                 // 4x4 product width
  localparam int AW   = ALIGN_WIDTH;       // 14
  localparam int SHW  = 4;                 // clog2(AW+1)
  localparam int CW   = 5;                 // clog2(N+1)
  localparam int SW   = AW + CW;           // 19
  localparam int NACC = N + 1;             // 17 lanes
  localparam int SUMW = SW + 1;            // 20

  // =========================================================================
  // Stage 0 -> 1 : posit decode, exponent sum, mantissa multiply
  // =========================================================================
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

  logic [NACC-1:0]        signs_c;
  logic [NACC*IW-1:0]     exp_items_c;
  logic [N*MULW-1:0]      prod_c;
  logic [AW-1:0]          prod_acc_c;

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

  // =========================================================================
  // Stage 1 -> 2 : exponent max tree, difference, saturation
  // =========================================================================
  // max tree over the "comparator" order == unsigned max of (item ^ 7'h40)
  logic [NACC*IW-1:0] t0, t1, t2, t3, t4;
  generate
    for (i = 0; i < NACC; i = i + 1) begin : g_xf
      assign t0[i*IW +: IW] = p1_exp[i*IW +: IW] ^ 7'h40;
    end
    // 17 -> 9
    for (i = 0; i < 8; i = i + 1) begin : g_m1
      assign t1[i*IW +: IW] = (t0[(2*i)*IW +: IW] > t0[(2*i+1)*IW +: IW])
                            ? t0[(2*i)*IW +: IW] : t0[(2*i+1)*IW +: IW];
    end
    assign t1[8*IW +: IW] = t0[16*IW +: IW];
    // 9 -> 5
    for (i = 0; i < 4; i = i + 1) begin : g_m2
      assign t2[i*IW +: IW] = (t1[(2*i)*IW +: IW] > t1[(2*i+1)*IW +: IW])
                            ? t1[(2*i)*IW +: IW] : t1[(2*i+1)*IW +: IW];
    end
    assign t2[4*IW +: IW] = t1[8*IW +: IW];
    // 5 -> 3
    for (i = 0; i < 2; i = i + 1) begin : g_m3
      assign t3[i*IW +: IW] = (t2[(2*i)*IW +: IW] > t2[(2*i+1)*IW +: IW])
                            ? t2[(2*i)*IW +: IW] : t2[(2*i+1)*IW +: IW];
    end
    assign t3[2*IW +: IW] = t2[4*IW +: IW];
    // 3 -> 2
    assign t4[0*IW +: IW] = (t3[0*IW +: IW] > t3[1*IW +: IW]) ? t3[0*IW +: IW] : t3[1*IW +: IW];
    assign t4[1*IW +: IW] = t3[2*IW +: IW];
  endgenerate

  logic [IW-1:0] exp_max_c;
  assign exp_max_c = ((t4[0*IW +: IW] > t4[1*IW +: IW]) ? t4[0*IW +: IW] : t4[1*IW +: IW]) ^ 7'h40;

  logic [NACC*SHW-1:0] shamt_c;
  generate
    for (i = 0; i < NACC; i = i + 1) begin : g_diff
      logic [IW-1:0] d;
      assign d = exp_max_c - p1_exp[i*IW +: IW];
      assign shamt_c[i*SHW +: SHW] = (|d[6:4]) ? 4'd14 : d[3:0];
    end
  endgenerate

  // ---- pipe2 ----
  logic [NACC-1:0]     p2_signs;
  logic [NACC*SHW-1:0] p2_shamt;
  logic [N*MULW-1:0]   p2_prod;
  logic [AW-1:0]       p2_prod_acc;
  logic [IW-1:0]       p2_exp_max;

  always_ff @(posedge clk) begin
    p2_signs    <= p1_signs;
    p2_shamt    <= shamt_c;
    p2_prod     <= p1_prod;
    p2_prod_acc <= p1_prod_acc;
    p2_exp_max  <= exp_max_c;
  end

  // =========================================================================
  // Stage 2 -> 3 : mantissa alignment
  // =========================================================================
  logic [NACC*AW-1:0] aligned_c;
  generate
    for (i = 0; i < N; i = i + 1) begin : g_al
      assign aligned_c[i*AW +: AW] = {p2_prod[i*MULW +: MULW], 6'b0}
                                     >> p2_shamt[i*SHW +: SHW];
    end
  endgenerate
  assign aligned_c[N*AW +: AW] = p2_prod_acc >> p2_shamt[N*SHW +: SHW];

  // ---- pipe3 ----
  logic [NACC-1:0]    p3_signs;
  logic [NACC*AW-1:0] p3_al;
  logic [IW-1:0]      p3_exp_max;

  always_ff @(posedge clk) begin
    p3_signs   <= p2_signs;
    p3_al      <= aligned_c;
    p3_exp_max <= p2_exp_max;
  end

  // =========================================================================
  // Stage 3 -> 4 : sign folding + carry-save accumulation
  // =========================================================================
  // mantissa_comp[y] = sign ? (2^SUMW - al) : al
  // sum = sum(al ^ {AW{sign}}) + S - (S << AW)   (mod 2^SUMW),  S = popcount(sign)
  logic [NACC*SUMW-1:0] ops_c;
  logic [4:0]           ssum;
  logic [SUMW-1:0]      csa_s, csa_c, sum_result_c;

  generate
    for (i = 0; i < NACC; i = i + 1) begin : g_fold
      assign ops_c[i*SUMW +: SUMW] =
          {{(SUMW-AW){p3_signs[i]}}, p3_al[i*AW +: AW] ^ {AW{p3_signs[i]}}};
    end
  endgenerate

  // popcount of 17 sign bits (balanced)
  logic [1:0] pc0, pc1, pc2, pc3, pc4, pc5, pc6, pc7, pc8;
  logic [2:0] pcA, pcB, pcC;
  logic [3:0] pcD;
  assign pc0 = p3_signs[0]  + p3_signs[1];
  assign pc1 = p3_signs[2]  + p3_signs[3];
  assign pc2 = p3_signs[4]  + p3_signs[5];
  assign pc3 = p3_signs[6]  + p3_signs[7];
  assign pc4 = p3_signs[8]  + p3_signs[9];
  assign pc5 = p3_signs[10] + p3_signs[11];
  assign pc6 = p3_signs[12] + p3_signs[13];
  assign pc7 = p3_signs[14] + p3_signs[15];
  assign pc8 = {1'b0, p3_signs[16]};
  assign pcA = pc0 + pc1 + pc2;
  assign pcB = pc3 + pc4 + pc5;
  assign pcC = pc6 + pc7 + pc8;
  assign pcD = pcA + pcB;
  assign ssum = pcD + pcC;

  logic [(NACC+1)*SUMW-1:0] all_ops;
  assign all_ops[0 +: NACC*SUMW]        = ops_c;
  assign all_ops[NACC*SUMW +: SUMW]     = {{(SUMW-5){1'b0}}, ssum};

  csa_red #(.N(NACC+1), .W(SUMW)) u_csa (
    .ops(all_ops), .sum_o(csa_s), .carry_o(csa_c));

  assign sum_result_c = csa_s + csa_c;

  // ---- pipe4 ----
  logic [SUMW-1:0] p4_sum;
  logic [IW-1:0]   p4_exp_max;

  always_ff @(posedge clk) begin
    p4_sum     <= sum_result_c;
    p4_exp_max <= p3_exp_max;
  end

  // =========================================================================
  // Stage 4 -> 5 : absolute value, normalization, exponent adjust, truncate
  // =========================================================================
  logic            final_sign;
  logic [SW-1:0]   sum_c;
  logic [4:0]      nlz;
  logic            nempty;
  logic [6:0]      eadj, final_rg_exp;
  logic [SW-1:0]   sum_norm;
  logic [13:0]     final_mant;

  assign final_sign = p4_sum[SUMW-1];
  assign sum_c      = final_sign ? ((~p4_sum + 20'd1)) : p4_sum[SW-1:0];

  always_comb begin
    nlz    = SW - 1;
    nempty = 1'b1;
    for (int j = 0; j < SW; j = j + 1) begin
      if (sum_c[SW-1-j] && nempty) begin
        nlz    = j;
        nempty = 1'b0;
      end
    end
  end

  assign eadj         = nempty ? 7'd0 : (7'd6 - {2'b0, nlz});
  assign sum_norm     = sum_c << nlz;
  assign final_rg_exp = p4_exp_max + eadj;
  assign final_mant   = {sum_norm[18:6], |sum_norm[5:0]};

  // ---- pipe5 ----
  logic        p5_sign;
  logic [6:0]  p5_rg_exp;
  logic [13:0] p5_mant;

  always_ff @(posedge clk) begin
    p5_sign   <= final_sign;
    p5_rg_exp <= final_rg_exp;
    p5_mant   <= final_mant;
  end

  // =========================================================================
  // Stage 5 -> out : posit encode
  // =========================================================================
  posit_enc16 u_enc (
    .sign_i(p5_sign), .rg_exp_i(p5_rg_exp), .mant_i(p5_mant), .result_o(result_o));

endmodule
