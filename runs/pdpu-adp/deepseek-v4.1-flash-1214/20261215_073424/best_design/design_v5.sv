// PDPU dot-16, 5-stage pipelined -- optimized rewrite v5 (balanced stages).

// ---------------- leading zero counter (balanced tree) ----------------
module lzc_tree #(
  parameter int WIDTH = 8,
  parameter int CW    = 3
)(
  input  logic [WIDTH-1:0] in_i,
  output logic [CW-1:0]    cnt_o,
  output logic             empty_o
);
  generate
    if (WIDTH == 1) begin : g1
      assign cnt_o   = '0;
      assign empty_o = ~in_i[0];
    end else begin : gn
      localparam int HW = WIDTH/2;
      logic [CW-1:0] cnt_hi, cnt_lo;
      logic empty_hi, empty_lo;
      lzc_tree #(.WIDTH(HW), .CW(CW)) u_hi (.in_i(in_i[WIDTH-1:HW]), .cnt_o(cnt_hi), .empty_o(empty_hi));
      lzc_tree #(.WIDTH(HW), .CW(CW)) u_lo (.in_i(in_i[HW-1:0]),    .cnt_o(cnt_lo), .empty_o(empty_lo));
      assign empty_o = empty_hi & empty_lo;
      assign cnt_o   = empty_hi ? (cnt_lo + HW[CW-1:0]) : cnt_hi;
    end
  endgenerate
endmodule

module lzc #(
  parameter int WIDTH     = 8,
  parameter int CNT_WIDTH = $clog2(WIDTH)
)(
  input  logic [WIDTH-1:0]     in_i,
  output logic [CNT_WIDTH-1:0] cnt_o,
  output logic                 empty_o
);
  localparam int PW = 1 << CNT_WIDTH;
  logic [PW-1:0] v;
  assign v = {in_i, {(PW-WIDTH){1'b0}}};
  lzc_tree #(.WIDTH(PW), .CW(CNT_WIDTH)) u_tree (.in_i(v), .cnt_o(cnt_o), .empty_o(empty_o));
endmodule

// ---------------- posit decoder ----------------
module posit_dec #(
  parameter int unsigned n  = 8,
  parameter int unsigned es = 2,
  localparam int unsigned ND         = $clog2(n-1),
  localparam int unsigned EXP_WIDTH  = ND + es,
  localparam int unsigned MANT_WIDTH = n - es - 3
)(
  input  logic [n-1:0]               operand_i,
  output logic                       sign_o,
  output logic signed [EXP_WIDTH:0]  rg_exp_o,
  output logic [MANT_WIDTH:0]        mant_norm_o
);
  logic sign;
  logic [n-2:0] operand_value;
  logic regS;
  logic [n-2:0] lzc_operand;
  logic [ND-1:0] lzc_cnt;
  logic lzc_empty;
  logic [ND-1:0] runlength, regime_bits;
  logic signed [ND:0] regime_k;
  logic [n-2:0] op_no_rg;
  logic implicit_bit;

  assign sign          = operand_i[n-1];
  assign operand_value = sign ? (~operand_i[n-2:0] + 1'b1) : operand_i[n-2:0];
  assign regS          = operand_value[n-2];
  assign lzc_operand   = regS ? ~operand_value : operand_value;

  lzc #(.WIDTH(n-1), .CNT_WIDTH(ND)) u_lzc (
    .in_i(lzc_operand), .cnt_o(lzc_cnt), .empty_o(lzc_empty)
  );

  assign runlength   = lzc_empty ? (n-1) : lzc_cnt;
  assign regime_bits = lzc_empty ? (n-1) : (lzc_cnt + 1'b1);
  assign regime_k    = regS ? {1'b0, runlength - 1'b1} : {1'b1, ~runlength + 1'b1};

  assign op_no_rg = operand_value << regime_bits;

  assign implicit_bit = |operand_i[n-2:0];

  assign sign_o      = sign;
  assign rg_exp_o    = {regime_k[ND:0], op_no_rg[n-2 -: es]};
  assign mant_norm_o = {implicit_bit, op_no_rg[n-2-es:2]};
endmodule

// ---------------- max of 8 unsigned values (binary tree) ----------------
module max8 #(
  parameter int W = 7
)(
  input  logic [8*W-1:0] in_i,
  output logic [W-1:0]   max_o
);
  logic [4*W-1:0] l1;
  logic [2*W-1:0] l2;
  logic [W-1:0]   l3;
  generate
    for (genvar i = 0; i < 4; i++) begin : g1
      assign l1[i*W +: W] = (in_i[(2*i)*W +: W] > in_i[(2*i+1)*W +: W])
                          ? in_i[(2*i)*W +: W] : in_i[(2*i+1)*W +: W];
    end
    for (genvar i = 0; i < 2; i++) begin : g2
      assign l2[i*W +: W] = (l1[(2*i)*W +: W] > l1[(2*i+1)*W +: W])
                          ? l1[(2*i)*W +: W] : l1[(2*i+1)*W +: W];
    end
  endgenerate
  assign l3 = (l2[0 +: W] > l2[W +: W]) ? l2[0 +: W] : l2[W +: W];
  assign max_o = l3;
endmodule

// ---------------- one 3:2 carry-save level ----------------
module csa_lvl #(
  parameter int N = 18,
  parameter int W = 19
)(
  input  logic [N*W-1:0]         in_i,
  output logic [(N - N/3)*W-1:0] out_o
);
  localparam int G = N/3;
  localparam int R = N - 3*G;
  generate
    for (genvar i = 0; i < G; i++) begin : g
      logic [W-1:0] a, b, c;
      assign a = in_i[(3*i  )*W +: W];
      assign b = in_i[(3*i+1)*W +: W];
      assign c = in_i[(3*i+2)*W +: W];
      assign out_o[(2*i  )*W +: W] = a ^ b ^ c;
      assign out_o[(2*i+1)*W +: W] = ((a & b) | (a & c) | (b & c)) << 1;
    end
    for (genvar j = 0; j < R; j++) begin : r
      assign out_o[(2*G+j)*W +: W] = in_i[(3*G+j)*W +: W];
    end
  endgenerate
endmodule

// ---------------- top ----------------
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
  input  logic [n_o-1:0] acc,
  output logic [n_o-1:0] result_o
);
  localparam int EW_I  = $clog2(n_i-1) + es_i;   // 5
  localparam int MW_I  = n_i - es_i - 3;         // 3
  localparam int EW_O  = $clog2(n_o-1) + es_o;   // 6
  localparam int MW_O  = n_o - es_o - 3;         // 11
  localparam int EW    = (EW_I+1 > EW_O) ? (EW_I+1) : EW_O;  // 6
  localparam int EXPW  = EW + 1;                 // 7
  localparam int MW    = MW_I + 1;               // 4
  localparam int MWACC = MW_O + 1;               // 12
  localparam int MULW  = 2*MW;                   // 8
  localparam int CARRY_W = $clog2(N+1);          // 5
  localparam int SUM_W = ALIGN_WIDTH + CARRY_W;  // 19
  localparam int ACCW  = SUM_W;                  // 19
  localparam int SHW   = $clog2(ALIGN_WIDTH+1);  // 4
  localparam int NI    = N + 1;                  // 17 items
  localparam int MANT_W_ENC = MW_O + 2;          // 13

  // ============ S0: posit decode + exponent add ============
  logic [N-1:0]         d_sa, d_sb;
  logic signed [N*(EW_I+1)-1:0] d_ea, d_eb;
  logic [N*MW-1:0]      d_ma, d_mb;
  logic                 d_sacc;
  logic signed [EW_O:0] d_eacc;
  logic [MWACC-1:0]     d_macc;

  generate
    for (genvar i = 0; i < N; i++) begin : g_dec
      posit_dec #(.n(n_i), .es(es_i)) u_a (
        .operand_i(operands_a[i*n_i +: n_i]),
        .sign_o(d_sa[i]),
        .rg_exp_o(d_ea[i*(EW_I+1) +: (EW_I+1)]),
        .mant_norm_o(d_ma[i*MW +: MW])
      );
      posit_dec #(.n(n_i), .es(es_i)) u_b (
        .operand_i(operands_b[i*n_i +: n_i]),
        .sign_o(d_sb[i]),
        .rg_exp_o(d_eb[i*(EW_I+1) +: (EW_I+1)]),
        .mant_norm_o(d_mb[i*MW +: MW])
      );
    end
  endgenerate

  posit_dec #(.n(n_o), .es(es_o)) u_acc (
    .operand_i(acc),
    .sign_o(d_sacc),
    .rg_exp_o(d_eacc),
    .mant_norm_o(d_macc)
  );

  logic [NI-1:0]      s0;
  logic [NI*EXPW-1:0] e0;
  assign s0[N] = d_sacc;
  assign e0[N*EXPW +: EXPW] = d_eacc;
  generate
    for (genvar i = 0; i < N; i++) begin : g_prep
      assign s0[i] = d_sa[i] ^ d_sb[i];
      assign e0[i*EXPW +: EXPW] = $signed(d_ea[i*(EW_I+1) +: (EW_I+1)])
                                + $signed(d_eb[i*(EW_I+1) +: (EW_I+1)]);
    end
  endgenerate

  // ============ pipe1 ============
  logic [NI-1:0]      p1_s;
  logic [NI*EXPW-1:0] p1_e;
  logic [N*MW-1:0]    p1_ma, p1_mb;
  logic [MWACC-1:0]   p1_macc;

  always_ff @(posedge clk) begin
    p1_s    <= s0;
    p1_e    <= e0;
    p1_ma   <= d_ma;
    p1_mb   <= d_mb;
    p1_macc <= d_macc;
  end

  // ============ S1: multiply + max tree levels 1..3 ============
  logic [N*MULW-1:0] prod;
  generate
    for (genvar i = 0; i < N; i++) begin : g_mul
      assign prod[i*MULW +: MULW] = p1_ma[i*MW +: MW] * p1_mb[i*MW +: MW];
    end
  endgenerate

  logic [NI*EXPW-1:0] uitems;
  generate
    for (genvar i = 0; i < NI; i++) begin : g_off
      assign uitems[i*EXPW +: EXPW] = {~p1_e[i*EXPW + EXPW-1], p1_e[i*EXPW +: EXPW-1]};
    end
  endgenerate
  logic [EXPW-1:0] maxp0, maxp1, maxp2;
  max8 #(.W(EXPW)) u_max0 (.in_i(uitems[0     +: 8*EXPW]), .max_o(maxp0));
  max8 #(.W(EXPW)) u_max1 (.in_i(uitems[8*EXPW +: 8*EXPW]), .max_o(maxp1));
  assign maxp2 = uitems[16*EXPW +: EXPW];

  // ============ pipe2 ============
  logic [NI-1:0]      p2_s;
  logic [NI*EXPW-1:0] p2_e;
  logic [3*EXPW-1:0]  p2_maxp;
  logic [N*MULW-1:0]  p2_prod;
  logic [MWACC-1:0]   p2_macc;

  always_ff @(posedge clk) begin
    p2_s    <= p1_s;
    p2_e    <= p1_e;
    p2_maxp <= {maxp2, maxp1, maxp0};
    p2_prod <= prod;
    p2_macc <= p1_macc;
  end

  // ============ S2: max tree levels 4..5 + exponent diff ============
  logic [EXPW-1:0] mp0, mp1, mp2, m01, umax, emax;
  assign mp0 = p2_maxp[0       +: EXPW];
  assign mp1 = p2_maxp[EXPW    +: EXPW];
  assign mp2 = p2_maxp[2*EXPW  +: EXPW];
  assign m01 = (mp0 > mp1) ? mp0 : mp1;
  assign umax = (m01 > mp2) ? m01 : mp2;
  assign emax = {~umax[EXPW-1], umax[EXPW-2:0]};

  // actual diff uses the signed max
  logic [NI*SHW-1:0] shamt;
  generate
    for (genvar i = 0; i < NI; i++) begin : g_sh
      logic signed [EXPW-1:0] e_i;
      logic [EXPW-1:0] diff;
      assign e_i  = p2_e[i*EXPW +: EXPW];
      assign diff = emax - p2_e[i*EXPW +: EXPW];
      assign shamt[i*SHW +: SHW] = (|diff[EXPW-1:SHW]) ? ALIGN_WIDTH[SHW-1:0] : diff[SHW-1:0];
    end
  endgenerate

  // ============ pipe3 ============
  logic [NI*SHW-1:0]  p3_sh;
  logic [N*MULW-1:0]  p3_prod;
  logic [MWACC-1:0]   p3_macc;
  logic [NI-1:0]      p3_s;
  logic [EXPW-1:0]    p3_max;

  always_ff @(posedge clk) begin
    p3_sh   <= shamt;
    p3_prod <= p2_prod;
    p3_macc <= p2_macc;
    p3_s    <= p2_s;
    p3_max  <= emax;
  end

  // ============ S3: align + xor + popcount + CSA levels 1..4 ============
  logic [NI*ACCW-1:0] ops;
  generate
    for (genvar i = 0; i < NI; i++) begin : g_align
      logic [ALIGN_WIDTH-1:0] base, shifted;
      if (i < N) begin : g_lane
        assign base = {p3_prod[i*MULW +: MULW], {(ALIGN_WIDTH-MULW){1'b0}}};
      end else begin : g_acc
        assign base = {1'b0, p3_macc, 1'b0};
      end
      assign shifted = base >> p3_sh[i*SHW +: SHW];
      assign ops[i*ACCW +: ACCW] = {{(ACCW-ALIGN_WIDTH){1'b0}},
                                    shifted ^ {(ALIGN_WIDTH){p3_s[i]}}};
    end
  endgenerate

  logic [SHW:0] popcnt;
  always_comb begin
    popcnt = '0;
    for (int i = 0; i < NI; i++) popcnt = popcnt + {{SHW{1'b0}}, p3_s[i]};
  end
  logic [SHW:0] neg_pop;
  assign neg_pop = {(SHW+1){1'b0}} - popcnt;
  logic [ACCW-1:0] corr;
  assign corr = {neg_pop[SHW:0], {(ALIGN_WIDTH-SHW-1){1'b0}}, popcnt[SHW:0]};

  logic [(NI+1)*ACCW-1:0] all_ops;
  assign all_ops[0 +: NI*ACCW] = ops;
  assign all_ops[NI*ACCW +: ACCW] = corr;

  logic [12*ACCW-1:0] lv1;
  logic [ 8*ACCW-1:0] lv2;
  logic [ 6*ACCW-1:0] lv3;
  logic [ 4*ACCW-1:0] lv4;
  csa_lvl #(.N(18), .W(ACCW)) u_l1 (.in_i(all_ops), .out_o(lv1));
  csa_lvl #(.N(12), .W(ACCW)) u_l2 (.in_i(lv1),     .out_o(lv2));
  csa_lvl #(.N( 8), .W(ACCW)) u_l3 (.in_i(lv2),     .out_o(lv3));
  csa_lvl #(.N( 6), .W(ACCW)) u_l4 (.in_i(lv3),     .out_o(lv4));

  // ============ pipe4 ============
  logic [4*ACCW-1:0] p4_ops;
  logic [EXPW-1:0]   p4_max;
  always_ff @(posedge clk) begin
    p4_ops <= lv4;
    p4_max <= p3_max;
  end

  // ============ S4: last CSA levels + CPA + abs ============
  logic [3*ACCW-1:0] lv5;
  logic [2*ACCW-1:0] lv6;
  csa_lvl #(.N(4), .W(ACCW)) u_l5 (.in_i(p4_ops), .out_o(lv5));
  csa_lvl #(.N(3), .W(ACCW)) u_l6 (.in_i(lv5),    .out_o(lv6));

  logic [ACCW-1:0] sum_result;
  assign sum_result = lv6[0 +: ACCW] + lv6[ACCW +: ACCW];

  logic final_sign;
  logic [SUM_W-1:0] sum_c;
  assign final_sign = sum_result[ACCW-1];
  assign sum_c = (sum_result[SUM_W-1:0] ^ {SUM_W{final_sign}}) + {{(SUM_W-1){1'b0}}, final_sign};

  // ============ pipe5 ============
  logic [SUM_W-1:0] p5_abs;
  logic p5_sign;
  logic [EXPW-1:0] p5_max;
  always_ff @(posedge clk) begin
    p5_abs  <= sum_c;
    p5_sign <= final_sign;
    p5_max  <= p4_max;
  end

  // ============ S5: lzc + normalize + exponent + posit encode ============
  logic [$clog2(SUM_W)-1:0] lz;
  logic lz_empty;
  lzc #(.WIDTH(SUM_W), .CNT_WIDTH($clog2(SUM_W))) u_lz19 (
    .in_i(p5_abs), .cnt_o(lz), .empty_o(lz_empty)
  );

  logic [SUM_W-1:0] sum_norm;
  assign sum_norm = p5_abs << lz;

  localparam int DEC_POINT = CARRY_W + 2;   // 7
  logic signed [EXPW-1:0] final_rg_exp;
  assign final_rg_exp = lz_empty ? $signed(p5_max)
                                 : ($signed(p5_max) + $signed(DEC_POINT-1) - $signed({1'b0, lz}));

  logic [MANT_W_ENC:0] final_mant;
  logic sticky;
  assign sticky = |sum_norm[SUM_W-MW_O-3:0];
  assign final_mant = {sum_norm[SUM_W-1 -: (MW_O+2)], sticky};

  // posit encode
  logic [4:0] K;
  logic sign_k;
  logic [4:0] regime_bits;
  logic [4:0] t;
  assign K = final_rg_exp[EXPW-1:es_o];
  assign sign_k = final_rg_exp[EXPW-1];
  assign regime_bits = sign_k ? (~K + 5'd2) : (K + 5'd2);
  assign t = regime_bits[4] ? 5'd16 : {1'b0, regime_bits[3:0]};

  logic [29:0] rgem;
  assign rgem = {sign_k ? 15'h0001 : 15'h7FFE, final_rg_exp[es_o-1:0], final_mant[MANT_W_ENC-1:0]};

  logic [30:0] ext;
  assign ext = {rgem, 1'b0};

  logic [30:0] cur1, cur2, cur3, cur4, cur5;
  logic stk1, stk2, stk3, stk4, stk5;

  assign cur1 = t[4] ? (ext  >> 16) : ext;
  assign stk1 = t[4] & (|ext[15:0]);
  assign cur2 = t[3] ? (cur1 >> 8)  : cur1;
  assign stk2 = stk1 | (t[3] & (|cur1[7:0]));
  assign cur3 = t[2] ? (cur2 >> 4)  : cur2;
  assign stk3 = stk2 | (t[2] & (|cur2[3:0]));
  assign cur4 = t[1] ? (cur3 >> 2)  : cur3;
  assign stk4 = stk3 | (t[1] & (|cur3[1:0]));
  assign cur5 = t[0] ? (cur4 >> 1)  : cur4;
  assign stk5 = stk4 | (t[0] & cur4[0]);

  logic rb, st;
  assign rb = cur5[0];
  assign st = stk5;

  logic [14:0] vbr;
  assign vbr = cur5[15:1];

  logic round_v;
  assign round_v = rb & (st | vbr[0]);

  logic [14:0] v_after;
  logic [15:0] normal_result;
  assign v_after = vbr + {{14{1'b0}}, round_v};
  assign normal_result = p5_sign ? {1'b1, ~v_after + 15'd1} : {1'b0, v_after};
  assign result_o = final_mant[MANT_W_ENC] ? normal_result : 16'h0;

endmodule
