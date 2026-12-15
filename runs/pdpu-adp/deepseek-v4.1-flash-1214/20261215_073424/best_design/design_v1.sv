// PDPU dot-16, 5-stage pipelined -- optimized rewrite.
// Bit-exact to the combinational reference pdpu_dot16.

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
      assign cnt_o   = empty_hi ? (cnt_lo + HW) : cnt_hi;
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
  logic [CNT_WIDTH-1:0] c;
  assign v = {in_i, {(PW-WIDTH){1'b0}}};
  lzc_tree #(.WIDTH(PW), .CW(CNT_WIDTH)) u_tree (.in_i(v), .cnt_o(c), .empty_o(empty_o));
  assign cnt_o = c;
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

// ---------------- max tree (unsigned) ----------------
module max_tree #(
  parameter int N = 17,
  parameter int W = 7
)(
  input  logic [N*W-1:0] in_i,
  output logic [W-1:0]   max_o
);
  generate
    if (N == 1) begin : g1
      assign max_o = in_i[W-1:0];
    end else begin : gn
      localparam int NA = N/2;
      localparam int NB = N - NA;
      logic [W-1:0] ma, mb;
      max_tree #(.N(NA), .W(W)) ua (.in_i(in_i[0 +: NA*W]),       .max_o(ma));
      max_tree #(.N(NB), .W(W)) ub (.in_i(in_i[NA*W +: NB*W]),    .max_o(mb));
      assign max_o = (ma > mb) ? ma : mb;
    end
  endgenerate
endmodule

// ---------------- carry save tree ----------------
module csa_tree #(
  parameter int N = 18,
  parameter int W = 20
)(
  input  logic [N*W-1:0] operands_i,
  output logic [W-1:0]   sum_o,
  output logic [W-1:0]   carry_o
);
  generate
    if (N == 1) begin : g1
      assign sum_o   = operands_i[W-1:0];
      assign carry_o = {W{1'b0}};
    end else if (N == 2) begin : g2
      assign sum_o   = operands_i[0 +: W];
      assign carry_o = operands_i[W +: W];
    end else if (N == 3) begin : g3
      logic [W-1:0] a, b, c;
      assign a = operands_i[0 +: W];
      assign b = operands_i[W +: W];
      assign c = operands_i[2*W +: W];
      assign sum_o   = a ^ b ^ c;
      assign carry_o = ((a & b) | (a & c) | (b & c)) << 1;
    end else begin : gn
      localparam int G = N / 3;
      localparam int R = N - 3*G;
      localparam int M = 2*G + R;
      logic [M*W-1:0] next_ops;
      for (genvar i = 0; i < G; i++) begin : g_grp
        logic [W-1:0] a, b, c;
        assign a = operands_i[(3*i    )*W +: W];
        assign b = operands_i[(3*i + 1)*W +: W];
        assign c = operands_i[(3*i + 2)*W +: W];
        assign next_ops[(2*i  )*W +: W] = a ^ b ^ c;
        assign next_ops[(2*i+1)*W +: W] = ((a & b) | (a & c) | (b & c)) << 1;
      end
      for (genvar j = 0; j < R; j++) begin : g_rem
        assign next_ops[(2*G + j)*W +: W] = operands_i[(3*G + j)*W +: W];
      end
      csa_tree #(.N(M), .W(W)) u_next (.operands_i(next_ops), .sum_o(sum_o), .carry_o(carry_o));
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
  localparam int ACCW  = SUM_W + 1;              // 20
  localparam int SHW   = $clog2(ALIGN_WIDTH+1);  // 4
  localparam int NI    = N + 1;                  // 17 items

  // ============ stage 0: posit decode + exponent add ============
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

  // signs and exponent sums for the 17 items (index N = acc)
  logic [NI-1:0]         s0;
  logic [NI*EXPW-1:0]    e0;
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

  // ============ stage 1: multiply + max tree ============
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
  logic [EXPW-1:0] umax, emax;
  max_tree #(.N(NI), .W(EXPW)) u_max (.in_i(uitems), .max_o(umax));
  assign emax = {~umax[EXPW-1], umax[EXPW-2:0]};


  // ============ pipe2 ============
  logic [NI-1:0]      p2_s;
  logic [NI*EXPW-1:0] p2_e;
  logic [EXPW-1:0]    p2_max;
  logic [N*MULW-1:0]  p2_prod;
  logic [MWACC-1:0]   p2_macc;

  always_ff @(posedge clk) begin
    p2_s    <= p1_s;
    p2_e    <= p1_e;
    p2_max  <= emax;
    p2_prod <= prod;
    p2_macc <= p1_macc;
  end

  // ============ stage 2: align ============
  logic [NI*ALIGN_WIDTH-1:0] x3;
  logic [SHW-1:0]            pop;
  generate
    for (genvar i = 0; i < NI; i++) begin : g_align
      logic [EXPW-1:0] diff;
      logic [SHW-1:0]  sh;
      logic [ALIGN_WIDTH-1:0] base;
      assign diff = p2_max - p2_e[i*EXPW +: EXPW];
      assign sh   = (|diff[EXPW-1:SHW]) ? ALIGN_WIDTH[SHW-1:0] : diff[SHW-1:0];
      if (i < N) begin : g_lane
        assign base = {p2_prod[i*MULW +: MULW], {(ALIGN_WIDTH-MULW){1'b0}}};
      end else begin : g_acc
        assign base = {1'b0, p2_macc, 1'b0};
      end
      assign x3[i*ALIGN_WIDTH +: ALIGN_WIDTH] = base >> sh;
    end
  endgenerate

  // popcount of the 17 sign bits (max 17 -> needs 5 bits)
  logic [SHW:0] popcnt;
  always_comb begin
    popcnt = '0;
    for (int i = 0; i < NI; i++) popcnt = popcnt + {{SHW{1'b0}}, p2_s[i]};
  end

  // ============ pipe3 ============
  logic [NI-1:0]              p3_s;
  logic [NI*ALIGN_WIDTH-1:0]  p3_x;
  logic [SHW:0]               p3_pop;
  logic [EXPW-1:0]            p3_max;

  always_ff @(posedge clk) begin
    p3_s   <= p2_s;
    p3_x   <= x3;
    p3_pop <= popcnt;
    p3_max <= p2_max;
  end

  // ============ stage 3: xor + sign extend + CSA tree ============
  logic [NI*ACCW-1:0] ops;
  generate
    for (genvar i = 0; i < NI; i++) begin : g_ops
      assign ops[i*ACCW +: ACCW] = {{(ACCW-ALIGN_WIDTH){p3_s[i]}},
                                    p3_x[i*ALIGN_WIDTH +: ALIGN_WIDTH] ^ {(ALIGN_WIDTH){p3_s[i]}}};
    end
  endgenerate
  logic [(NI+1)*ACCW-1:0] all_ops;
  assign all_ops[0 +: NI*ACCW] = ops;
  assign all_ops[NI*ACCW +: ACCW] = {{(ACCW-SHW-1){1'b0}}, p3_pop};

  logic [ACCW-1:0] csa_sum, csa_carry;
  csa_tree #(.N(NI+1), .W(ACCW)) u_csa (
    .operands_i(all_ops), .sum_o(csa_sum), .carry_o(csa_carry)
  );

  // ============ stage 3b: final add + abs ============
  logic [ACCW-1:0] sum_result;
  assign sum_result = csa_sum + csa_carry;

  logic final_sign;
  logic [SUM_W-1:0] sum_c;
  assign final_sign = sum_result[ACCW-1];
  assign sum_c = (sum_result[SUM_W-1:0] ^ {SUM_W{final_sign}}) + {{(SUM_W-1){1'b0}}, final_sign};

  // ============ pipe4 ============
  logic [SUM_W-1:0] p4_abs;
  logic p4_sign;
  logic [EXPW-1:0] p4_max;
  always_ff @(posedge clk) begin
    p4_abs  <= sum_c;
    p4_sign <= final_sign;
    p4_max  <= p3_max;
  end

  // ============ stage 4: normalize ============
  logic [$clog2(SUM_W)-1:0] lz;
  logic lz_empty;
  lzc #(.WIDTH(SUM_W), .CNT_WIDTH($clog2(SUM_W))) u_lz19 (
    .in_i(p4_abs), .cnt_o(lz), .empty_o(lz_empty)
  );

  logic [SUM_W-1:0] sum_norm;
  assign sum_norm = p4_abs << lz;

  logic signed [EXPW-1:0] exp_adjust, final_rg_exp;
  localparam int DEC_POINT = CARRY_W + 2;   // 7
  assign exp_adjust = lz_empty ? '0 : ($signed(DEC_POINT - 1) - $signed({1'b0, lz}));
  assign final_rg_exp = $signed(p4_max) + exp_adjust;

  localparam int MANT_W_ENC = MW_O + 2;     // 13
  logic [MANT_W_ENC:0] final_mant;          // 14 bits
  logic sticky;
  assign sticky = |sum_norm[SUM_W-MW_O-3:0];
  assign final_mant = {sum_norm[SUM_W-1 -: (MW_O+2)], sticky};

  // ============ pipe5 ============
  logic p5_sign;
  logic signed [EXPW-1:0] p5_rgexp;
  logic [MANT_W_ENC:0] p5_mant;
  always_ff @(posedge clk) begin
    p5_sign  <= p4_sign;
    p5_rgexp <= final_rg_exp;
    p5_mant  <= final_mant;
  end

  // ============ stage 5: posit encode ============
  logic [4:0] K;
  logic sign_k;
  logic [4:0] regime_bits;
  logic [4:0] t;
  logic [2*MANT_W_ENC+3:0] rgem;   // 30 bits: regime(15) + exp(2) + mant(13)
  assign K = p5_rgexp[EXPW-1:es_o];
  assign sign_k = p5_rgexp[EXPW-1];
  assign regime_bits = sign_k ? (~K + 5'd2) : (K + 5'd2);
  assign t = regime_bits[4] ? 5'd16 : {1'b0, regime_bits[3:0]};
  assign rgem = {sign_k ? 15'h0001 : 15'h7FFE, p5_rgexp[es_o-1:0], p5_mant[MANT_W_ENC-1:0]};

  // reference: (rg_exp_mant << 16) >> shift_amount, window [30:0]
  // with shift_amount = t <= 16  ==>  ({1'b0,rgem} << (16-t))[30:0]
  logic [4:0]  lsh;
  logic [30:0] sh;
  assign lsh = 5'd16 - t;
  always_comb begin
    sh = {1'b0, rgem};
    if (lsh[4]) sh = sh << 16;
    if (lsh[3]) sh = sh << 8;
    if (lsh[2]) sh = sh << 4;
    if (lsh[1]) sh = sh << 2;
    if (lsh[0]) sh = sh << 1;
  end
  logic [14:0] vbr;
  assign vbr = sh[30:16];

  logic rb, st;
  assign rb = sh[15];
  assign st = |sh[14:0];

  logic round_v;
  assign round_v = rb & (st | vbr[0]);

  logic [14:0] v_after;
  logic [15:0] normal_result;
  assign v_after = vbr + {{14{1'b0}}, round_v};
  assign normal_result = p5_sign ? {1'b1, ~v_after + 15'd1} : {1'b0, v_after};
  assign result_o = p5_mant[MANT_W_ENC] ? normal_result : 16'h0;

endmodule
