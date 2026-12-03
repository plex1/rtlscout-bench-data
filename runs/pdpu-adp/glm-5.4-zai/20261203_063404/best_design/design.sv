`define FFNR(__q, __d, __clk)        \
  always_ff @(posedge (__clk)) begin \
    __q <= (__d);                    \
  end

module pdpu_top_pipelined #(
    parameter int unsigned N = 16,
    parameter int unsigned n_i = 8,
    parameter int unsigned es_i = 2,
    parameter int unsigned n_o = 16,
    parameter int unsigned es_o = 2,
    parameter int unsigned ALIGN_WIDTH = 14
)(
    input logic clk,
    input logic [N*n_i-1:0] operands_a,
    input logic [N*n_i-1:0] operands_b,
    input logic [n_o-1:0] acc,
    output logic [n_o-1:0] result_o
);
    localparam int unsigned EXP_WIDTH_I = $clog2(n_i-1) + es_i;
    localparam int unsigned MANT_WIDTH_I = n_i-es_i-3;
    localparam int unsigned EXP_WIDTH_O = $clog2(n_o-1) + es_o;
    localparam int unsigned MANT_WIDTH_O = n_o-es_o-3;
    localparam int unsigned EXP_WIDTH = (EXP_WIDTH_I+1 > EXP_WIDTH_O) ? EXP_WIDTH_I+1 : EXP_WIDTH_O;
    localparam int unsigned MUL_WIDTH = 2*(MANT_WIDTH_I+1);
    localparam int unsigned SHIFT_WIDTH = $clog2(ALIGN_WIDTH+1);
    localparam int unsigned CARRY_WIDTH = $clog2(N+1);
    localparam int unsigned SUM_WIDTH = ALIGN_WIDTH + CARRY_WIDTH;

    logic [N-1:0] signs_a, signs_b;
    logic signed [N*(EXP_WIDTH_I+1)-1:0] rg_exp_a, rg_exp_b;
    logic [N*(MANT_WIDTH_I+1)-1:0] mants_norm_a, mants_norm_b;

    for (genvar i = 0; i < N; i++) begin : g_dec
        pdpu_posit_decoder #(.n(n_i), .es(es_i)) ua (
            .operand_i(operands_a[i*n_i +: n_i]),
            .sign_o(signs_a[i]),
            .rg_exp_o(rg_exp_a[i*(EXP_WIDTH_I+1) +: EXP_WIDTH_I+1]),
            .mant_norm_o(mants_norm_a[i*(MANT_WIDTH_I+1) +: MANT_WIDTH_I+1]));
        pdpu_posit_decoder #(.n(n_i), .es(es_i)) ub (
            .operand_i(operands_b[i*n_i +: n_i]),
            .sign_o(signs_b[i]),
            .rg_exp_o(rg_exp_b[i*(EXP_WIDTH_I+1) +: EXP_WIDTH_I+1]),
            .mant_norm_o(mants_norm_b[i*(MANT_WIDTH_I+1) +: MANT_WIDTH_I+1]));
    end

    logic sign_acc;
    logic signed [EXP_WIDTH_O:0] rg_exp_acc;
    logic [MANT_WIDTH_O:0] mant_norm_acc;
    pdpu_posit_decoder #(.n(n_o), .es(es_o)) uc (
        .operand_i(acc), .sign_o(sign_acc),
        .rg_exp_o(rg_exp_acc), .mant_norm_o(mant_norm_acc));

    logic [N:0] signs;
    assign signs = {sign_acc, signs_a ^ signs_b};

    logic signed [N*(EXP_WIDTH+1)-1:0] rg_exp_c;
    for (genvar m = 0; m < N; m++) begin
        assign rg_exp_c[m*(EXP_WIDTH+1) +: EXP_WIDTH+1] =
            $signed(rg_exp_a[m*(EXP_WIDTH_I+1) +: EXP_WIDTH_I+1]) +
            $signed(rg_exp_b[m*(EXP_WIDTH_I+1) +: EXP_WIDTH_I+1]);
    end

    logic [N:0] pipe1_signs;
    logic signed [N*(EXP_WIDTH+1)-1:0] pipe1_rg_exp_c;
    logic [N*(MANT_WIDTH_I+1)-1:0] pipe1_mants_norm_a, pipe1_mants_norm_b;
    logic signed [EXP_WIDTH_O:0] pipe1_rg_exp_acc;
    logic [MANT_WIDTH_O:0] pipe1_mant_norm_acc;
    `FFNR(pipe1_signs, signs, clk)
    `FFNR(pipe1_rg_exp_c, rg_exp_c, clk)
    `FFNR(pipe1_mants_norm_a, mants_norm_a, clk)
    `FFNR(pipe1_mants_norm_b, mants_norm_b, clk)
    `FFNR(pipe1_rg_exp_acc, rg_exp_acc, clk)
    `FFNR(pipe1_mant_norm_acc, mant_norm_acc, clk)

    // Mantissa multiplication (6x6, exact product fits in 12 bits)
    logic [N*MUL_WIDTH-1:0] mants_norm_c;
    for (genvar j = 0; j < N; j++) begin : g_mul
        assign mants_norm_c[j*MUL_WIDTH +: MUL_WIDTH] =
            pipe1_mants_norm_a[j*(MANT_WIDTH_I+1) +: MANT_WIDTH_I+1] *
            pipe1_mants_norm_b[j*(MANT_WIDTH_I+1) +: MANT_WIDTH_I+1];
    end

    logic signed [(N+1)*(EXP_WIDTH+1)-1:0] rg_exp_items;
    for (genvar u = 0; u < N; u++) begin
        assign rg_exp_items[u*(EXP_WIDTH+1) +: EXP_WIDTH+1] = pipe1_rg_exp_c[u*(EXP_WIDTH+1) +: EXP_WIDTH+1];
    end
    assign rg_exp_items[N*(EXP_WIDTH+1) +: EXP_WIDTH+1] = $signed(pipe1_rg_exp_acc);

    logic signed [EXP_WIDTH:0] rg_exp_max;
    pdpu_comp_tree #(.N(N+1), .WIDTH(EXP_WIDTH)) uct (.operands_i(rg_exp_items), .result_o(rg_exp_max));

    logic [N:0] pipe2_signs;
    logic signed [(N+1)*(EXP_WIDTH+1)-1:0] pipe2_rg_exp_items;
    logic signed [EXP_WIDTH:0] pipe2_rg_exp_max;
    logic [N*MUL_WIDTH-1:0] pipe2_mants_norm_c;
    logic [MANT_WIDTH_O:0] pipe2_mant_norm_acc;
    `FFNR(pipe2_signs, pipe1_signs, clk)
    `FFNR(pipe2_rg_exp_items, rg_exp_items, clk)
    `FFNR(pipe2_rg_exp_max, rg_exp_max, clk)
    `FFNR(pipe2_mants_norm_c, mants_norm_c, clk)
    `FFNR(pipe2_mant_norm_acc, pipe1_mant_norm_acc, clk)

    // fixed alignment of each product into ALIGN_WIDTH bits
    logic [(N+1)*ALIGN_WIDTH-1:0] product;
    for (genvar k = 0; k < N; k++) begin : g_prod
        if (ALIGN_WIDTH > MUL_WIDTH) begin : g_shl
            assign product[k*ALIGN_WIDTH +: ALIGN_WIDTH] =
                pipe2_mants_norm_c[k*MUL_WIDTH +: MUL_WIDTH] << (ALIGN_WIDTH-MUL_WIDTH);
        end else begin : g_shr
            assign product[k*ALIGN_WIDTH +: ALIGN_WIDTH] =
                pipe2_mants_norm_c[k*MUL_WIDTH +: MUL_WIDTH] >> (MUL_WIDTH-ALIGN_WIDTH);
        end
    end
    if (ALIGN_WIDTH > MANT_WIDTH_O+2) begin : g_acc
        assign product[N*ALIGN_WIDTH +: ALIGN_WIDTH] =
            pipe2_mant_norm_acc << (ALIGN_WIDTH-MANT_WIDTH_O-2);
    end else begin : g_acc
        assign product[N*ALIGN_WIDTH +: ALIGN_WIDTH] =
            pipe2_mant_norm_acc >> (MANT_WIDTH_O+2-ALIGN_WIDTH);
    end

    logic [(N+1)*(EXP_WIDTH+1)-1:0] rg_exp_diff;
    logic [(N+1)*SHIFT_WIDTH-1:0] shift_amount;
    for (genvar z = 0; z < N+1; z++) begin
        assign rg_exp_diff[z*(EXP_WIDTH+1) +: EXP_WIDTH+1] =
            $unsigned(pipe2_rg_exp_max - pipe2_rg_exp_items[z*(EXP_WIDTH+1) +: EXP_WIDTH+1]);
    end
    // sign-applied aligned products: XOR with the sign, the +1 correction of
    // each negative lane is added as one extra constant operand to the CSA tree
    logic [(N+1)*ALIGN_WIDTH-1:0] product_shifted;
    for (genvar s = 0; s < N+1; s++) begin
        if (EXP_WIDTH+1 > SHIFT_WIDTH) begin
            assign shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH] =
                (|rg_exp_diff[s*(EXP_WIDTH+1) + SHIFT_WIDTH +: EXP_WIDTH+1-SHIFT_WIDTH]) ? ALIGN_WIDTH[SHIFT_WIDTH-1:0]
                : rg_exp_diff[s*(EXP_WIDTH+1) +: SHIFT_WIDTH];
        end else begin
            assign shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH] = rg_exp_diff[s*(EXP_WIDTH+1) +: EXP_WIDTH+1];
        end
        logic [ALIGN_WIDTH-1:0] psh;
        pdpu_barrel_shift #(.WIDTH(ALIGN_WIDTH), .SW(SHIFT_WIDTH), .MODE(1'b1)) ubs (
            .operand_i(product[s*ALIGN_WIDTH +: ALIGN_WIDTH]),
            .shift_amount(shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH]),
            .result_o(psh));
        assign product_shifted[s*ALIGN_WIDTH +: ALIGN_WIDTH] =
            {(ALIGN_WIDTH){pipe2_signs[s]}} ^ psh;
    end

    // popcount of the signs: the +1 correction of the two's complement
    // conversion is added as one extra operand to the accumulation tree
    logic [CARRY_WIDTH:0] sign_sum;
    always_comb begin
        sign_sum = '0;
        for (int i = 0; i < N+1; i++) sign_sum = sign_sum + pipe2_signs[i];
    end

    logic [CARRY_WIDTH:0] pipe3_sign_sum;
    logic [(N+1)*(ALIGN_WIDTH+1)-1:0] pipe3_product_shifted;
    logic signed [EXP_WIDTH:0] pipe3_rg_exp_max;
    `FFNR(pipe3_sign_sum, sign_sum, clk)
    for (genvar s2 = 0; s2 < N+1; s2++) begin
        `FFNR(pipe3_product_shifted[s2*(ALIGN_WIDTH+1) +: ALIGN_WIDTH+1],
              {pipe2_signs[s2], product_shifted[s2*ALIGN_WIDTH +: ALIGN_WIDTH]}, clk)
    end
    `FFNR(pipe3_rg_exp_max, pipe2_rg_exp_max, clk)

    // two's complement conversion done as XOR with the sign; the missing +1
    // per negative lane is the constant operand below (exact mod 2^SUM_WIDTH+1)
    localparam int unsigned OPS = N + 2;
    logic [OPS*(SUM_WIDTH+1)-1:0] csa_operands;
    for (genvar y = 0; y < N+1; y++) begin
        assign csa_operands[y*(SUM_WIDTH+1) +: SUM_WIDTH+1] =
            {{(SUM_WIDTH+1-ALIGN_WIDTH){pipe3_product_shifted[y*(ALIGN_WIDTH+1)+ALIGN_WIDTH]}},
             pipe3_product_shifted[y*(ALIGN_WIDTH+1) +: ALIGN_WIDTH]};
    end
    assign csa_operands[(N+1)*(SUM_WIDTH+1) +: SUM_WIDTH+1] =
        {{(SUM_WIDTH+1-CARRY_WIDTH-1){1'b0}}, pipe3_sign_sum};

    logic [SUM_WIDTH:0] csa_sum, csa_carry;
    pdpu_csa_tree #(.N(OPS), .WI(SUM_WIDTH+1), .WO(SUM_WIDTH+1)) ucsat (
        .operands_i(csa_operands), .sum_o(csa_sum), .carry_o(csa_carry));
    logic [SUM_WIDTH:0] sum_result;
    assign sum_result = csa_sum + csa_carry;

    logic [SUM_WIDTH:0] pipe4_sum_result;
    logic signed [EXP_WIDTH:0] pipe4_rg_exp_max;
    `FFNR(pipe4_sum_result, sum_result, clk)
    `FFNR(pipe4_rg_exp_max, pipe3_rg_exp_max, clk)

    logic final_sign;
    logic [SUM_WIDTH-1:0] sum_c;
    assign final_sign = pipe4_sum_result[SUM_WIDTH];
    assign sum_c = final_sign ? (~pipe4_sum_result + 1) : pipe4_sum_result[SUM_WIDTH-1:0];

    logic signed [EXP_WIDTH:0] rg_exp_adjust;
    logic signed [EXP_WIDTH:0] final_rg_exp;
    logic [SUM_WIDTH-1:0] sum_norm;
    pdpu_mantissa_norm #(.WIDTH(SUM_WIDTH), .EW(EXP_WIDTH), .DP(CARRY_WIDTH+2)) umn (
        .operand_i(sum_c), .exp_adjust(rg_exp_adjust), .result_o(sum_norm));
    assign final_rg_exp = pipe4_rg_exp_max + rg_exp_adjust;

    logic [MANT_WIDTH_O+2:0] final_mant;
    if (SUM_WIDTH > MANT_WIDTH_O+3) begin : g_fm
        logic sticky_bit;
        assign sticky_bit = |sum_norm[SUM_WIDTH-MANT_WIDTH_O-3:0];
        assign final_mant = {sum_norm[SUM_WIDTH-1:SUM_WIDTH-MANT_WIDTH_O-2], sticky_bit};
    end else begin : g_fm
        assign final_mant = sum_norm << (MANT_WIDTH_O+3-SUM_WIDTH);
    end

    logic pipe5_final_sign;
    logic signed [EXP_WIDTH:0] pipe5_final_rg_exp;
    logic [MANT_WIDTH_O+2:0] pipe5_final_mant;
    `FFNR(pipe5_final_sign, final_sign, clk)
    `FFNR(pipe5_final_rg_exp, final_rg_exp, clk)
    `FFNR(pipe5_final_mant, final_mant, clk)

    pdpu_posit_encoder #(.n(n_o), .es(es_o), .EW(EXP_WIDTH), .MW(MANT_WIDTH_O+2)) upe (
        .sign_i(pipe5_final_sign), .rg_exp_i(pipe5_final_rg_exp),
        .mant_norm_i(pipe5_final_mant), .result_o(result_o));
endmodule

// ---------------- helper modules ----------------

// barrel shifter, MODE=0 left, MODE=1 right
module pdpu_barrel_shift #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned SW = 3,
    parameter bit MODE = 1'b0
)(
    input logic [WIDTH-1:0] operand_i,
    input logic [SW-1:0] shift_amount,
    output logic [WIDTH-1:0] result_o
);
    logic [SW:0][WIDTH-1:0] tmp;
    assign tmp[SW] = operand_i;
    for (genvar i = SW-1; i >= 0; i--) begin
        if (MODE == 1'b0)
            assign tmp[i] = shift_amount[i] ? (tmp[i+1] << (1<<i)) : tmp[i+1];
        else
            assign tmp[i] = shift_amount[i] ? (tmp[i+1] >> (1<<i)) : tmp[i+1];
    end
    assign result_o = tmp[0];
endmodule

// leading-zero counter
module pdpu_lzc #(
    parameter int unsigned WIDTH = 2
)(
    input logic [WIDTH-1:0] in_i,
    output logic [$clog2(WIDTH)-1:0] cnt_o,
    output logic empty_o
);
    localparam int unsigned CW = (WIDTH > 1) ? $clog2(WIDTH) : 1;
    if (WIDTH == 1) begin : g_deg
        assign cnt_o[0] = ~in_i[0];
        assign empty_o = ~in_i[0];
    end else begin : g_lzc
        always_comb begin
            cnt_o = '0;
            for (int i = 0; i < WIDTH; i++) begin
                if (in_i[i]) cnt_o = CW'(WIDTH-1-i);
            end
        end
        assign empty_o = ~(|in_i);
    end
endmodule

module pdpu_comp #(
    parameter int unsigned WIDTH = 8
)(
    input logic signed [WIDTH:0] operand_a,
    input logic signed [WIDTH:0] operand_b,
    output logic signed [WIDTH:0] result_o
);
    // Signed max. Equivalent to the reference case statement: with equal signs
    // the low bits decide (two's complement low bits order like the values),
    // with different signs the non-negative operand wins. That is exactly an
    // unsigned compare of the sign-flipped key {~sign, low bits}.
    logic [WIDTH:0] ka, kb;
    assign ka = {~operand_a[WIDTH], operand_a[WIDTH-1:0]};
    assign kb = {~operand_b[WIDTH], operand_b[WIDTH-1:0]};
    assign result_o = (ka >= kb) ? operand_a : operand_b;
endmodule

module pdpu_comp_tree #(
    parameter int unsigned N = 4,
    parameter int unsigned WIDTH = 8
)(
    input logic signed [N*(WIDTH+1)-1:0] operands_i,
    output logic signed [WIDTH:0] result_o
);
    localparam int unsigned W = WIDTH + 1;
    localparam int unsigned NA = N/2;
    localparam int unsigned NB = N - NA;
    if (N == 1) begin : g_leaf
        assign result_o = operands_i[0 +: W];
    end else if (N == 2) begin : g_pair
        pdpu_comp #(.WIDTH(WIDTH)) uc (.operand_a(operands_i[0 +: W]),
                                       .operand_b(operands_i[W +: W]), .result_o(result_o));
    end else begin : g_split
        logic signed [NA*W-1:0] ops_A;
        logic signed [NB*W-1:0] ops_B;
        logic signed [WIDTH:0] r_A, r_B;
        assign ops_A = operands_i[0 +: NA*W];
        assign ops_B = operands_i[NA*W +: NB*W];
        pdpu_comp_tree #(.N(NA), .WIDTH(WIDTH)) ua (.operands_i(ops_A), .result_o(r_A));
        pdpu_comp_tree #(.N(NB), .WIDTH(WIDTH)) ub (.operands_i(ops_B), .result_o(r_B));
        pdpu_comp #(.WIDTH(WIDTH)) uc (.operand_a(r_A), .operand_b(r_B), .result_o(result_o));
    end
endmodule

module pdpu_posit_decoder #(
    parameter int unsigned n = 16,
    parameter int unsigned es = 1
)(
    input logic [n-1:0] operand_i,
    output logic sign_o,
    output logic signed [$clog2(n-1)+es:0] rg_exp_o,
    output logic [n-es-3:0] mant_norm_o
);
    localparam int unsigned nd = $clog2(n-1);
    localparam int unsigned EW = nd + es;
    localparam int unsigned MW = n - es - 3;
    logic sign;
    logic [n-2:0] operand_value;
    assign sign = operand_i[n-1];
    assign operand_value = sign ? (~operand_i[n-2:0] + 1) : operand_i[n-2:0];
    logic regS;
    logic [n-2:0] lzc_operand;
    logic [nd-1:0] lzc;
    logic lzc_zeroes;
    assign regS = operand_value[n-2];
    assign lzc_operand = regS ? ~operand_value : operand_value;
    pdpu_lzc #(.WIDTH(n-1)) ulzc (.in_i(lzc_operand), .cnt_o(lzc), .empty_o(lzc_zeroes));
    logic [nd-1:0] runlength, regime_bits;
    logic signed [nd:0] regime_k;
    assign runlength = lzc_zeroes ? nd'(n-1) : lzc;
    assign regime_bits = lzc_zeroes ? nd'(n-1) : nd'(lzc + 1);
    assign regime_k = regS ? $signed({1'b0, runlength - 1'b1})
                           : $signed({1'b1, ~runlength + 1'b1});
    logic [n-2:0] op_no_rg;
    pdpu_barrel_shift #(.WIDTH(n-1), .SW(nd), .MODE(1'b0)) ubs (
        .operand_i(operand_value), .shift_amount(regime_bits), .result_o(op_no_rg));
    assign sign_o = sign;
    logic [es:0] exp;
    if (es == 0) begin
        assign exp = '0;
    end else begin
        assign exp = op_no_rg[n-2:n-2-es+1];
    end
    assign rg_exp_o = (regime_k << es) | exp;
    logic implicit_bit;
    assign implicit_bit = |operand_i[n-2:0];
    assign mant_norm_o = {implicit_bit, op_no_rg[n-2-es:2]};
endmodule

module pdpu_posit_encoder #(
    parameter int unsigned n = 16,
    parameter int unsigned es = 1,
    parameter int unsigned EW = 4,
    parameter int unsigned MW = 11
)(
    input logic sign_i,
    input logic signed [EW:0] rg_exp_i,
    input logic [MW:0] mant_norm_i,
    output logic [n-1:0] result_o
);
    localparam int unsigned EXP_WIDTH = EW;
    localparam int unsigned MANT_WIDTH = MW;
    logic input_not_zero;
    assign input_not_zero = mant_norm_i[MANT_WIDTH];
    logic signed [EXP_WIDTH-es:0] regime_k;
    logic signed [es:0] exp;
    assign regime_k = rg_exp_i[EXP_WIDTH:es];
    if (es == 0) begin
        assign exp = '0;
    end else begin
        assign exp = rg_exp_i[es-1:0];
    end
    logic sign_k;
    logic [n-2:0] regime;
    assign sign_k = rg_exp_i[EXP_WIDTH];
    // reference: rg_const = 1; regime = sign_k ? rg_const : ~rg_const
    assign regime = sign_k ? {{(n-2){1'b0}}, 1'b1} : ~{{(n-2){1'b0}}, 1'b1};
    logic [EXP_WIDTH-es:0] regime_bits;
    assign regime_bits = sign_k ? (~regime_k + 2) : (regime_k + 2);
    localparam int unsigned TEMP_WIDTH = (n-1) + es + MANT_WIDTH;
    logic [TEMP_WIDTH-1:0] rg_exp_mant;
    if (es == 0) begin
        assign rg_exp_mant = {regime, mant_norm_i[MANT_WIDTH-1:0]};
    end else begin
        assign rg_exp_mant = {regime, exp[es-1:0], mant_norm_i[MANT_WIDTH-1:0]};
    end
    localparam int unsigned MAX_SHIFT_AMOUNT = MANT_WIDTH + es + 1;
    localparam int unsigned SHIFT_WIDTH = $clog2(MAX_SHIFT_AMOUNT+1);
    logic [SHIFT_WIDTH-1:0] shift_amount;
    assign shift_amount = ($unsigned(regime_bits) >= n) ? SHIFT_WIDTH'(MAX_SHIFT_AMOUNT)
        : SHIFT_WIDTH'($unsigned(regime_bits) + (MANT_WIDTH + es - n + 1));
    // (x << MAX_SHIFT_AMOUNT) >> s  ==  x << (MAX_SHIFT_AMOUNT - s), s <= MAX_SHIFT_AMOUNT
    logic [MAX_SHIFT_AMOUNT+n-2:0] value_after_shift;
    assign value_after_shift = rg_exp_mant << (MAX_SHIFT_AMOUNT[SHIFT_WIDTH-1:0] - shift_amount);
    logic [n-2:0] value_before_round;
    logic [MAX_SHIFT_AMOUNT-1:0] rounding_bits;
    assign {value_before_round, rounding_bits} = value_after_shift;
    logic round_bit, sticky_bit, round_value;
    logic [n-2:0] value_after_round;
    assign round_bit = rounding_bits[MAX_SHIFT_AMOUNT-1];
    assign sticky_bit = |rounding_bits[MAX_SHIFT_AMOUNT-2:0];
    assign round_value = round_bit & (sticky_bit | value_before_round[0]);
    assign value_after_round = value_before_round + round_value;
    logic [n-1:0] normal_result;
    assign normal_result = sign_i ? {1'b1, ~value_after_round + 1} : {1'b0, value_after_round};
    assign result_o = input_not_zero ? normal_result : '0;
endmodule

// 4:2 compressor
module pdpu_csa42 #(
    parameter int unsigned WI = 8
)(
    input logic [WI-1:0] x0,
    input logic [WI-1:0] x1,
    input logic [WI-1:0] x2,
    input logic [WI-1:0] x3,
    output logic [WI-1:0] sum_o,
    output logic [WI-1:0] carry_o
);
    logic [WI-1:0] sum;
    logic [WI:0] cin;
    logic [WI-1:0] cout;
    logic [WI-1:0] carry;
    assign cin[0] = 1'b0;
    for (genvar i = 0; i < WI; i++) begin : gen_fa
        pdpu_counter53 uc (.x1(x0[i]), .x2(x1[i]), .x3(x2[i]), .x4(x3[i]), .cin(cin[i]),
                           .sum(sum[i]), .carry(carry[i]), .cout(cout[i]));
        assign cin[i+1] = cout[i];
    end
    logic [1:0] carry_temp;
    assign carry_temp = carry[WI-1] + cin[WI];
    assign sum_o = sum;
    assign carry_o = {carry_temp, carry[WI-2:0], 1'b0};
endmodule

module pdpu_counter53 (
    input logic x1, x2, x3, x4, cin,
    output logic sum, carry, cout
);
    assign sum = x1 ^ x2 ^ x3 ^ x4 ^ cin;
    assign cout = ((x1 ^ x2) & x3) | (~(x1 ^ x2) & x1);
    assign carry = ((x1 ^ x2 ^ x3 ^ x4) & cin) | (~(x1 ^ x2 ^ x3 ^ x4) & x4);
endmodule

// balanced CSA tree: repeatedly apply 4:2 compressors (3 inputs used) to
// reduce the operand count; the last 3 operands go through one 3:2.
module pdpu_csa_tree #(
    parameter int unsigned N = 8,
    parameter int unsigned WI = 8,
    parameter int unsigned WO = WI + 3
)(
    input logic [N*WI-1:0] operands_i,
    output logic [WO-1:0] sum_o,
    output logic [WO-1:0] carry_o
);
    localparam int unsigned NA = N/2;
    localparam int unsigned NB = N - NA;
    if (N == 1) begin : g_1
        assign sum_o = operands_i[0 +: WI];
        assign carry_o = '0;
    end else if (N == 2) begin : g_2
        assign sum_o = operands_i[0 +: WI];
        assign carry_o = operands_i[WI +: WI];
    end else if (N == 3) begin : g_3
        pdpu_csa32 #(.WI(WI), .WO(WO)) u (.operands_i(operands_i), .sum_o(sum_o), .carry_o(carry_o));
    end else if (N == 4) begin : g_4
        pdpu_csa42 #(.WI(WI)) u (.x0(operands_i[0*WI +: WI]), .x1(operands_i[1*WI +: WI]),
                                  .x2(operands_i[2*WI +: WI]), .x3(operands_i[3*WI +: WI]),
                                  .sum_o(sum_o), .carry_o(carry_o));
    end else begin : g_split
        logic [NA*WI-1:0] ops_A;
        logic [NB*WI-1:0] ops_B;
        logic [WO-1:0] s_A, s_B, c_A, c_B;
        assign ops_A = operands_i[0 +: NA*WI];
        assign ops_B = operands_i[NA*WI +: NB*WI];
        pdpu_csa_tree #(.N(NA), .WI(WI), .WO(WO)) ua (.operands_i(ops_A), .sum_o(s_A), .carry_o(c_A));
        pdpu_csa_tree #(.N(NB), .WI(WI), .WO(WO)) ub (.operands_i(ops_B), .sum_o(s_B), .carry_o(c_B));
        pdpu_csa42 #(.WI(WO)) uc (.x0(s_A), .x1(c_A), .x2(s_B), .x3(c_B),
                                   .sum_o(sum_o), .carry_o(carry_o));
    end
endmodule

module pdpu_csa32 #(
    parameter int unsigned WI = 8,
    parameter int unsigned WO = WI + 2
)(
    input logic [3*WI-1:0] operands_i,
    output logic [WO-1:0] sum_o,
    output logic [WO-1:0] carry_o
);
    logic [WI-1:0] sum, carry;
    for (genvar i = 0; i < WI; i++) begin : gen_fa
        assign sum[i] = operands_i[0*WI+i] ^ operands_i[1*WI+i] ^ operands_i[2*WI+i];
        assign carry[i] = (operands_i[0*WI+i] & operands_i[1*WI+i]) |
                          ((operands_i[0*WI+i] ^ operands_i[1*WI+i]) & operands_i[2*WI+i]);
    end
    assign sum_o = sum;
    assign carry_o = {1'b0, carry, 1'b0};
endmodule

module pdpu_mantissa_norm #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned EW = 3,
    parameter int unsigned DP = 3
)(
    input logic [WIDTH-1:0] operand_i,
    output logic signed [EW:0] exp_adjust,
    output logic [WIDTH-1:0] result_o
);
    localparam int unsigned LW = $clog2(WIDTH);
    logic [LW-1:0] lzc;
    logic lzc_zeroes;
    pdpu_lzc #(.WIDTH(WIDTH)) ulzc (.in_i(operand_i), .cnt_o(lzc), .empty_o(lzc_zeroes));
    always_comb begin
        if (lzc_zeroes) begin
            exp_adjust = '0;
        end else if (lzc <= DP - 1) begin
            exp_adjust = $signed({{(EW-LW){1'b0}}, DP - lzc - 1});
        end else begin
            exp_adjust = -$signed({{(EW-LW){1'b0}}, lzc - DP + 1});
        end
    end
    pdpu_barrel_shift #(.WIDTH(WIDTH), .SW(LW), .MODE(1'b0)) ubs (
        .operand_i(operand_i), .shift_amount(lzc), .result_o(result_o));
endmodule
