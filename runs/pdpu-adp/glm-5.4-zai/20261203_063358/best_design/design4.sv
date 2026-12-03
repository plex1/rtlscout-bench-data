// Pipelined 16-lane posit(8,2) dot-product-accumulate with posit(16,2)
// accumulator/result.  Five register stages (pipe1..pipe5); the result appears
// 5 cycles after the inputs are applied.  Functionally identical to the
// combinational pdpu_dot16 reference (bit-exact, including its truncation and
// NaR handling quirks).

// ---------------------------------------------------------------------------
// leading/trailing zero counter (same tree structure as the reference)
// ---------------------------------------------------------------------------
module lzc #(
    parameter int unsigned WIDTH     = 2,
    parameter bit          MODE      = 1'b0,
    parameter int unsigned CNT_WIDTH = (WIDTH > 1) ? $clog2(WIDTH) : 1
) (
    input  logic [WIDTH-1:0]     in_i,
    output logic [CNT_WIDTH-1:0] cnt_o,
    output logic                 empty_o
);
    if (WIDTH == 1) begin : g_degenerate
        assign cnt_o[0] = !in_i[0];
        assign empty_o  = !in_i[0];
    end else begin : g_lzc
        localparam int unsigned NumLevels = $clog2(WIDTH);

        logic [WIDTH*NumLevels-1:0]          index_lut;
        logic [2**NumLevels-1:0]             sel_nodes;
        logic [(2**NumLevels)*NumLevels-1:0] index_nodes;

        logic [WIDTH-1:0] in_tmp;
        always_comb begin
            for (int i = 0; i < WIDTH; i++) begin
                in_tmp[i] = MODE ? in_i[WIDTH-1-i] : in_i[i];
            end
        end

        for (genvar j = 0; j < WIDTH; j++) begin : g_index_lut
            assign index_lut[j*NumLevels +: NumLevels] = j;
        end

        for (genvar level = 0; level < NumLevels; level++) begin : g_levels
            if (level == NumLevels - 1) begin : g_last_level
                for (genvar k = 0; k < 2**level; k++) begin : g_level
                    if (k * 2 < WIDTH - 1) begin : g_reduce
                        assign sel_nodes[2**level - 1 + k] = in_tmp[k*2] | in_tmp[k*2+1];
                        assign index_nodes[(2**level - 1 + k)*NumLevels +: NumLevels] =
                            (in_tmp[k*2] == 1'b1) ? index_lut[(k*2)*NumLevels +: NumLevels]
                                                 : index_lut[(k*2+1)*NumLevels +: NumLevels];
                    end
                    if (k * 2 == WIDTH - 1) begin : g_base
                        assign sel_nodes[2**level - 1 + k] = in_tmp[k*2];
                        assign index_nodes[(2**level - 1 + k)*NumLevels +: NumLevels] =
                            index_lut[(k*2)*NumLevels +: NumLevels];
                    end
                    if (k * 2 > WIDTH - 1) begin : g_out_of_range
                        assign sel_nodes[2**level - 1 + k] = 1'b0;
                        assign index_nodes[(2**level - 1 + k)*NumLevels +: NumLevels] = '0;
                    end
                end
            end else begin : g_not_last_level
                for (genvar l = 0; l < 2**level; l++) begin : g_level
                    assign sel_nodes[2**level - 1 + l] =
                        sel_nodes[2**(level+1) - 1 + l*2] | sel_nodes[2**(level+1) - 1 + l*2 + 1];
                    assign index_nodes[(2**level - 1 + l)*NumLevels +: NumLevels] =
                        (sel_nodes[2**(level+1) - 1 + l*2] == 1'b1) ?
                        index_nodes[(2**(level+1) - 1 + l*2)*NumLevels +: NumLevels] :
                        index_nodes[(2**(level+1) - 1 + l*2 + 1)*NumLevels +: NumLevels];
                end
            end
        end

        assign cnt_o   = index_nodes[0 +: NumLevels];
        assign empty_o = ~sel_nodes[0];
    end
endmodule

// ---------------------------------------------------------------------------
// barrel shifter
// ---------------------------------------------------------------------------
module barrel_shifter #(
    parameter int unsigned WIDTH       = 8,
    parameter int unsigned SHIFT_WIDTH = 3,
    parameter bit          MODE        = 1'b0
) (
    input  logic [WIDTH-1:0]       operand_i,
    input  logic [SHIFT_WIDTH-1:0] shift_amount,
    output logic [WIDTH-1:0]       result_o
);
    logic [SHIFT_WIDTH-1:0][WIDTH-1:0] temp_results;
    assign temp_results[SHIFT_WIDTH-1] = operand_i;
    generate
        genvar i;
        if (MODE == 1'b0) begin : g_left
            for (i = SHIFT_WIDTH-1; i > 0; i--) begin : g_stage
                assign temp_results[i-1] = shift_amount[i] ? (temp_results[i] << (2**i)) : temp_results[i];
            end
            assign result_o = shift_amount[0] ? (temp_results[0] << 1) : temp_results[0];
        end else begin : g_right
            for (i = SHIFT_WIDTH-1; i > 0; i--) begin : g_stage
                assign temp_results[i-1] = shift_amount[i] ? (temp_results[i] >> (2**i)) : temp_results[i];
            end
            assign result_o = shift_amount[0] ? (temp_results[0] >> 1) : temp_results[0];
        end
    endgenerate
endmodule

// ---------------------------------------------------------------------------
// posit decoder
// ---------------------------------------------------------------------------
module posit_decoder #(
    parameter int unsigned n = 16,
    parameter int unsigned es = 1,
    parameter int unsigned nd = $clog2(n-1),
    parameter int unsigned EXP_WIDTH = nd+es,
    parameter int unsigned MANT_WIDTH = n-es-3
) (
    input  logic [n-1:0]  operand_i,
    output logic          sign_o,
    output logic signed [EXP_WIDTH:0] rg_exp_o,
    output logic [MANT_WIDTH:0]       mant_norm_o
);
    logic sign;
    logic [n-2:0] operand_value;
    assign sign = operand_i[n-1];
    assign operand_value = sign ? (~operand_i[n-2:0]+1) : operand_i[n-2:0];

    logic regS;
    logic [n-2:0] lzc_operand;
    logic [nd-1:0] leading_zero_count;
    logic lzc_zeroes;
    assign regS = operand_value[n-2];
    assign lzc_operand = regS ? (~operand_value) : operand_value;

    lzc #(.WIDTH(n-1), .MODE(1'b1)) u_lzc (
        .in_i(lzc_operand), .cnt_o(leading_zero_count), .empty_o(lzc_zeroes));

    logic [nd-1:0] runlength;
    logic [nd-1:0] regime_bits;
    logic signed [nd:0] regime_k;
    assign runlength   = lzc_zeroes ? (n-1) : leading_zero_count;
    assign regime_bits = lzc_zeroes ? (n-1) : (leading_zero_count+1);
    assign regime_k    = regS ? ({1'b0, runlength-1}) : ({1'b1, ~runlength+1});

    logic [n-2:0] op_no_rg;
    barrel_shifter #(.WIDTH(n-1), .SHIFT_WIDTH(nd), .MODE(1'b0)) u_barrel_shifter (
        .operand_i(operand_value), .shift_amount(regime_bits), .result_o(op_no_rg));

    assign sign_o = sign;

    logic [es:0] exp;
    if (es == 0) begin : g_noexp
        assign exp = '0;
    end else begin : g_exp
        assign exp = op_no_rg[n-2:n-2-es+1];
    end
    assign rg_exp_o = regime_k << es | exp;

    logic implicit_bit;
    assign implicit_bit = |operand_i[n-2:0];
    assign mant_norm_o = {implicit_bit, op_no_rg[n-2-es:2]};
endmodule

// ---------------------------------------------------------------------------
// mantissa normalization
// ---------------------------------------------------------------------------
module mantissa_norm #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned EXP_WIDTH = 3,
    parameter int unsigned DECIMAL_POINT = 3
) (
    input  logic [WIDTH-1:0]          operand_i,
    output logic signed [EXP_WIDTH:0] exp_adjust,
    output logic [WIDTH-1:0]          result_o
);
    localparam int unsigned LZC_WIDTH = $clog2(WIDTH);
    logic [LZC_WIDTH-1:0] leading_zero_count;
    logic lzc_zeroes;

    lzc #(.WIDTH(WIDTH), .MODE(1'b1)) u_lzc (
        .in_i(operand_i), .cnt_o(leading_zero_count), .empty_o(lzc_zeroes));

    always_comb begin
        if (lzc_zeroes) begin
            exp_adjust = '0;
        end else if (leading_zero_count <= DECIMAL_POINT - 1) begin
            exp_adjust = DECIMAL_POINT - leading_zero_count - 1;
        end else begin
            exp_adjust = -$signed(leading_zero_count - DECIMAL_POINT + 1);
        end
    end

    barrel_shifter #(.WIDTH(WIDTH), .SHIFT_WIDTH(LZC_WIDTH), .MODE(1'b0)) u_barrel_shifter (
        .operand_i(operand_i), .shift_amount(leading_zero_count), .result_o(result_o));
endmodule

// ---------------------------------------------------------------------------
// posit encoder
// ---------------------------------------------------------------------------
module posit_encoder #(
    parameter int unsigned n = 16,
    parameter int unsigned es = 1,
    parameter int unsigned nd = $clog2(n-1),
    parameter int unsigned EXP_WIDTH = nd+es,
    parameter int unsigned MANT_WIDTH = n-es-3
) (
    input  logic                        sign_i,
    input  logic signed [EXP_WIDTH:0]   rg_exp_i,
    input  logic [MANT_WIDTH:0]         mant_norm_i,
    output logic [n-1:0]                result_o
);
    logic input_not_zero;
    assign input_not_zero = mant_norm_i[MANT_WIDTH];

    logic signed [EXP_WIDTH-es:0] regime_k;
    logic signed [es:0] exp;
    assign regime_k = rg_exp_i[EXP_WIDTH:es];
    if (es == 0) begin : g_noexp
        assign exp = '0;
    end else begin : g_exp
        assign exp = rg_exp_i[es-1:0];
    end

    logic sign_k;
    logic [n-2:0] rg_const;
    logic [n-2:0] regime;
    assign sign_k   = rg_exp_i[EXP_WIDTH];
    assign rg_const = 1;
    assign regime   = sign_k ? rg_const : ~rg_const;

    logic [EXP_WIDTH-es:0] regime_bits;
    assign regime_bits = sign_k ? (~regime_k+2) : (regime_k+2);

    localparam int unsigned TEMP_WIDTH = (n-1)+es+MANT_WIDTH;
    logic [TEMP_WIDTH-1:0] rg_exp_mant;
    if (es == 0) begin : g_nm
        assign rg_exp_mant = {regime, mant_norm_i[MANT_WIDTH-1:0]};
    end else begin : g_m
        assign rg_exp_mant = {regime, exp[es-1:0], mant_norm_i[MANT_WIDTH-1:0]};
    end

    localparam int unsigned MAX_SHIFT_AMOUNT = MANT_WIDTH + es + 1;
    localparam int unsigned SHIFT_WIDTH = $clog2(MAX_SHIFT_AMOUNT+1);
    logic [SHIFT_WIDTH-1:0] shift_amount;
    assign shift_amount = (regime_bits >= n) ? MAX_SHIFT_AMOUNT[SHIFT_WIDTH-1:0] :
                          (regime_bits + (MANT_WIDTH+es-n+1));

    // reference: value_after_shift = (rg_exp_mant << MAX_SHIFT_AMOUNT) >> shift_amount,
    // of which only bits [MAX_SHIFT_AMOUNT+n-2:0] are observed.  This equals a left
    // shift of {1'b0, rg_exp_mant} by (MAX_SHIFT_AMOUNT - shift_amount) inside a
    // (TEMP_WIDTH+1)-bit window (all discarded bits are above the observed window).
    localparam int unsigned RES_WIDTH = TEMP_WIDTH + 1;
    logic [RES_WIDTH-1:0] value_after_shift;
    logic [SHIFT_WIDTH-1:0] left_amount;
    assign left_amount = MAX_SHIFT_AMOUNT[SHIFT_WIDTH-1:0] - shift_amount;

    barrel_shifter #(.WIDTH(RES_WIDTH), .SHIFT_WIDTH(SHIFT_WIDTH), .MODE(1'b0)) u_barrel_shifter (
        .operand_i({1'b0, rg_exp_mant}), .shift_amount(left_amount), .result_o(value_after_shift));

    logic [n-2:0] value_before_round;
    logic [MAX_SHIFT_AMOUNT-1:0] rounding_bits;
    assign {value_before_round, rounding_bits} = value_after_shift[MAX_SHIFT_AMOUNT+n-2:0];

    logic round_bit;
    logic sticky_bit;
    logic round_value;
    logic [n-2:0] value_after_round;
    assign round_bit = rounding_bits[MAX_SHIFT_AMOUNT-1];
    assign sticky_bit = |rounding_bits[MAX_SHIFT_AMOUNT-2:0];
    assign round_value = round_bit & (sticky_bit | value_before_round[0]);
    assign value_after_round = value_before_round + round_value;

    logic [n-1:0] normal_result;
    assign normal_result = sign_i ? {1'b1, ~value_after_round+1} : {1'b0, value_after_round};
    assign result_o = input_not_zero ? normal_result : '0;
endmodule

// ---------------------------------------------------------------------------
// signed maximum tree.  This is exactly equivalent to the reference
// comparator tree: for equal signs the reference compares the raw magnitude
// bits, which for two's complement equals a signed comparison; for differing
// signs it selects the positive operand, which is again the signed maximum.
// ---------------------------------------------------------------------------
module smax2 #(
    parameter int unsigned W = 7
) (
    input  logic signed [W-1:0] a,
    input  logic signed [W-1:0] b,
    output logic signed [W-1:0] m
);
    assign m = (a > b) ? a : b;
endmodule

module smax_tree #(
    parameter int unsigned N = 17,
    parameter int unsigned W = 7
) (
    input  logic signed [N*W-1:0] operands_i,
    output logic signed [W-1:0]   result_o
);
    localparam int unsigned NA = N/2;
    localparam int unsigned NB = N - NA;
    generate
        if (N == 1) begin : g_one
            assign result_o = operands_i[W-1:0];
        end else begin : g_split
            logic signed [NA*W-1:0] ops_a;
            logic signed [NB*W-1:0] ops_b;
            logic signed [W-1:0]    max_a;
            logic signed [W-1:0]    max_b;
            assign ops_a = operands_i[0     +: NA*W];
            assign ops_b = operands_i[NA*W  +: NB*W];
            smax_tree #(.N(NA), .W(W)) ua_smax_tree (
                .operands_i(ops_a), .result_o(max_a));
            smax_tree #(.N(NB), .W(W)) ub_smax_tree (
                .operands_i(ops_b), .result_o(max_b));
            smax2 #(.W(W)) u_smax2 (
                .a(max_a), .b(max_b), .m(result_o));
        end
    endgenerate
endmodule

// ---------------------------------------------------------------------------
// carry save adder tree
// ---------------------------------------------------------------------------
module fulladder (
    input  logic x, y, z,
    output logic sum, carry
);
    assign sum   = (x ^ y) ^ z;
    assign carry = ((x ^ y) & z) | (x & y);
endmodule

module counter_5to3 (
    input  logic x1, x2, x3, x4, cin,
    output logic sum, carry, cout
);
    assign sum   = x1 ^ x2 ^ x3 ^ x4 ^ cin;
    assign cout  = (x1 ^ x2) & x3 | ~(x1 ^ x2) & x1;
    assign carry = (x1 ^ x2 ^ x3 ^ x4) & cin | ~(x1 ^ x2 ^ x3 ^ x4) & x4;
endmodule

module compressor_3to2 #(
    parameter int unsigned WIDTH_I = 8,
    parameter int unsigned WIDTH_O = WIDTH_I + $clog2(3)
) (
    input  logic [3*WIDTH_I-1:0] operands_i,
    output logic [WIDTH_O-1:0]   sum_o,
    output logic [WIDTH_O-1:0]   carry_o
);
    logic [WIDTH_I-1:0] sum;
    logic [WIDTH_I-1:0] carry;
    generate
        for (genvar i = 0; i < WIDTH_I; i++) begin : g_fa
            fulladder u_fulladder (
                .x(operands_i[0*WIDTH_I + i]),
                .y(operands_i[1*WIDTH_I + i]),
                .z(operands_i[2*WIDTH_I + i]),
                .sum(sum[i]), .carry(carry[i]));
        end
    endgenerate
    assign sum_o   = sum;
    assign carry_o = {1'b0, carry, 1'b0};
endmodule

module compressor_4to2 #(
    parameter int unsigned WIDTH_I = 8,
    parameter int unsigned WIDTH_O = WIDTH_I + $clog2(4)
) (
    input  logic [4*WIDTH_I-1:0] operands_i,
    output logic [WIDTH_O-1:0]   sum_o,
    output logic [WIDTH_O-1:0]   carry_o
);
    logic [WIDTH_I-1:0] sum;
    logic [WIDTH_I:0]   cin;
    logic [WIDTH_I-1:0] cout;
    logic [WIDTH_I-1:0] carry;
    assign cin[0] = 1'b0;
    generate
        for (genvar i = 0; i < WIDTH_I; i++) begin : g_cnt
            counter_5to3 u_counter_5to3 (
                .x1(operands_i[0*WIDTH_I + i]),
                .x2(operands_i[1*WIDTH_I + i]),
                .x3(operands_i[2*WIDTH_I + i]),
                .x4(operands_i[3*WIDTH_I + i]),
                .cin(cin[i]),
                .sum(sum[i]), .carry(carry[i]), .cout(cout[i]));
            assign cin[i+1] = cout[i];
        end
    endgenerate
    logic [1:0] carry_temp;
    assign sum_o = sum;
    assign carry_temp = carry[WIDTH_I-1] + cin[WIDTH_I];
    assign carry_o = {carry_temp, carry[WIDTH_I-2:0], 1'b0};
endmodule

module csa_tree #(
    parameter int unsigned N = 8,
    parameter int unsigned WIDTH_I = 8,
    parameter int unsigned WIDTH_O = WIDTH_I + $clog2(N)
) (
    input  logic [N*WIDTH_I-1:0] operands_i,
    output logic [WIDTH_O-1:0]   sum_o,
    output logic [WIDTH_O-1:0]   carry_o
);
    localparam int unsigned N_A = N/2;
    localparam int unsigned N_B = N - N_A;
    generate
        if (N == 1) begin : g_one
            assign sum_o   = operands_i[0 +: WIDTH_I];
            assign carry_o = '0;
        end else if (N == 2) begin : g_two
            assign sum_o   = operands_i[0 +: WIDTH_I];
            assign carry_o = operands_i[WIDTH_I +: WIDTH_I];
        end else if (N == 3) begin : g_three
            compressor_3to2 #(.WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O)) u_c32 (
                .operands_i(operands_i), .sum_o(sum_o), .carry_o(carry_o));
        end else if (N == 4) begin : g_four
            compressor_4to2 #(.WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O)) u_c42 (
                .operands_i(operands_i), .sum_o(sum_o), .carry_o(carry_o));
        end else begin : g_split
            logic [N_A*WIDTH_I-1:0] operands_i_A;
            logic [N_B*WIDTH_I-1:0] operands_i_B;
            logic [WIDTH_O-1:0] sum_o_A, sum_o_B, carry_o_A, carry_o_B;
            assign operands_i_A = operands_i[0     +: N_A*WIDTH_I];
            assign operands_i_B = operands_i[N_A*WIDTH_I +: N_B*WIDTH_I];
            csa_tree #(.N(N_A), .WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O)) ua_csa_tree (
                .operands_i(operands_i_A), .sum_o(sum_o_A), .carry_o(carry_o_A));
            csa_tree #(.N(N_B), .WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O)) ub_csa_tree (
                .operands_i(operands_i_B), .sum_o(sum_o_B), .carry_o(carry_o_B));
            logic [4*WIDTH_O-1:0] operands_i_C;
            assign operands_i_C = {sum_o_A, carry_o_A, sum_o_B, carry_o_B};
            compressor_4to2 #(.WIDTH_I(WIDTH_O), .WIDTH_O(WIDTH_O)) uc_c42 (
                .operands_i(operands_i_C), .sum_o(sum_o), .carry_o(carry_o));
        end
    endgenerate
endmodule

// ---------------------------------------------------------------------------
// top level
// ---------------------------------------------------------------------------
module pdpu_top_pipelined #(
    parameter int unsigned N           = 16,
    parameter int unsigned n_i         = 8,
    parameter int unsigned es_i        = 2,
    parameter int unsigned n_o         = 16,
    parameter int unsigned es_o        = 2,
    parameter int unsigned ALIGN_WIDTH = 14
) (
    input  logic             clk,
    input  logic [N*n_i-1:0] operands_a,
    input  logic [N*n_i-1:0] operands_b,
    input  logic [n_o-1:0]   acc,
    output logic [n_o-1:0]   result_o
);
    localparam int unsigned EXP_WIDTH_I  = $clog2(n_i-1) + es_i;              // 5
    localparam int unsigned MANT_WIDTH_I = n_i - es_i - 3;                   // 3
    localparam int unsigned EXP_WIDTH_O  = $clog2(n_o-1) + es_o;             // 6
    localparam int unsigned MANT_WIDTH_O = n_o - es_o - 3;                   // 11
    localparam int unsigned EXP_WIDTH    = (EXP_WIDTH_I+1 > EXP_WIDTH_O) ?
                                            EXP_WIDTH_I+1 : EXP_WIDTH_O;     // 6
    localparam int unsigned EWI  = EXP_WIDTH_I + 1;                          // 6
    localparam int unsigned EWO  = EXP_WIDTH_O + 1;                          // 7
    localparam int unsigned EW   = EXP_WIDTH + 1;                            // 7
    localparam int unsigned MW_I = MANT_WIDTH_I + 1;                         // 4
    localparam int unsigned MW_O = MANT_WIDTH_O + 1;                         // 12
    localparam int unsigned MUL_WIDTH = 2*MW_I;                              // 8
    localparam int unsigned CARRY_WIDTH = $clog2(N+1);                       // 5
    localparam int unsigned SUM_WIDTH = ALIGN_WIDTH + CARRY_WIDTH;           // 19
    localparam int unsigned SW   = SUM_WIDTH + 1;                            // 20
    localparam int unsigned SHIFT_WIDTH = $clog2(ALIGN_WIDTH+1);             // 4
    localparam int unsigned NM1  = N + 1;                                    // 17

    // =====================================================================
    // Stage 0 -> 1 : posit decoding, exponent addition
    // =====================================================================
    logic [N-1:0] signs_a, signs_b;
    logic [N*EWI-1:0] rg_exp_a, rg_exp_b;
    logic [N*MW_I-1:0] mants_norm_a, mants_norm_b;
    logic sign_acc;
    logic signed [EWO-1:0] rg_exp_acc;
    logic [MW_O-1:0] mant_norm_acc;

    generate
        for (genvar i = 0; i < N; i++) begin : g_dec
            posit_decoder #(.n(n_i), .es(es_i)) ua_posit_decoder (
                .operand_i(operands_a[i*n_i +: n_i]),
                .sign_o(signs_a[i]),
                .rg_exp_o(rg_exp_a[i*EWI +: EWI]),
                .mant_norm_o(mants_norm_a[i*MW_I +: MW_I]));
            posit_decoder #(.n(n_i), .es(es_i)) ub_posit_decoder (
                .operand_i(operands_b[i*n_i +: n_i]),
                .sign_o(signs_b[i]),
                .rg_exp_o(rg_exp_b[i*EWI +: EWI]),
                .mant_norm_o(mants_norm_b[i*MW_I +: MW_I]));
        end
    endgenerate

    posit_decoder #(.n(n_o), .es(es_o)) uc_posit_decoder (
        .operand_i(acc), .sign_o(sign_acc),
        .rg_exp_o(rg_exp_acc), .mant_norm_o(mant_norm_acc));

    logic [NM1-1:0] signs;
    assign signs = {sign_acc, signs_a ^ signs_b};

    logic signed [N*EW-1:0] rg_exp_c;
    generate
        for (genvar m = 0; m < N; m++) begin : g_expsum
            assign rg_exp_c[m*EW +: EW] =
                $signed(rg_exp_a[m*EWI +: EWI]) + $signed(rg_exp_b[m*EWI +: EWI]);
        end
    endgenerate

    logic [NM1-1:0] pipe1_signs;
    logic signed [N*EW-1:0] pipe1_rg_exp_c;
    logic signed [EWO-1:0] pipe1_rg_exp_acc;
    logic [N*MW_I-1:0] pipe1_mants_norm_a, pipe1_mants_norm_b;
    logic [MW_O-1:0] pipe1_mant_norm_acc;

    always_ff @(posedge clk) begin
        pipe1_signs         <= signs;
        pipe1_rg_exp_c      <= rg_exp_c;
        pipe1_rg_exp_acc    <= rg_exp_acc;
        pipe1_mants_norm_a  <= mants_norm_a;
        pipe1_mants_norm_b  <= mants_norm_b;
        pipe1_mant_norm_acc <= mant_norm_acc;
    end

    // =====================================================================
    // Stage 1 -> 2 : mantissa multiplication (exact 4x4), exponent maximum
    // =====================================================================
    // The reference Booth multiplier produces sum/carry whose 8-bit sum equals
    // the exact product, so a direct multiply is bit-identical.
    logic [N*MUL_WIDTH-1:0] mants_norm_c;
    generate
        for (genvar j = 0; j < N; j++) begin : g_mul
            assign mants_norm_c[j*MUL_WIDTH +: MUL_WIDTH] =
                pipe1_mants_norm_a[j*MW_I +: MW_I] * pipe1_mants_norm_b[j*MW_I +: MW_I];
        end
    endgenerate

    logic signed [NM1*EW-1:0] rg_exp_items;
    generate
        for (genvar u = 0; u < N; u++) begin : g_items
            assign rg_exp_items[u*EW +: EW] = pipe1_rg_exp_c[u*EW +: EW];
        end
    endgenerate
    assign rg_exp_items[N*EW +: EW] = $signed(pipe1_rg_exp_acc);

    logic signed [EW-1:0] rg_exp_max;
    smax_tree #(.N(NM1), .W(EW)) u_smax_tree (
        .operands_i(rg_exp_items), .result_o(rg_exp_max));

    logic [NM1-1:0] pipe2_signs;
    logic signed [NM1*EW-1:0] pipe2_rg_exp_items;
    logic signed [EW-1:0] pipe2_rg_exp_max;
    logic [N*MUL_WIDTH-1:0] pipe2_mants_norm_c;
    logic [MW_O-1:0] pipe2_mant_norm_acc;

    always_ff @(posedge clk) begin
        pipe2_signs         <= pipe1_signs;
        pipe2_rg_exp_items  <= rg_exp_items;
        pipe2_rg_exp_max    <= rg_exp_max;
        pipe2_mants_norm_c  <= mants_norm_c;
        pipe2_mant_norm_acc <= pipe1_mant_norm_acc;
    end

    // =====================================================================
    // Stage 2 -> 3 : alignment
    // =====================================================================
    logic [NM1*ALIGN_WIDTH-1:0] product, product_shifted;
    generate
        if (ALIGN_WIDTH > MUL_WIDTH) begin : g_psh
            for (genvar k = 0; k < N; k++) begin : g_lane
                assign product[k*ALIGN_WIDTH +: ALIGN_WIDTH] =
                    pipe2_mants_norm_c[k*MUL_WIDTH +: MUL_WIDTH] << (ALIGN_WIDTH-MUL_WIDTH);
            end
        end else begin : g_psh2
            for (genvar k = 0; k < N; k++) begin : g_lane
                assign product[k*ALIGN_WIDTH +: ALIGN_WIDTH] =
                    pipe2_mants_norm_c[k*MUL_WIDTH +: MUL_WIDTH] >> (MUL_WIDTH-ALIGN_WIDTH);
            end
        end
    endgenerate

    generate
        if (ALIGN_WIDTH > MANT_WIDTH_O+2) begin : g_accs
            assign product[N*ALIGN_WIDTH +: ALIGN_WIDTH] =
                pipe2_mant_norm_acc << (ALIGN_WIDTH-MANT_WIDTH_O-2);
        end else begin : g_accs2
            assign product[N*ALIGN_WIDTH +: ALIGN_WIDTH] =
                pipe2_mant_norm_acc >> (MANT_WIDTH_O+2-ALIGN_WIDTH);
        end
    endgenerate

    logic [NM1*EW-1:0] rg_exp_diff;
    logic [NM1*SHIFT_WIDTH-1:0] shift_amount;
    generate
        for (genvar z = 0; z < NM1; z++) begin : g_diff
            assign rg_exp_diff[z*EW +: EW] =
                $unsigned(pipe2_rg_exp_max - pipe2_rg_exp_items[z*EW +: EW]);
        end
        if (EW > SHIFT_WIDTH) begin : g_clip
            for (genvar s = 0; s < NM1; s++) begin : g_shamt
                assign shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH] =
                    (|rg_exp_diff[s*EW+SHIFT_WIDTH +: EW-SHIFT_WIDTH]) ?
                        ALIGN_WIDTH[SHIFT_WIDTH-1:0] :
                        rg_exp_diff[s*EW +: SHIFT_WIDTH];
            end
        end else begin : g_noclip
            for (genvar s = 0; s < NM1; s++) begin : g_shamt
                assign shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH] =
                    rg_exp_diff[s*EW +: SHIFT_WIDTH];
            end
        end
    endgenerate

    generate
        for (genvar s = 0; s < NM1; s++) begin : g_bshift
            barrel_shifter #(.WIDTH(ALIGN_WIDTH), .SHIFT_WIDTH(SHIFT_WIDTH), .MODE(1'b1)) u_bs (
                .operand_i(product[s*ALIGN_WIDTH +: ALIGN_WIDTH]),
                .shift_amount(shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH]),
                .result_o(product_shifted[s*ALIGN_WIDTH +: ALIGN_WIDTH]));
        end
    endgenerate

    // Two's complement accumulation identity (mod 2^SW):
    //   sum of (sign ? -m : m)  ==  sum of (m XOR sign) + popcount(sign)
    // so only a cheap XOR is needed before the adder tree; the popcount is a
    // tiny extra operand.  The reference carry-save tree computes the operand
    // sum modulo 2^SW (every truncated carry bit has weight 2^SW).
    logic [NM1*SW-1:0] mantissa_x;
    generate
        for (genvar y = 0; y < NM1; y++) begin : g_xor
            assign mantissa_x[y*SW +: SW] =
                {{(SW-ALIGN_WIDTH){pipe2_signs[y]}},
                 (product_shifted[y*ALIGN_WIDTH +: ALIGN_WIDTH] ^
                  {ALIGN_WIDTH{pipe2_signs[y]}})};
        end
    endgenerate

    logic [NM1*SW-1:0] pipe3_mantissa_x;
    logic [NM1-1:0] pipe3_signs;
    logic signed [EW-1:0] pipe3_rg_exp_max;

    always_ff @(posedge clk) begin
        pipe3_mantissa_x <= mantissa_x;
        pipe3_signs      <= pipe2_signs;
        pipe3_rg_exp_max <= pipe2_rg_exp_max;
    end

    // =====================================================================
    // Stage 3 -> 4 : carry-save accumulation (mod 2^SW, bit-exact)
    // =====================================================================
    // population count of the 17 sign bits
    logic [9*2-1:0] pc1;
    logic [5*3-1:0] pc2;
    logic [3*4-1:0] pc3;
    logic [2*5-1:0] pc4;
    logic [4:0]     sign_count;
    generate
        for (genvar i = 0; i < 8; i++) begin : g_pc1
            assign pc1[i*2 +: 2] = {1'b0, pipe3_signs[2*i]} + {1'b0, pipe3_signs[2*i+1]};
        end
    endgenerate
    assign pc1[8*2 +: 2] = {1'b0, pipe3_signs[16]};
    generate
        for (genvar i = 0; i < 4; i++) begin : g_pc2
            assign pc2[i*3 +: 3] = {1'b0, pc1[2*i +: 2]} + {1'b0, pc1[2*i+2 +: 2]};
        end
    endgenerate
    assign pc2[4*3 +: 3] = {1'b0, pc1[8*2 +: 2]};
    assign pc3[0*4 +: 4] = {1'b0, pc2[0*3 +: 3]} + {1'b0, pc2[1*3 +: 3]};
    assign pc3[1*4 +: 4] = {1'b0, pc2[2*3 +: 3]} + {1'b0, pc2[3*3 +: 3]};
    assign pc3[2*4 +: 4] = {1'b0, pc2[4*3 +: 3]};
    assign pc4[0*5 +: 5] = {1'b0, pc3[0*4 +: 4]} + {1'b0, pc3[1*4 +: 4]};
    assign pc4[1*5 +: 5] = {1'b0, pc3[2*4 +: 4]};
    assign sign_count = pc4[0 +: 5] + pc4[5 +: 5];

    logic [SW-1:0] csa_sum, csa_carry;
    logic [(NM1+1)*SW-1:0] csa_operands;
    assign csa_operands = {{(SW-5){1'b0}}, sign_count, pipe3_mantissa_x};

    csa_tree #(.N(NM1+1), .WIDTH_I(SW), .WIDTH_O(SW)) u_csa_tree (
        .operands_i(csa_operands), .sum_o(csa_sum), .carry_o(csa_carry));

    logic [SW-1:0] sum_result;
    assign sum_result = csa_sum + csa_carry;

    logic [SW-1:0] pipe4_sum_result;
    logic signed [EW-1:0] pipe4_rg_exp_max;

    always_ff @(posedge clk) begin
        pipe4_sum_result <= sum_result;
        pipe4_rg_exp_max <= pipe3_rg_exp_max;
    end

    // =====================================================================
    // Stage 4 -> 5 : normalization, exponent adjustment, sticky
    // =====================================================================
    logic final_sign;
    logic [SUM_WIDTH-1:0] sum_c;
    assign final_sign = pipe4_sum_result[SUM_WIDTH];
    assign sum_c = final_sign ? (~pipe4_sum_result + 1) : pipe4_sum_result[SUM_WIDTH-1:0];

    logic signed [EXP_WIDTH:0] rg_exp_adjust;
    logic signed [EXP_WIDTH:0] final_rg_exp;
    logic [SUM_WIDTH-1:0] sum_norm;

    mantissa_norm #(.WIDTH(SUM_WIDTH), .EXP_WIDTH(EXP_WIDTH),
                    .DECIMAL_POINT(CARRY_WIDTH+2)) u_mantissa_norm (
        .operand_i(sum_c), .exp_adjust(rg_exp_adjust), .result_o(sum_norm));

    assign final_rg_exp = pipe4_rg_exp_max + rg_exp_adjust;

    logic [MANT_WIDTH_O+2:0] final_mant;
    if (SUM_WIDTH > MANT_WIDTH_O+3) begin : g_sticky
        logic [SUM_WIDTH-MANT_WIDTH_O-3:0] sticky_bits;
        logic sticky_bit;
        assign sticky_bits = sum_norm[SUM_WIDTH-MANT_WIDTH_O-3:0];
        assign sticky_bit = |sticky_bits;
        assign final_mant = {sum_norm[SUM_WIDTH-1:SUM_WIDTH-MANT_WIDTH_O-2], sticky_bit};
    end else begin : g_nosticky
        assign final_mant = sum_norm << (MANT_WIDTH_O+3-SUM_WIDTH);
    end

    logic pipe5_final_sign;
    logic signed [EXP_WIDTH:0] pipe5_final_rg_exp;
    logic [MANT_WIDTH_O+2:0] pipe5_final_mant;

    always_ff @(posedge clk) begin
        pipe5_final_sign   <= final_sign;
        pipe5_final_rg_exp <= final_rg_exp;
        pipe5_final_mant   <= final_mant;
    end

    // =====================================================================
    // Stage 5 -> output : posit encoder
    // =====================================================================
    posit_encoder #(.n(n_o), .es(es_o), .EXP_WIDTH(EXP_WIDTH),
                    .MANT_WIDTH(MANT_WIDTH_O+2)) u_posit_encoder (
        .sign_i(pipe5_final_sign),
        .rg_exp_i(pipe5_final_rg_exp),
        .mant_norm_i(pipe5_final_mant),
        .result_o(result_o));
endmodule
