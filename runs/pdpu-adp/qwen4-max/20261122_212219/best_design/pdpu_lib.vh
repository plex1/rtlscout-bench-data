// Shared submodules for PDPU variants (packages, decoders, encoder, helpers)
package pdpu_pkg;
    function automatic int maximum(int a, int b);
        maximum = (a > b) ? a : b;
    endfunction
    function automatic integer clog2(input integer n);
        begin
            n = n-1;
            for(clog2=0; n>0; clog2=clog2+1)
                n = n>>1;
        end
    endfunction
endpackage

package cf_math_pkg;
    function automatic integer clog(input integer n);
        begin
            n = n-1;
            for(clog=0; n>0; clog=clog+1)
                n = n>>1;
        end
    endfunction
    function automatic integer unsigned idx_width (input integer unsigned num_idx);
        idx_width = (num_idx > 32'd1) ? $unsigned(clog(num_idx)) : 32'd1;
    endfunction
endpackage

module max4 #(
    parameter int unsigned W = 7
)(
    input logic signed [W-1:0] a, b, c, d,
    output logic signed [W-1:0] m
);
    logic [W-1:0] ua, ub, uc, ud;
    assign ua = {~a[W-1], a[W-2:0]};
    assign ub = {~b[W-1], b[W-2:0]};
    assign uc = {~c[W-1], c[W-2:0]};
    assign ud = {~d[W-1], d[W-2:0]};
    logic ab, ac, ad, bc, bd, cd;
    assign ab = ua >= ub;
    assign ac = ua >= uc;
    assign ad = ua >= ud;
    assign bc = ub >= uc;
    assign bd = ub >= ud;
    assign cd = uc >= ud;
    always_comb begin
        if (ab && ac && ad)      m = a;
        else if (bc && bd)       m = b;
        else if (cd)             m = c;
        else                     m = d;
    end
endmodule

module max2 #(
    parameter int unsigned W = 7
)(
    input logic signed [W-1:0] a, b,
    output logic signed [W-1:0] m
);
    logic [W-1:0] ua, ub;
    assign ua = {~a[W-1], a[W-2:0]};
    assign ub = {~b[W-1], b[W-2:0]};
    assign m = (ua >= ub) ? a : b;
endmodule

module ks_adder #(
    parameter int unsigned W = 20,
    parameter int unsigned L = pdpu_pkg::clog2(W)
)(
    input logic [W-1:0] a,
    input logic [W-1:0] b,
    output logic [W-1:0] s
);
    logic [W-1:0] g [0:L];
    logic [W-1:0] p [0:L];
    assign g[0] = a & b;
    assign p[0] = a ^ b;
    generate
        genvar l, i;
        for (l = 1; l <= L; l++) begin : g_levels
            for (i = 0; i < W; i++) begin : g_bits
                if (i >= (1 << (l-1))) begin : g_has
                    assign g[l][i] = g[l-1][i] | (p[l-1][i] & g[l-1][i-(1<<(l-1))]);
                    assign p[l][i] = p[l-1][i] & p[l-1][i-(1<<(l-1))];
                end else begin : g_no
                    assign g[l][i] = g[l-1][i];
                    assign p[l][i] = p[l-1][i];
                end
            end
        end
        for (i = 0; i < W; i++) begin : g_sum
            if (i == 0) begin : g_lsb
                assign s[i] = p[0][i];
            end else begin : g_rest
                assign s[i] = p[0][i] ^ g[L][i-1];
            end
        end
    endgenerate
endmodule

// KS adder computing a + b + 2 (mod 2^W)
module ks_adder_p2 #(
    parameter int unsigned W = 20,
    parameter int unsigned L = pdpu_pkg::clog2(W)
)(
    input logic [W-1:0] a,
    input logic [W-1:0] b,
    output logic [W-1:0] s
);
    logic [W-1:0] g [0:L];
    logic [W-1:0] p [0:L];
    generate
        genvar j;
        for (j = 0; j < W; j++) begin : g_init
            if (j == 1) begin : g_inj
                assign g[0][j] = a[j] | b[j];
                assign p[0][j] = ~(a[j] ^ b[j]);
            end else begin : g_norm
                assign g[0][j] = a[j] & b[j];
                assign p[0][j] = a[j] ^ b[j];
            end
        end
        genvar l, i;
        for (l = 1; l <= L; l++) begin : g_levels
            for (i = 0; i < W; i++) begin : g_bits
                if (i >= (1 << (l-1))) begin : g_has
                    assign g[l][i] = g[l-1][i] | (p[l-1][i] & g[l-1][i-(1<<(l-1))]);
                    assign p[l][i] = p[l-1][i] & p[l-1][i-(1<<(l-1))];
                end else begin : g_no
                    assign g[l][i] = g[l-1][i];
                    assign p[l][i] = p[l-1][i];
                end
            end
        end
        for (i = 0; i < W; i++) begin : g_sum
            if (i == 0) begin : g_lsb
                assign s[i] = p[0][i];
            end else begin : g_rest
                assign s[i] = p[0][i] ^ g[L][i-1];
            end
        end
    endgenerate
endmodule

module barrel_shifter #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned SHIFT_WIDTH = 3,
    parameter bit MODE = 1'b0
)(
    input logic [WIDTH-1:0] operand_i,
    input logic [SHIFT_WIDTH-1:0] shift_amount,
    output logic [WIDTH-1:0] result_o
);
    logic [SHIFT_WIDTH-1:0][WIDTH-1:0] temp_results;
    assign temp_results[SHIFT_WIDTH-1] = operand_i;
    generate
        genvar i;
        if(MODE==1'b0) begin
            for(i=SHIFT_WIDTH-1;i>0;i--) begin
                assign temp_results[i-1] = shift_amount[i] ? temp_results[i]<<(2**i) : temp_results[i];
            end
            assign result_o = shift_amount[0] ? temp_results[0]<<1 : temp_results;
        end
        else begin
            for(i=SHIFT_WIDTH-1;i>0;i--) begin
                assign temp_results[i-1] = shift_amount[i] ? temp_results[i]>>(2**i) : temp_results[i];
            end
            assign result_o = shift_amount[0] ? temp_results[0]>>1 : temp_results;
        end
    endgenerate
endmodule

module lzc #(
  parameter int unsigned WIDTH = 2,
  parameter bit          MODE  = 1'b0,
  parameter int unsigned CNT_WIDTH = cf_math_pkg::idx_width(WIDTH)
) (
  input  logic [WIDTH-1:0]     in_i,
  output logic [CNT_WIDTH-1:0] cnt_o,
  output logic                 empty_o
);
  if (WIDTH == 1) begin : gen_degenerate_lzc
    assign cnt_o[0] = !in_i[0];
    assign empty_o = !in_i[0];
  end else begin : gen_lzc
    localparam int unsigned NumLevels = cf_math_pkg::clog(WIDTH);
    logic [WIDTH*NumLevels-1:0] index_lut;
    logic [2**NumLevels-1:0] sel_nodes;
    logic [(2**NumLevels)*NumLevels-1:0] index_nodes;
    logic [WIDTH-1:0] in_tmp;
    always_comb begin : flip_vector
      for (int unsigned i = 0; i < WIDTH; i++) begin
        in_tmp[i] = (MODE) ? in_i[WIDTH-1-i] : in_i[i];
      end
    end
    for (genvar j = 0; $unsigned(j) < WIDTH; j++) begin : g_index_lut
      assign index_lut[(j)*NumLevels +: NumLevels] = ($unsigned(j));
    end
    for (genvar level = 0; $unsigned(level) < NumLevels; level++) begin : g_levels
      if ($unsigned(level) == NumLevels - 1) begin : g_last_level
        for (genvar k = 0; k < 2 ** level; k++) begin : g_level
          if ($unsigned(k) * 2 < WIDTH - 1) begin : g_reduce
            assign sel_nodes[2 ** level - 1 + k] = in_tmp[k * 2] | in_tmp[k * 2 + 1];
            assign index_nodes[(2 ** level - 1 + k)*NumLevels +: NumLevels] = (in_tmp[k * 2] == 1'b1)
              ? index_lut[(k * 2)*NumLevels +: NumLevels] :
                index_lut[(k * 2 + 1)*NumLevels +: NumLevels];
          end
          if ($unsigned(k) * 2 == WIDTH - 1) begin : g_base
            assign sel_nodes[2 ** level - 1 + k] = in_tmp[k * 2];
            assign index_nodes[(2 ** level - 1 + k)*NumLevels +: NumLevels] = index_lut[(k * 2)*NumLevels +: NumLevels];
          end
          if ($unsigned(k) * 2 > WIDTH - 1) begin : g_out_of_range
            assign sel_nodes[2 ** level - 1 + k] = 1'b0;
            assign index_nodes[(2 ** level - 1 + k)*NumLevels +: NumLevels] = '0;
          end
        end
      end else begin : g_not_last_level
        for (genvar l = 0; l < 2 ** level; l++) begin : g_level
          assign sel_nodes[2 ** level - 1 + l] =
              sel_nodes[2 ** (level + 1) - 1 + l * 2] | sel_nodes[2 ** (level + 1) - 1 + l * 2 + 1];
          assign index_nodes[(2 ** level - 1 + l)*NumLevels +: NumLevels] = (sel_nodes[2 ** (level + 1) - 1 + l * 2] == 1'b1)
            ? index_nodes[(2 ** (level + 1) - 1 + l * 2)*NumLevels +: NumLevels] :
              index_nodes[(2 ** (level + 1) - 1 + l * 2 + 1)*NumLevels +: NumLevels];
        end
      end
    end
    assign cnt_o = NumLevels > $unsigned(0) ? index_nodes[(0)*NumLevels +: NumLevels] : {(cf_math_pkg::clog(WIDTH)) {1'b0}};
    assign empty_o = NumLevels > $unsigned(0) ? ~sel_nodes[0] : ~(|in_i);
  end : gen_lzc
endmodule : lzc

module mantissa_norm #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned EXP_WIDTH = 3,
    parameter int unsigned DECIMAL_POINT = 3
)(
    input logic [WIDTH-1:0] operand_i,
    output logic signed [EXP_WIDTH:0] exp_adjust,
    output logic [WIDTH-1:0] result_o
);
    localparam int unsigned LZC_WIDTH = pdpu_pkg::clog2(WIDTH);
    logic [LZC_WIDTH-1:0] leading_zero_count;
    logic lzc_zeroes;
    lzc #(.WIDTH(WIDTH), .MODE(1'b1)) u_lzc (
        .in_i(operand_i), .cnt_o(leading_zero_count), .empty_o(lzc_zeroes)
    );
    always_comb begin
        if(lzc_zeroes) begin
            exp_adjust = '0;
        end
        else if(leading_zero_count <= DECIMAL_POINT - 1) begin
            exp_adjust = DECIMAL_POINT - leading_zero_count - 1;
        end
        else begin
            exp_adjust = -$signed(leading_zero_count - DECIMAL_POINT + 1);
        end
    end
    barrel_shifter #(
        .WIDTH(WIDTH), .SHIFT_WIDTH(LZC_WIDTH), .MODE(1'b0)
    ) u_barrel_shifter (
        .operand_i(operand_i), .shift_amount(leading_zero_count), .result_o(result_o)
    );
endmodule

module posit_decoder #(
    parameter int unsigned n = 16,
    parameter int unsigned es = 1,
    parameter int unsigned nd = pdpu_pkg::clog2(n-1),
    parameter int unsigned EXP_WIDTH = nd+es,
    parameter int unsigned MANT_WIDTH = n-es-3
)(
    input logic [n-1:0] operand_i,
    output logic sign_o,
    output logic signed [EXP_WIDTH:0] rg_exp_o,
    output logic [MANT_WIDTH:0] mant_norm_o
);
    localparam int unsigned VW = n-1;
    localparam int unsigned VL = pdpu_pkg::clog2(VW);
    logic sign;
    logic [VW-1:0] operand_value;
    assign sign = operand_i[n-1];

    logic [VW-1:0] xv;
    assign xv = operand_i[n-2:0];
    logic [VW-1:0] por [0:VL];
    assign por[0] = xv;
    generate
        genvar l, b;
        for (l = 1; l <= VL; l++) begin : g_or_levels
            for (b = 0; b < VW; b++) begin : g_or_bits
                if (b >= (1 << (l-1))) begin : g_has
                    assign por[l][b] = por[l-1][b] | por[l-1][b-(1<<(l-1))];
                end else begin : g_no
                    assign por[l][b] = por[l-1][b];
                end
            end
        end
        genvar q;
        for (q = 0; q < VW; q++) begin : g_neg
            if (q == 0) begin : g_lsb
                assign operand_value[q] = xv[q];
            end else begin : g_rest
                assign operand_value[q] = sign ? (xv[q] ^ por[VL][q-1]) : xv[q];
            end
        end
    endgenerate

    logic regS;
    logic [n-2:0] lzc_operand;
    logic [nd-1:0] leading_zero_count;
    logic lzc_zeroes;
    assign regS = operand_value[n-2];
    assign lzc_operand = regS ? (~operand_value) : operand_value;
    lzc #(.WIDTH(n-1), .MODE(1'b1)) u_lzc (
        .in_i(lzc_operand), .cnt_o(leading_zero_count), .empty_o(lzc_zeroes)
    );
    logic [nd-1:0] runlength;
    logic [nd-1:0] regime_bits;
    logic signed [nd:0] regime_k;
    assign runlength = lzc_zeroes ? (n-1) : leading_zero_count;
    assign regime_bits = lzc_zeroes ? (n-1) : (leading_zero_count+1);
    assign regime_k = regS ? ({1'b0,runlength-1}) : ({1'b1,~runlength+1});

    logic [n-2:0] op_no_rg;
    barrel_shifter #(
        .WIDTH(n-1), .SHIFT_WIDTH(nd), .MODE(1'b0)
    ) u_barrel_shifter (
        .operand_i(operand_value), .shift_amount(regime_bits), .result_o(op_no_rg)
    );
    assign sign_o = sign;
    logic [es:0] exp;
    if(es==0) begin
        assign exp = 0;
    end
    else begin
        assign exp = op_no_rg[n-2:n-2-es+1];
    end
    assign rg_exp_o = regime_k << es | exp;
    logic implicit_bit;
    assign implicit_bit = |operand_i[n-2:0];
    assign mant_norm_o = {implicit_bit, op_no_rg[n-2-es:2]};
endmodule

module posit_encoder #(
    parameter int unsigned n = 16,
    parameter int unsigned es = 1,
    parameter int unsigned nd = pdpu_pkg::clog2(n-1),
    parameter int unsigned EXP_WIDTH = nd+es,
    parameter int unsigned MANT_WIDTH = n-es-3
) (
    input logic sign_i,
    input logic signed [EXP_WIDTH:0] rg_exp_i,
    input logic [MANT_WIDTH:0] mant_norm_i,
    output logic [n-1:0] result_o
);
    logic input_not_zero;
    assign input_not_zero = mant_norm_i[MANT_WIDTH];

    logic signed [EXP_WIDTH-es:0] regime_k;
    logic signed [es:0] exp;
    assign regime_k = rg_exp_i[EXP_WIDTH:es];
    if(es==0) begin
        assign exp = 0;
    end
    else begin
        assign exp = rg_exp_i[es-1:0];
    end

    logic sign_k;
    logic [n-2:0] rg_const;
    logic [n-2:0] regime;
    assign sign_k = rg_exp_i[EXP_WIDTH];
    assign rg_const = 1;
    assign regime = sign_k ? rg_const : ~rg_const;

    logic [EXP_WIDTH-es:0] regime_bits;
    assign regime_bits = sign_k ? (~regime_k+2) : (regime_k+2);

    localparam int unsigned TEMP_WIDTH = (n-1)+es+MANT_WIDTH;
    logic [TEMP_WIDTH-1:0] rg_exp_mant;
    if(es==0) begin
        assign rg_exp_mant = {regime, mant_norm_i[MANT_WIDTH-1:0]};
    end
    else begin
        assign rg_exp_mant = {regime, exp[es-1:0], mant_norm_i[MANT_WIDTH-1:0]};
    end

    localparam int unsigned MAX_SHIFT_AMOUNT = MANT_WIDTH + es + 1;
    localparam int unsigned SHIFT_WIDTH = pdpu_pkg::clog2(MAX_SHIFT_AMOUNT+1);
    logic [SHIFT_WIDTH-1:0] shift_amount;
    assign shift_amount = (regime_bits>=n) ? MAX_SHIFT_AMOUNT : (regime_bits+(MANT_WIDTH+es-n+1));

    logic [TEMP_WIDTH+MAX_SHIFT_AMOUNT-1:0] value_before_shift, value_after_shift;
    assign value_before_shift = rg_exp_mant << MAX_SHIFT_AMOUNT;
    barrel_shifter #(
        .WIDTH(TEMP_WIDTH+MAX_SHIFT_AMOUNT), .SHIFT_WIDTH(SHIFT_WIDTH), .MODE(1'b1)
    ) u_barrel_shifter (
        .operand_i(value_before_shift), .shift_amount(shift_amount), .result_o(value_after_shift)
    );

    logic [n-2:0] value_before_round;
    logic [MAX_SHIFT_AMOUNT-1:0] rounding_bits;
    assign {value_before_round,rounding_bits} = value_after_shift[MAX_SHIFT_AMOUNT+n-2:0];

    logic round_bit;
    logic sticky_bit;
    logic round_value;
    logic [n-2:0] value_after_round;
    assign round_bit = rounding_bits[MAX_SHIFT_AMOUNT-1];
    assign sticky_bit = |rounding_bits[MAX_SHIFT_AMOUNT-2:0];
    assign round_value = round_bit & (sticky_bit | value_before_round[0]);

    localparam int unsigned RW = n-1;
    localparam int unsigned RL = pdpu_pkg::clog2(RW);
    logic [RW-1:0] pand [0:RL];
    assign pand[0] = value_before_round;
    generate
        genvar l, b;
        for (l = 1; l <= RL; l++) begin : g_and_levels
            for (b = 0; b < RW; b++) begin : g_and_bits
                if (b >= (1 << (l-1))) begin : g_has
                    assign pand[l][b] = pand[l-1][b] & pand[l-1][b-(1<<(l-1))];
                end else begin : g_no
                    assign pand[l][b] = pand[l-1][b];
                end
            end
        end
    endgenerate
    logic [RW-1:0] inc_bits;
    generate
        genvar q;
        for (q = 0; q < RW; q++) begin : g_inc
            if (q == 0) begin : g_lsb
                assign inc_bits[q] = value_before_round[q] ^ round_value;
            end else begin : g_rest
                assign inc_bits[q] = value_before_round[q] ^ (round_value & pand[RL][q-1]);
            end
        end
    endgenerate
    assign value_after_round = inc_bits;

    logic [RW-1:0] porl [0:RL];
    assign porl[0] = value_after_round;
    generate
        genvar l2, b2;
        for (l2 = 1; l2 <= RL; l2++) begin : g_or_levels
            for (b2 = 0; b2 < RW; b2++) begin : g_or_bits
                if (b2 >= (1 << (l2-1))) begin : g_has
                    assign porl[l2][b2] = porl[l2-1][b2] | porl[l2-1][b2-(1<<(l2-1))];
                end else begin : g_no
                    assign porl[l2][b2] = porl[l2-1][b2];
                end
            end
        end
    endgenerate
    logic [RW-1:0] neg_bits;
    generate
        genvar q2;
        for (q2 = 0; q2 < RW; q2++) begin : g_neg
            if (q2 == 0) begin : g_lsb
                assign neg_bits[q2] = value_after_round[q2];
            end else begin : g_rest
                assign neg_bits[q2] = value_after_round[q2] ^ porl[RL][q2-1];
            end
        end
    endgenerate

    logic [n-1:0] normal_result;
    assign normal_result = sign_i ? {1'b1,neg_bits} : {1'b0,value_after_round};
    assign result_o = input_not_zero ? normal_result : '0;
endmodule
