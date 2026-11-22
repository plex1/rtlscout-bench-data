// Optimized CV32E40P ALU - v6: lane-masked barrel shifters, merged result groups
module cv32e40p_alu
(
    input logic               clk,
    input logic               rst_n,
    input logic               enable_i,
    input logic [ 6:0] operator_i,
    input logic        [31:0] operand_a_i,
    input logic        [31:0] operand_b_i,
    input logic        [31:0] operand_c_i,
    input logic [1:0] vector_mode_i,
    input logic [4:0] bmask_a_i,
    input logic [4:0] bmask_b_i,
    input logic [1:0] imm_vec_ext_i,
    input logic       is_clpx_i,
    input logic       is_subrot_i,
    input logic [1:0] clpx_shift_i,
    output logic [31:0] result_o,
    output logic        comparison_result_o,
    output logic ready_o,
    input  logic ex_ready_i
);

  localparam logic [6:0] ALU_ADD = 7'b0011000, ALU_SUB = 7'b0011001,
      ALU_ADDU = 7'b0011010, ALU_SUBU = 7'b0011011,
      ALU_ADDR = 7'b0011100, ALU_SUBR = 7'b0011101,
      ALU_ADDUR = 7'b0011110, ALU_SUBUR = 7'b0011111,
      ALU_XOR = 7'b0101111, ALU_OR = 7'b0101110, ALU_AND = 7'b0010101,
      ALU_SRA = 7'b0100100, ALU_SRL = 7'b0100101, ALU_ROR = 7'b0100110, ALU_SLL = 7'b0100111,
      ALU_BEXT = 7'b0101000, ALU_BEXTU = 7'b0101001, ALU_BINS = 7'b0101010,
      ALU_BCLR = 7'b0101011, ALU_BSET = 7'b0101100, ALU_BREV = 7'b1001001,
      ALU_FF1 = 7'b0110110, ALU_FL1 = 7'b0110111, ALU_CNT = 7'b0110100, ALU_CLB = 7'b0110101,
      ALU_EXTS = 7'b0111110, ALU_EXT = 7'b0111111,
      ALU_LTS = 7'b0000000, ALU_LTU = 7'b0000001, ALU_LES = 7'b0000100, ALU_LEU = 7'b0000101,
      ALU_GTS = 7'b0001000, ALU_GTU = 7'b0001001, ALU_GES = 7'b0001010, ALU_GEU = 7'b0001011,
      ALU_EQ = 7'b0001100, ALU_NE = 7'b0001101,
      ALU_SLTS = 7'b0000010, ALU_SLTU = 7'b0000011, ALU_SLETS = 7'b0000110, ALU_SLETU = 7'b0000111,
      ALU_ABS = 7'b0010100, ALU_CLIP = 7'b0010110, ALU_CLIPU = 7'b0010111, ALU_INS = 7'b0101101,
      ALU_MIN = 7'b0010000, ALU_MINU = 7'b0010001, ALU_MAX = 7'b0010010, ALU_MAXU = 7'b0010011,
      ALU_DIVU = 7'b0110000, ALU_DIV = 7'b0110001, ALU_REMU = 7'b0110010, ALU_REM = 7'b0110011,
      ALU_SHUF = 7'b0111010, ALU_SHUF2 = 7'b0111011, ALU_PCKLO = 7'b0111000, ALU_PCKHI = 7'b0111001;
  localparam logic [1:0] VEC_MODE32 = 2'b00, VEC_MODE16 = 2'b10, VEC_MODE8 = 2'b11;

  logic is_add, is_shift, is_div, is_bitop, is_cmp, is_minmax, is_clip, is_shufgrp;
  logic is_bextins, is_logic, is_abs, is_bclr, is_bset, is_brev, is_ins;
  assign is_add     = (operator_i[6:3] == 4'b0011);
  assign is_shift   = (operator_i[6:2] == 5'b01001);
  assign is_div     = (operator_i[6:2] == 5'b01100);
  assign is_bitop   = (operator_i[6:2] == 5'b01101);
  assign is_cmp     = (operator_i[6:4] == 3'b000);
  assign is_minmax  = (operator_i[6:2] == 5'b00100);
  assign is_clip    = (operator_i[6:1] == 6'b001011);
  assign is_shufgrp = (operator_i[6:3] == 4'b0111);
  assign is_bextins = (operator_i[6:2] == 5'b01010) & ~(operator_i[1] & operator_i[0]);
  assign is_logic   = ((operator_i[6:2] == 5'b01011) & operator_i[1]) | (operator_i == ALU_AND);
  assign is_abs     = (operator_i == ALU_ABS);
  assign is_bclr    = (operator_i == ALU_BCLR);
  assign is_bset    = (operator_i == ALU_BSET);
  assign is_brev    = (operator_i == ALU_BREV);
  assign is_ins     = (operator_i == ALU_INS);

  logic [31:0] operand_a_rev, operand_a_neg, operand_a_neg_rev, operand_b_neg;
  assign operand_a_neg = ~operand_a_i;
  assign operand_b_neg = ~operand_b_i;
  for (genvar k = 0; k < 32; k++) begin : g_rev
    assign operand_a_rev[k] = operand_a_i[31-k];
    assign operand_a_neg_rev[k] = operand_a_neg[31-k];
  end

  logic [5:0] div_shift;
  logic       div_valid;
  logic [31:0] bmask;

  // ---------------- adder ----------------
  logic        adder_op_b_negate;
  logic [31:0] adder_op_a, adder_op_b;
  logic [35:0] adder_in_a, adder_in_b;
  logic [31:0] adder_result;
  logic [36:0] adder_result_expanded;

  assign adder_op_b_negate = (is_add & operator_i[0]) | is_subrot_i;
  assign adder_op_a = is_abs ? operand_a_neg : (is_subrot_i ?
      {operand_b_i[15:0], operand_a_i[31:16]} : operand_a_i);
  assign adder_op_b = adder_op_b_negate ? (is_subrot_i ? ~{operand_a_i[15:0], operand_b_i[31:16]}
      : operand_b_neg) : operand_b_i;

  always_comb begin
    adder_in_a[0]     = 1'b1;
    adder_in_a[8:1]   = adder_op_a[7:0];
    adder_in_a[9]     = 1'b1;
    adder_in_a[17:10] = adder_op_a[15:8];
    adder_in_a[18]    = 1'b1;
    adder_in_a[26:19] = adder_op_a[23:16];
    adder_in_a[27]    = 1'b1;
    adder_in_a[35:28] = adder_op_a[31:24];
    adder_in_b[0]     = 1'b0;
    adder_in_b[8:1]   = adder_op_b[7:0];
    adder_in_b[9]     = 1'b0;
    adder_in_b[17:10] = adder_op_b[15:8];
    adder_in_b[18]    = 1'b0;
    adder_in_b[26:19] = adder_op_b[23:16];
    adder_in_b[27]    = 1'b0;
    adder_in_b[35:28] = adder_op_b[31:24];
    if (adder_op_b_negate || is_abs || (operator_i == ALU_CLIP)) begin
      adder_in_b[0] = 1'b1;
      case (vector_mode_i)
        VEC_MODE16: adder_in_b[18] = 1'b1;
        VEC_MODE8: begin
          adder_in_b[9]  = 1'b1;
          adder_in_b[18] = 1'b1;
          adder_in_b[27] = 1'b1;
        end
        default: ;
      endcase
    end else begin
      case (vector_mode_i)
        VEC_MODE16: adder_in_a[18] = 1'b0;
        VEC_MODE8: begin
          adder_in_a[9]  = 1'b0;
          adder_in_a[18] = 1'b0;
          adder_in_a[27] = 1'b0;
        end
        default: ;
      endcase
    end
  end

  skl_add #(.W(37)) main_add (
      .a({adder_in_a[35], adder_in_a}), .b({adder_in_b[35], adder_in_b}), .cin(1'b0),
      .s(adder_result_expanded), .cout());
  assign adder_result = {adder_result_expanded[35:28], adder_result_expanded[26:19],
                         adder_result_expanded[17:10], adder_result_expanded[8:1]};

  // ---------------- rounding ----------------
  logic        round_op, carry_mid;
  logic [31:0] round_val, ge_l, le_h, or_from_l, and_above_h;
  logic [31:0] dec_flip, inc_flip;
  logic [31:0] adder_round_result;

  assign round_op = is_add & operator_i[2];
  assign round_val = {1'b0, bmask[31:1]};

  logic [31:0] rv_rev, lh_rev;
  for (genvar i = 0; i < 32; i++) begin : g_wrev
    assign rv_rev[i] = round_val[31-i];
    assign le_h[i] = lh_rev[31-i];
  end
  pfx_or #(.W(32)) u_ge_l (.x(round_val), .y(ge_l));
  pfx_or #(.W(32)) u_le_h (.x(rv_rev), .y(lh_rev));

  assign carry_mid = |(adder_result & ge_l & le_h);

  pfx_or  #(.W(32)) u_ofl (.x(adder_result & ge_l), .y(or_from_l));
  pfx_and #(.W(32)) u_aah (.x(adder_result | le_h), .y(and_above_h));

  assign dec_flip[0] = ge_l[0] & le_h[0];
  assign inc_flip[0] = 1'b0;
  for (genvar i = 1; i < 32; i++) begin : g_flip
    assign dec_flip[i] = ge_l[i] & le_h[i] & ~or_from_l[i-1];
    assign inc_flip[i] = ~le_h[i] & carry_mid & and_above_h[i-1];
  end
  assign adder_round_result = adder_result ^ ({32{round_op}} & (dec_flip | inc_flip));

  // ---------------- shifter control ----------------
  logic        shift_left, shift_arithmetic, ror32;
  logic [31:0] shift_amt, shift_amt_norm;
  logic [15:0] clpx_shift_ex;

  assign shift_amt = div_valid ? {26'b0, div_shift} : operand_b_i;

  assign shift_left = (operator_i == ALU_SLL) | (operator_i == ALU_BINS) |
                      (operator_i == ALU_FL1) | (operator_i == ALU_CLB) | is_div | is_brev;

  assign shift_arithmetic = (operator_i == ALU_SRA) | (operator_i == ALU_BEXT) |
                            (is_add & ~operator_i[1]);

  assign ror32 = (operator_i == ALU_ROR) & (vector_mode_i == VEC_MODE32);

  assign shift_amt_norm = is_clpx_i ? {clpx_shift_ex, clpx_shift_ex} : {4{3'b000, bmask_b_i}};
  assign clpx_shift_ex = $unsigned(clpx_shift_i);

  // ---------------- barrel shifters ----------------
  logic [31:0] lshift_left, gshift_right, gshift_result, nshift_right;

  lane_shift #(.LEFT(1)) u_lsh (
      .d(operand_a_i), .amt(shift_amt), .mode(vector_mode_i),
      .arith(1'b0), .ror(1'b0), .q(lshift_left));

  lane_shift #(.LEFT(0)) u_rsh (
      .d(operand_a_i), .amt(shift_amt), .mode(vector_mode_i),
      .arith(shift_arithmetic), .ror(ror32), .q(gshift_right));

  assign gshift_result = shift_left ? lshift_left : gshift_right;

  lane_shift #(.LEFT(0)) u_nsh (
      .d(adder_round_result), .amt(shift_amt_norm), .mode(vector_mode_i),
      .arith(shift_arithmetic), .ror(1'b0), .q(nshift_right));

  // ---------------- comparisons ----------------
  logic [3:0] is_equal, is_greater, is_equal_vec, is_greater_vec;
  logic [31:0] operand_b_eq;
  logic        is_equal_clip, cmp_signed_en;

  assign operand_b_eq = (operator_i == ALU_CLIPU) ? '0 : operand_b_neg;
  assign is_equal_clip = operand_a_i == operand_b_eq;

  assign cmp_signed_en = (is_cmp & ~operator_i[0]) |
                         ((operator_i[6:3] == 4'b0010) & (operator_i[2] | ~operator_i[0]));
  logic [3:0] cmp_signed;
  always_comb begin
    case (vector_mode_i)
      VEC_MODE8:  cmp_signed = {4{cmp_signed_en}};
      VEC_MODE16: cmp_signed = {4{cmp_signed_en}} & 4'b1010;
      default:    cmp_signed = {cmp_signed_en, 3'b000};
    endcase
  end

  for (genvar i = 0; i < 4; i++) begin : g_vec
    assign is_equal_vec[i] = (operand_a_i[8*i+7:8*i] == operand_b_i[8*i+7:i*8]);
    assign is_greater_vec[i] = $signed({operand_a_i[8*i+7] & cmp_signed[i], operand_a_i[8*i+7:8*i]})
        > $signed({operand_b_i[8*i+7] & cmp_signed[i], operand_b_i[8*i+7:i*8]});
  end

  always_comb begin
    is_equal   = {4{is_equal_vec[3] & is_equal_vec[2] & is_equal_vec[1] & is_equal_vec[0]}};
    is_greater = {4{is_greater_vec[3] | (is_equal_vec[3] & (is_greater_vec[2]
                    | (is_equal_vec[2] & (is_greater_vec[1]
                    | (is_equal_vec[1] & is_greater_vec[0])))))}};
    case (vector_mode_i)
      VEC_MODE16: begin
        is_equal[1:0]   = {2{is_equal_vec[0] & is_equal_vec[1]}};
        is_equal[3:2]   = {2{is_equal_vec[2] & is_equal_vec[3]}};
        is_greater[1:0] = {2{is_greater_vec[1] | (is_equal_vec[1] & is_greater_vec[0])}};
        is_greater[3:2] = {2{is_greater_vec[3] | (is_equal_vec[3] & is_greater_vec[2])}};
      end
      VEC_MODE8: begin
        is_equal   = is_equal_vec;
        is_greater = is_greater_vec;
      end
      default: ;
    endcase
  end

  logic [3:0] cmp_result;
  always_comb begin
    cmp_result = is_equal;
    unique case (operator_i)
      ALU_EQ:                                 cmp_result = is_equal;
      ALU_NE:                                 cmp_result = ~is_equal;
      ALU_GTS, ALU_GTU:                       cmp_result = is_greater;
      ALU_GES, ALU_GEU:                       cmp_result = is_greater | is_equal;
      ALU_LTS, ALU_SLTS, ALU_LTU, ALU_SLTU:   cmp_result = ~(is_greater | is_equal);
      ALU_SLETS, ALU_SLETU, ALU_LES, ALU_LEU: cmp_result = ~is_greater;
      default: ;
    endcase
  end
  assign comparison_result_o = cmp_result[3];

  // ---------------- min/max/abs (incl. clpx conjugate) ----------------
  logic [31:0] result_minmax, minmax_b, abs_b;
  logic [3:0]  sel_minmax;
  logic        do_min, abs_clpx;

  assign abs_clpx = is_abs & is_clpx_i;
  assign abs_b = is_clpx_i ? {adder_result[31:16], operand_a_i[15:0]} : adder_result;
  assign minmax_b = is_abs ? abs_b : operand_b_i;
  assign do_min = (is_minmax & ~operator_i[1]) | is_clip;
  assign sel_minmax = abs_clpx ? 4'b0011 : (is_greater ^ {4{do_min}});
  for (genvar i = 0; i < 4; i++) begin : g_mm
    assign result_minmax[8*i+7:8*i] = sel_minmax[i] ? operand_a_i[8*i+7:8*i] : minmax_b[8*i+7:8*i];
  end

  // ---------------- clip ----------------
  logic [31:0] clip_result;
  always_comb begin
    clip_result = result_minmax;
    if (operator_i == ALU_CLIPU) begin
      if (operand_a_i[31] || is_equal_clip) clip_result = '0;
    end else begin
      if (adder_result_expanded[36] || is_equal_clip) clip_result = operand_b_neg;
    end
  end

  // ---------------- shuffle / pack ----------------
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0] shuffle_reg_sel, shuffle_through;
  logic [1:0] shuffle_reg1_sel, shuffle_reg0_sel;
  logic [31:0] shuffle_r1, shuffle_r0, shuffle_r1_in, shuffle_r0_in;
  logic [31:0] shuffle_result, pack_result;

  always_comb begin
    shuffle_reg_sel  = '0;
    shuffle_reg1_sel = 2'b01;
    shuffle_reg0_sel = 2'b10;
    shuffle_through  = '1;
    unique case (operator_i)
      ALU_EXT, ALU_EXTS: begin
        if (operator_i == ALU_EXTS) shuffle_reg1_sel = 2'b11;
        if (vector_mode_i == VEC_MODE8) begin
          shuffle_reg_sel[3:1] = 3'b111;
          shuffle_reg_sel[0]   = 1'b0;
        end else begin
          shuffle_reg_sel[3:2] = 2'b11;
          shuffle_reg_sel[1:0] = 2'b00;
        end
      end
      ALU_PCKLO: begin
        shuffle_reg1_sel = 2'b00;
        if (vector_mode_i == VEC_MODE8) begin
          shuffle_through = 4'b0011;
          shuffle_reg_sel = 4'b0001;
        end else shuffle_reg_sel = 4'b0011;
      end
      ALU_PCKHI: begin
        shuffle_reg1_sel = 2'b00;
        if (vector_mode_i == VEC_MODE8) begin
          shuffle_through = 4'b1100;
          shuffle_reg_sel = 4'b0100;
        end else shuffle_reg_sel = 4'b0011;
      end
      ALU_SHUF2: begin
        case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_reg_sel[3] = ~operand_b_i[26];
            shuffle_reg_sel[2] = ~operand_b_i[18];
            shuffle_reg_sel[1] = ~operand_b_i[10];
            shuffle_reg_sel[0] = ~operand_b_i[2];
          end
          VEC_MODE16: begin
            shuffle_reg_sel[3] = ~operand_b_i[17];
            shuffle_reg_sel[2] = ~operand_b_i[17];
            shuffle_reg_sel[1] = ~operand_b_i[1];
            shuffle_reg_sel[0] = ~operand_b_i[1];
          end
          default: ;
        endcase
      end
      ALU_INS: begin
        case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_reg0_sel = 2'b00;
            unique case (imm_vec_ext_i)
              2'b00: shuffle_reg_sel = 4'b1110;
              2'b01: shuffle_reg_sel = 4'b1101;
              2'b10: shuffle_reg_sel = 4'b1011;
              2'b11: shuffle_reg_sel = 4'b0111;
            endcase
          end
          VEC_MODE16: begin
            shuffle_reg0_sel   = 2'b01;
            shuffle_reg_sel[3] = ~imm_vec_ext_i[0];
            shuffle_reg_sel[2] = ~imm_vec_ext_i[0];
            shuffle_reg_sel[1] = imm_vec_ext_i[0];
            shuffle_reg_sel[0] = imm_vec_ext_i[0];
          end
          default: ;
        endcase
      end
      default: ;
    endcase
  end

  always_comb begin
    shuffle_byte_sel = '0;
    unique case (operator_i)
      ALU_EXTS, ALU_EXT: begin
        case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3] = imm_vec_ext_i;
            shuffle_byte_sel[2] = imm_vec_ext_i;
            shuffle_byte_sel[1] = imm_vec_ext_i;
            shuffle_byte_sel[0] = imm_vec_ext_i;
          end
          VEC_MODE16: begin
            shuffle_byte_sel[3] = {imm_vec_ext_i[0], 1'b1};
            shuffle_byte_sel[2] = {imm_vec_ext_i[0], 1'b1};
            shuffle_byte_sel[1] = {imm_vec_ext_i[0], 1'b1};
            shuffle_byte_sel[0] = {imm_vec_ext_i[0], 1'b0};
          end
          default: ;
        endcase
      end
      ALU_PCKLO: begin
        case (vector_mode_i)
          VEC_MODE8: ;
          VEC_MODE16: begin
            shuffle_byte_sel[3] = 2'b01;
            shuffle_byte_sel[2] = 2'b00;
            shuffle_byte_sel[1] = 2'b01;
            shuffle_byte_sel[0] = 2'b00;
          end
          default: ;
        endcase
      end
      ALU_PCKHI: begin
        case (vector_mode_i)
          VEC_MODE8: ;
          VEC_MODE16: begin
            shuffle_byte_sel[3] = 2'b11;
            shuffle_byte_sel[2] = 2'b10;
            shuffle_byte_sel[1] = 2'b11;
            shuffle_byte_sel[0] = 2'b10;
          end
          default: ;
        endcase
      end
      ALU_SHUF2, ALU_SHUF: begin
        case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3] = operand_b_i[25:24];
            shuffle_byte_sel[2] = operand_b_i[17:16];
            shuffle_byte_sel[1] = operand_b_i[9:8];
            shuffle_byte_sel[0] = operand_b_i[1:0];
          end
          VEC_MODE16: begin
            shuffle_byte_sel[3] = {operand_b_i[16], 1'b1};
            shuffle_byte_sel[2] = {operand_b_i[16], 1'b0};
            shuffle_byte_sel[1] = {operand_b_i[0], 1'b1};
            shuffle_byte_sel[0] = {operand_b_i[0], 1'b0};
          end
          default: ;
        endcase
      end
      ALU_INS: begin
        shuffle_byte_sel[3] = 2'b11;
        shuffle_byte_sel[2] = 2'b10;
        shuffle_byte_sel[1] = 2'b01;
        shuffle_byte_sel[0] = 2'b00;
      end
      default: ;
    endcase
  end

  assign shuffle_r0_in = shuffle_reg0_sel[1] ? operand_a_i :
      (shuffle_reg0_sel[0] ? {2{operand_a_i[15:0]}} : {4{operand_a_i[7:0]}});
  assign shuffle_r1_in = shuffle_reg1_sel[1] ?
      {{8{operand_a_i[31]}}, {8{operand_a_i[23]}}, {8{operand_a_i[15]}}, {8{operand_a_i[7]}}} :
      (shuffle_reg1_sel[0] ? operand_c_i : operand_b_i);

  for (genvar i = 0; i < 4; i++) begin : g_shuf
    assign shuffle_r0[8*i+7:8*i] = shuffle_byte_sel[i][1] ?
        (shuffle_byte_sel[i][0] ? shuffle_r0_in[31:24] : shuffle_r0_in[23:16]) :
        (shuffle_byte_sel[i][0] ? shuffle_r0_in[15:8] : shuffle_r0_in[7:0]);
    assign shuffle_r1[8*i+7:8*i] = shuffle_byte_sel[i][1] ?
        (shuffle_byte_sel[i][0] ? shuffle_r1_in[31:24] : shuffle_r1_in[23:16]) :
        (shuffle_byte_sel[i][0] ? shuffle_r1_in[15:8] : shuffle_r1_in[7:0]);
    assign shuffle_result[8*i+7:8*i] = shuffle_reg_sel[i] ? shuffle_r1[8*i+7:8*i]
                                                          : shuffle_r0[8*i+7:8*i];
    assign pack_result[8*i+7:8*i] = shuffle_through[i] ? shuffle_result[8*i+7:8*i]
                                                       : operand_c_i[8*i+7:8*i];
  end

  // ---------------- bit count ----------------
  logic [31:0] ff_input;
  logic [5:0]  cnt_result, clb_result, bitop_result;
  logic [4:0]  ff1_result, fl1_result;
  logic        ff_no_one;

  cv32e40p_popcnt popcnt_i (.in_i(operand_a_i), .result_o(cnt_result));

  always_comb begin
    ff_input = '0;
    case (operator_i)
      ALU_FF1: ff_input = operand_a_i;
      ALU_DIVU, ALU_REMU, ALU_FL1: ff_input = operand_a_rev;
      ALU_DIV, ALU_REM, ALU_CLB: ff_input = operand_a_i[31] ? operand_a_neg_rev : operand_a_rev;
      default: ;
    endcase
  end

  cv32e40p_ff_one ff_one_i (.in_i(ff_input), .first_one_o(ff1_result), .no_ones_o(ff_no_one));

  assign fl1_result = 5'd31 - ff1_result;
  assign clb_result = ff1_result - 5'd1;

  always_comb begin
    bitop_result = '0;
    case (operator_i)
      ALU_FF1: bitop_result = ff_no_one ? 6'd32 : {1'b0, ff1_result};
      ALU_FL1: bitop_result = ff_no_one ? 6'd32 : {1'b0, fl1_result};
      ALU_CNT: bitop_result = cnt_result;
      ALU_CLB: begin
        if (ff_no_one) bitop_result = operand_a_i[31] ? 6'd31 : '0;
        else bitop_result = clb_result;
      end
      default: ;
    endcase
  end

  // ---------------- bit manipulation ----------------
  logic extract_sign;
  logic [31:0] bmask_first, bmask_inv, bextins_and, bextins_result, bclrset_result;

  assign bmask_first = {32'hFFFFFFFE} << bmask_a_i;
  assign bmask = (~bmask_first) << bmask_b_i;
  assign bmask_inv = ~bmask;

  assign bextins_and = (operator_i == ALU_BINS) ? operand_c_i : {32{extract_sign}};
  assign extract_sign = (operator_i == ALU_BEXT) & gshift_right[bmask_a_i];
  assign bextins_result = (bmask & gshift_result) | (bextins_and & bmask_inv);
  assign bclrset_result = is_bset ? (operand_a_i | bmask) : (operand_a_i & bmask_inv);

  // ---------------- bit reverse ----------------
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  for (genvar j = 0; j < 32; j++) begin : g_r2
    assign radix_2_rev[j] = lshift_left[31-j];
  end
  for (genvar j = 0; j < 16; j++) begin : g_r4
    assign radix_4_rev[2*j+1:2*j] = lshift_left[31-j*2:31-j*2-1];
  end
  for (genvar j = 0; j < 10; j++) begin : g_r8
    assign radix_8_rev[3*j+2:3*j] = lshift_left[31-j*3:31-j*3-2];
  end
  assign radix_8_rev[31:30] = 2'b0;

  always_comb begin
    unique case (bmask_a_i[1:0])
      2'b00: reverse_result = radix_2_rev;
      2'b01: reverse_result = radix_4_rev;
      2'b10: reverse_result = radix_8_rev;
      default: reverse_result = radix_2_rev;
    endcase
  end

  // ---------------- divider ----------------
  logic [31:0] result_div;
  logic        div_ready, div_signed, div_op_a_signed;
  logic [5:0]  div_shift_int;

  assign div_signed = operator_i[0];
  assign div_op_a_signed = operand_a_i[31] & div_signed;
  assign div_shift_int = ff_no_one ? 6'd31 : clb_result;
  assign div_shift = div_shift_int + (div_op_a_signed ? 6'd0 : 6'd1);
  assign div_valid = enable_i & is_div;

  cv32e40p_alu_div alu_div_i (
      .Clk_CI(clk), .Rst_RBI(rst_n),
      .OpA_DI(operand_b_i), .OpB_DI(lshift_left),
      .OpBShift_DI(div_shift), .OpBIsZero_SI((cnt_result == 0)),
      .OpBSign_SI(div_op_a_signed), .OpCode_SI(operator_i[1:0]),
      .Res_DO(result_div),
      .InVld_SI(div_valid), .OutRdy_SI(ex_ready_i), .OutVld_SO(div_ready)
  );

  // ---------------- result ----------------
  logic [31:0] logic_result, cmp_out;
  assign logic_result = (operator_i == ALU_AND) ? (operand_a_i & operand_b_i) :
                        (operator_i == ALU_OR)  ? (operand_a_i | operand_b_i) :
                                                  (operand_a_i ^ operand_b_i);
  assign cmp_out = (operator_i[1] & ~operator_i[3]) ? {31'b0, cmp_result[3]} :
      {{8{cmp_result[3]}}, {8{cmp_result[2]}}, {8{cmp_result[1]}}, {8{cmp_result[0]}}};

  assign result_o = ({32{is_add}}     & nshift_right)
                  | ({32{is_shift}}   & gshift_result)
                  | ({32{is_bextins}} & bextins_result)
                  | ({32{is_bclr | is_bset}} & bclrset_result)
                  | ({32{is_brev}}    & reverse_result)
                  | ({32{is_shufgrp | is_ins}} & pack_result)
                  | ({32{is_minmax | is_abs}}  & result_minmax)
                  | ({32{is_clip}}    & clip_result)
                  | ({32{is_cmp}}     & cmp_out)
                  | ({32{is_bitop}}   & {26'h0, bitop_result})
                  | ({32{is_div}}     & result_div)
                  | ({32{is_logic}}   & logic_result);

  assign ready_o = div_ready;

endmodule

// Lane-masked 5-stage barrel shifter.
// mode: 00=32-bit lane, 10=two 16-bit lanes, 11=four 8-bit lanes.
// LEFT=1: logical left shift. LEFT=0: right shift, arith=sign fill,
// ror (mode32 only) wraps instead of filling.
module lane_shift #(parameter LEFT = 0) (
    input  logic [31:0] d,
    input  logic [31:0] amt,
    input  logic [1:0]  mode,
    input  logic        arith,
    input  logic        ror,
    output logic [31:0] q
);
  logic m8, m16;
  assign m8  = (mode == 2'b11);
  assign m16 = (mode == 2'b10);

  logic [31:0] st0, st1, st2, st3, st4, st5;
  assign st0 = d;

  for (genvar s = 0; s < 5; s++) begin : g_stage
    localparam int D = 1 << s;
    for (genvar i = 0; i < 32; i++) begin : g_bit
      logic ab, xm, fill, src, prv;
      // per-lane amount bit (0 when shift >= lane width)
      if (s < 3) begin : g_ab8
        assign ab = m8 ? amt[(i&24)+s] : (m16 ? amt[(i&16)+s] : amt[s]);
      end else if (s == 3) begin : g_ab16
        assign ab = m8 ? 1'b0 : (m16 ? amt[(i&16)+s] : amt[s]);
      end else begin : g_ab32
        assign ab = (m8 | m16) ? 1'b0 : amt[s];
      end
      // boundary-crossing mask (constant per mode/stage/bit)
      if (LEFT) begin : g_xm_l
        localparam logic X8  = ((i&7)  < D);
        localparam logic X16 = ((i&15) < D);
        localparam logic X32 = (i < D);
        assign xm = m8 ? X8 : (m16 ? X16 : X32);
      end else begin : g_xm_r
        localparam logic X8  = ((i&7)  >= (8-D));
        localparam logic X16 = ((i&15) >= (16-D));
        localparam logic X32 = (i >= (32-D));
        assign xm = m8 ? X8 : (m16 ? X16 : X32);
      end
      // fill value
      if (LEFT) begin : g_fill_l
        assign fill = 1'b0;
      end else begin : g_fill_r
        assign fill = arith & (m8 ? d[i|7] : (m16 ? d[i|15] : d[31]));
      end
      // shifted source bit
      if (LEFT) begin : g_src_l
        if (i >= D) begin : g_ok
          assign src = (s==0) ? st0[i-D] : (s==1) ? st1[i-D] : (s==2) ? st2[i-D]
                     : (s==3) ? st3[i-D] : st4[i-D];
        end else begin : g_zero
          assign src = 1'b0;
        end
      end else begin : g_src_r
        if (i+D < 32) begin : g_ok
          assign src = (s==0) ? st0[i+D] : (s==1) ? st1[i+D] : (s==2) ? st2[i+D]
                     : (s==3) ? st3[i+D] : st4[i+D];
        end else begin : g_wrap
          // only reached in mode32 (xm=1); wrap for ROR
          assign src = ror & ((s==0) ? st0[i+D-32] : (s==1) ? st1[i+D-32] :
                              (s==2) ? st2[i+D-32] : (s==3) ? st3[i+D-32] : st4[i+D-32]);
        end
      end
      assign prv = (s==0) ? st0[i] : (s==1) ? st1[i] : (s==2) ? st2[i]
                 : (s==3) ? st3[i] : st4[i];
      logic nxt;
      if (LEFT) begin : g_mux_l
        assign nxt = ab ? (xm ? 1'b0 : src) : prv;
      end else begin : g_mux_r
        // xm selects fill (or wrapped bit for ROR in mode32)
        assign nxt = ab ? (xm ? (ror ? src : fill) : src) : prv;
      end
      if (s==0) begin : g_o0
        assign st1[i] = nxt;
      end else if (s==1) begin : g_o1
        assign st2[i] = nxt;
      end else if (s==2) begin : g_o2
        assign st3[i] = nxt;
      end else if (s==3) begin : g_o3
        assign st4[i] = nxt;
      end else begin : g_o4
        assign st5[i] = nxt;
      end
    end
  end
  assign q = st5;
endmodule

// Kogge-Stone parallel-prefix adder
module skl_add #(parameter W = 32) (
    input  logic [W-1:0] a, b,
    input  logic         cin,
    output logic [W-1:0] s,
    output logic         cout
);
  localparam M = $clog2(W);
  logic [W-1:0] g0, p0, pt;
  logic [M:0][W-1:0] G, P;
  assign g0 = a & b;
  assign p0 = a | b;
  assign pt = a ^ b;
  assign G[0] = g0 | (pt & {{(W-1){1'b0}}, cin});
  assign P[0] = p0;
  for (genvar l = 1; l <= M; l++) begin : g_lvl
    for (genvar k = 0; k < W; k++) begin : g_bit
      localparam int HAF = 1 << (l-1);
      if (k >= HAF) begin : g_black
        assign G[l][k] = G[l-1][k] | (P[l-1][k] & G[l-1][k-HAF]);
        assign P[l][k] = P[l-1][k] & P[l-1][k-HAF];
      end else begin : g_white
        assign G[l][k] = G[l-1][k];
        assign P[l][k] = P[l-1][k];
      end
    end
  end
  assign s = pt ^ {G[M][W-2:0], cin};
  assign cout = G[M][W-1];
endmodule

module pfx_or #(parameter W = 32) (
    input  logic [W-1:0] x,
    output logic [W-1:0] y
);
  localparam M = $clog2(W);
  logic [M:0][W-1:0] t;
  assign t[0] = x;
  for (genvar l = 1; l <= M; l++) begin : g_lvl
    for (genvar k = 0; k < W; k++) begin : g_bit
      if (k >= (1 << (l-1))) begin : g_op
        assign t[l][k] = t[l-1][k] | t[l-1][k-(1<<(l-1))];
      end else begin : g_pass
        assign t[l][k] = t[l-1][k];
      end
    end
  end
  assign y = t[M];
endmodule

module pfx_and #(parameter W = 32) (
    input  logic [W-1:0] x,
    output logic [W-1:0] y
);
  localparam M = $clog2(W);
  logic [M:0][W-1:0] t;
  assign t[0] = x;
  for (genvar l = 1; l <= M; l++) begin : g_lvl
    for (genvar k = 0; k < W; k++) begin : g_bit
      if (k >= (1 << (l-1))) begin : g_op
        assign t[l][k] = t[l-1][k] & t[l-1][k-(1<<(l-1))];
      end else begin : g_pass
        assign t[l][k] = t[l-1][k];
      end
    end
  end
  assign y = t[M];
endmodule

module cv32e40p_popcnt (
    input  logic [31:0] in_i,
    output logic [ 5:0] result_o
);
  logic [15:0][1:0] cnt_l1;
  logic [ 7:0][2:0] cnt_l2;
  logic [ 3:0][3:0] cnt_l3;
  logic [ 1:0][4:0] cnt_l4;
  for (genvar l = 0; l < 16; l++) begin : g_l1
    assign cnt_l1[l] = {1'b0, in_i[2*l]} + {1'b0, in_i[2*l+1]};
  end
  for (genvar m = 0; m < 8; m++) begin : g_l2
    assign cnt_l2[m] = {1'b0, cnt_l1[2*m]} + {1'b0, cnt_l1[2*m+1]};
  end
  for (genvar n = 0; n < 4; n++) begin : g_l3
    assign cnt_l3[n] = {1'b0, cnt_l2[2*n]} + {1'b0, cnt_l2[2*n+1]};
  end
  for (genvar p = 0; p < 2; p++) begin : g_l4
    assign cnt_l4[p] = {1'b0, cnt_l3[2*p]} + {1'b0, cnt_l3[2*p+1]};
  end
  assign result_o = {1'b0, cnt_l4[0]} + {1'b0, cnt_l4[1]};
endmodule

module cv32e40p_ff_one #(
    parameter LEN = 32
) (
    input logic [LEN-1:0] in_i,
    output logic [$clog2(LEN)-1:0] first_one_o,
    output logic no_ones_o
);
  localparam NUM_LEVELS = $clog2(LEN);
  logic [LEN-1:0][NUM_LEVELS-1:0] index_lut;
  logic [2**NUM_LEVELS-1:0] sel_nodes;
  logic [2**NUM_LEVELS-1:0][NUM_LEVELS-1:0] index_nodes;

  for (genvar j = 0; j < LEN; j++) begin : g_lut
    assign index_lut[j] = $unsigned(j);
  end

  assign sel_nodes[2**NUM_LEVELS-1] = 1'b0;
  for (genvar level = 0; level < NUM_LEVELS; level++) begin : g_tree
    if (level < NUM_LEVELS - 1) begin : g_nonroot
      for (genvar l = 0; l < 2**level; l++) begin : g_node
        assign sel_nodes[2**level-1+l] = sel_nodes[2**(level+1)-1+l*2] | sel_nodes[2**(level+1)-1+l*2+1];
        assign index_nodes[2**level-1+l] = sel_nodes[2**(level+1)-1+l*2] ?
            index_nodes[2**(level+1)-1+l*2] : index_nodes[2**(level+1)-1+l*2+1];
      end
    end
    if (level == NUM_LEVELS - 1) begin : g_root
      for (genvar k = 0; k < 2**level; k++) begin : g_node
        if (k*2 < LEN-1) begin : g_two
          assign sel_nodes[2**level-1+k] = in_i[k*2] | in_i[k*2+1];
          assign index_nodes[2**level-1+k] = in_i[k*2] ? index_lut[k*2] : index_lut[k*2+1];
        end
        if (k*2 == LEN-1) begin : g_one
          assign sel_nodes[2**level-1+k] = in_i[k*2];
          assign index_nodes[2**level-1+k] = index_lut[k*2];
        end
        if (k*2 > LEN-1) begin : g_oor
          assign sel_nodes[2**level-1+k] = 1'b0;
          assign index_nodes[2**level-1+k] = '0;
        end
      end
    end
  end
  assign first_one_o = index_nodes[0];
  assign no_ones_o = ~sel_nodes[0];
endmodule

module cv32e40p_alu_div #(
    parameter C_WIDTH = 32,
    parameter C_LOG_WIDTH = 6
) (
    input  logic Clk_CI,
    input  logic Rst_RBI,
    input  logic [C_WIDTH-1:0] OpA_DI,
    input  logic [C_WIDTH-1:0] OpB_DI,
    input  logic [C_LOG_WIDTH-1:0] OpBShift_DI,
    input  logic OpBIsZero_SI,
    input  logic OpBSign_SI,
    input  logic [1:0] OpCode_SI,
    input  logic InVld_SI,
    input  logic OutRdy_SI,
    output logic OutVld_SO,
    output logic [C_WIDTH-1:0] Res_DO
);
  logic [C_WIDTH-1:0] ResReg_DP, ResReg_DN, ResReg_DP_rev;
  logic [C_WIDTH-1:0] AReg_DP, AReg_DN, BReg_DP, BReg_DN;
  logic RemSel_SN, RemSel_SP, CompInv_SN, CompInv_SP, ResInv_SN, ResInv_SP;
  logic [C_WIDTH-1:0] AddMux_D, AddOut_D, AddTmp_D, BMux_D, OutMux_D;
  logic [C_LOG_WIDTH-1:0] Cnt_DP, Cnt_DN;
  logic CntZero_S;
  logic ARegEn_S, BRegEn_S, ResRegEn_S, ABComp_S, PmSel_S, LoadEn_S;
  logic Sub_S, AddCout_S, Eq_S;

  enum logic [1:0] { IDLE, DIVIDE, FINISH } State_SN, State_SP;

  assign PmSel_S = LoadEn_S & ~(OpCode_SI[0] & (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI));
  assign AddMux_D = LoadEn_S ? OpA_DI : BReg_DP;
  assign BMux_D = LoadEn_S ? OpB_DI : {CompInv_SP, BReg_DP[$high(BReg_DP):1]};
  for (genvar index = 0; index < C_WIDTH; index++) begin : g_swap
    assign ResReg_DP_rev[index] = ResReg_DP[C_WIDTH-1-index];
  end
  assign OutMux_D = RemSel_SP ? AReg_DP : ResReg_DP_rev;

  logic [C_WIDTH-1:0] OutOrc_P, NegOut_D;
  pfx_or #(.W(C_WIDTH)) u_neg (.x(OutMux_D), .y(OutOrc_P));
  assign NegOut_D = OutMux_D ^ {OutOrc_P[C_WIDTH-2:0], 1'b0};
  assign Res_DO = ResInv_SP ? NegOut_D : OutMux_D;

  assign Sub_S = ~PmSel_S;
  assign AddTmp_D = LoadEn_S ? '0 : AReg_DP;
  skl_add #(.W(C_WIDTH)) u_addsub (
      .a(AddTmp_D), .b(AddMux_D ^ {C_WIDTH{Sub_S}}), .cin(Sub_S),
      .s(AddOut_D), .cout(AddCout_S));
  assign Eq_S = ~|(AddTmp_D ^ AddMux_D);
  assign ABComp_S = (CompInv_SP ? (~AddCout_S | Eq_S) : AddCout_S) & ((|AReg_DP) | OpBIsZero_SI);

  assign Cnt_DN = LoadEn_S ? OpBShift_DI : (~CntZero_S) ? Cnt_DP - 1 : Cnt_DP;
  assign CntZero_S = ~(|Cnt_DP);

  always_comb begin : p_fsm
    State_SN = State_SP;
    OutVld_SO = 1'b0;
    LoadEn_S = 1'b0;
    ARegEn_S = 1'b0;
    BRegEn_S = 1'b0;
    ResRegEn_S = 1'b0;
    case (State_SP)
      IDLE: begin
        OutVld_SO = 1'b1;
        if (InVld_SI) begin
          OutVld_SO = 1'b0;
          ARegEn_S = 1'b1;
          BRegEn_S = 1'b1;
          LoadEn_S = 1'b1;
          State_SN = DIVIDE;
        end
      end
      DIVIDE: begin
        ARegEn_S = ABComp_S;
        BRegEn_S = 1'b1;
        ResRegEn_S = 1'b1;
        if (CntZero_S) State_SN = FINISH;
      end
      FINISH: begin
        OutVld_SO = 1'b1;
        if (OutRdy_SI) State_SN = IDLE;
      end
      default: ;
    endcase
  end

  assign RemSel_SN = LoadEn_S ? OpCode_SI[1] : RemSel_SP;
  assign CompInv_SN = LoadEn_S ? OpBSign_SI : CompInv_SP;
  assign ResInv_SN = LoadEn_S ? (~OpBIsZero_SI | OpCode_SI[1]) & OpCode_SI[0] &
      (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI) : ResInv_SP;
  assign AReg_DN = ARegEn_S ? AddOut_D : AReg_DP;
  assign BReg_DN = BRegEn_S ? BMux_D : BReg_DP;
  assign ResReg_DN = LoadEn_S ? '0 : (ResRegEn_S ? {ABComp_S, ResReg_DP[$high(ResReg_DP):1]} : ResReg_DP);

  always_ff @(posedge Clk_CI or negedge Rst_RBI) begin : p_regs
    if (~Rst_RBI) begin
      State_SP <= IDLE;
      AReg_DP <= '0;
      BReg_DP <= '0;
      ResReg_DP <= '0;
      Cnt_DP <= '0;
      RemSel_SP <= 1'b0;
      CompInv_SP <= 1'b0;
      ResInv_SP <= 1'b0;
    end else begin
      State_SP <= State_SN;
      AReg_DP <= AReg_DN;
      BReg_DP <= BReg_DN;
      ResReg_DP <= ResReg_DN;
      Cnt_DP <= Cnt_DN;
      RemSel_SP <= RemSel_SN;
      CompInv_SP <= CompInv_SN;
      ResInv_SP <= ResInv_SN;
    end
  end
endmodule
