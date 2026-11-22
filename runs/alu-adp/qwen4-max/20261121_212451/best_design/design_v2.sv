// Optimized CV32E40P ALU - v2: prefix adders, run-of-ones rounding, shared div compare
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

  assign adder_op_b_negate = (operator_i == ALU_SUB) || (operator_i == ALU_SUBR) ||
                             (operator_i == ALU_SUBU) || (operator_i == ALU_SUBUR) || is_subrot_i;

  assign adder_op_a = (operator_i == ALU_ABS) ? operand_a_neg : (is_subrot_i ?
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
    if (adder_op_b_negate || (operator_i == ALU_ABS || operator_i == ALU_CLIP)) begin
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

  // ---------------- rounding: add run-of-ones constant via dec/inc ----------------
  // R = ones in [L..H]. Adding R: within window, bit i flips iff raw[L..i-1] all 0
  // (carry chain with R=1). Above H, carry_mid = |raw[L..H] increments raw at H+1:
  // bit i flips iff carry_mid & raw[H+1..i-1] all 1.
  logic        round_op, carry_mid;
  logic [31:0] round_val, ge_l, le_h, or_from_l, and_above_h;
  logic [31:0] dec_flip, inc_flip;
  logic [31:0] adder_round_result;

  assign round_op = (operator_i == ALU_ADDR) || (operator_i == ALU_SUBR) ||
                    (operator_i == ALU_ADDUR) || (operator_i == ALU_SUBUR);
  assign round_val = {1'b0, bmask[31:1]};

  // ge_l[i] = (i>=L) = |round_val[i:0]; le_h[i] = (i<=H) = |round_val[31:i]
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
  logic        shift_left, shift_use_round, shift_arithmetic;
  logic [31:0] shift_amt_left, shift_amt, shift_amt_norm;
  logic [15:0] clpx_shift_ex;

  assign shift_amt = div_valid ? {26'b0, div_shift} : operand_b_i;

  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin
        shift_amt_left[15:0]  = shift_amt[31:16];
        shift_amt_left[31:16] = shift_amt[15:0];
      end
      VEC_MODE8: begin
        shift_amt_left[7:0]   = shift_amt[31:24];
        shift_amt_left[15:8]  = shift_amt[23:16];
        shift_amt_left[23:16] = shift_amt[15:8];
        shift_amt_left[31:24] = shift_amt[7:0];
      end
      default: shift_amt_left = shift_amt;
    endcase
  end

  assign shift_left = (operator_i == ALU_SLL) || (operator_i == ALU_BINS) ||
                      (operator_i == ALU_FL1) || (operator_i == ALU_CLB)  ||
                      (operator_i == ALU_DIV) || (operator_i == ALU_DIVU) ||
                      (operator_i == ALU_REM) || (operator_i == ALU_REMU) ||
                      (operator_i == ALU_BREV);

  assign shift_use_round = (operator_i == ALU_ADD)   || (operator_i == ALU_SUB)   ||
                           (operator_i == ALU_ADDR)  || (operator_i == ALU_SUBR)  ||
                           (operator_i == ALU_ADDU)  || (operator_i == ALU_SUBU)  ||
                           (operator_i == ALU_ADDUR) || (operator_i == ALU_SUBUR);

  assign shift_arithmetic = (operator_i == ALU_SRA)  || (operator_i == ALU_BEXT) ||
                            (operator_i == ALU_ADD)  || (operator_i == ALU_SUB)  ||
                            (operator_i == ALU_ADDR) || (operator_i == ALU_SUBR);

  assign shift_amt_norm = is_clpx_i ? {clpx_shift_ex, clpx_shift_ex} : {4{3'b000, bmask_b_i}};
  assign clpx_shift_ex = $unsigned(clpx_shift_i);

  // ---------------- general shifter (operand_a only; never sees adder) ----------------
  logic [31:0] gshift_op_a, gshift_amt_int, gshift_right, gshift_left_result, gshift_result;
  logic [63:0] gshift_op_a_32;

  assign gshift_op_a    = shift_left ? operand_a_rev : operand_a_i;
  assign gshift_amt_int = shift_left ? shift_amt_left : shift_amt;
  assign gshift_op_a_32 = (operator_i == ALU_ROR) ? {gshift_op_a, gshift_op_a} :
      $signed({{32{shift_arithmetic & gshift_op_a[31]}}, gshift_op_a});

  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin
        gshift_right[31:16] = $signed({shift_arithmetic & gshift_op_a[31], gshift_op_a[31:16]})
            >>> gshift_amt_int[19:16];
        gshift_right[15:0]  = $signed({shift_arithmetic & gshift_op_a[15], gshift_op_a[15:0]})
            >>> gshift_amt_int[3:0];
      end
      VEC_MODE8: begin
        gshift_right[31:24] = $signed({shift_arithmetic & gshift_op_a[31], gshift_op_a[31:24]})
            >>> gshift_amt_int[26:24];
        gshift_right[23:16] = $signed({shift_arithmetic & gshift_op_a[23], gshift_op_a[23:16]})
            >>> gshift_amt_int[18:16];
        gshift_right[15:8]  = $signed({shift_arithmetic & gshift_op_a[15], gshift_op_a[15:8]})
            >>> gshift_amt_int[10:8];
        gshift_right[7:0]   = $signed({shift_arithmetic & gshift_op_a[7], gshift_op_a[7:0]})
            >>> gshift_amt_int[2:0];
      end
      default: gshift_right = gshift_op_a_32 >> gshift_amt_int[4:0];
    endcase
  end

  for (genvar j = 0; j < 32; j++) begin : g_shl
    assign gshift_left_result[j] = gshift_right[31-j];
  end
  assign gshift_result = shift_left ? gshift_left_result : gshift_right;

  // ---------------- normalization shifter (adder result only) ----------------
  logic [31:0] nshift_right;
  logic [31:0] nshift_op_a;
  assign nshift_op_a = adder_round_result;

  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin
        nshift_right[31:16] = $signed({shift_arithmetic & nshift_op_a[31], nshift_op_a[31:16]})
            >>> shift_amt_norm[19:16];
        nshift_right[15:0]  = $signed({shift_arithmetic & nshift_op_a[15], nshift_op_a[15:0]})
            >>> shift_amt_norm[3:0];
      end
      VEC_MODE8: begin
        nshift_right[31:24] = $signed({shift_arithmetic & nshift_op_a[31], nshift_op_a[31:24]})
            >>> shift_amt_norm[26:24];
        nshift_right[23:16] = $signed({shift_arithmetic & nshift_op_a[23], nshift_op_a[23:16]})
            >>> shift_amt_norm[18:16];
        nshift_right[15:8]  = $signed({shift_arithmetic & nshift_op_a[15], nshift_op_a[15:8]})
            >>> shift_amt_norm[10:8];
        nshift_right[7:0]   = $signed({shift_arithmetic & nshift_op_a[7], nshift_op_a[7:0]})
            >>> shift_amt_norm[2:0];
      end
      default: begin
        nshift_right = $signed({{32{shift_arithmetic & nshift_op_a[31]}}, nshift_op_a})
            >>> shift_amt_norm[4:0];
      end
    endcase
  end

  // ---------------- comparisons ----------------
  logic [3:0] is_equal, is_greater, cmp_signed, is_equal_vec, is_greater_vec;
  logic [31:0] operand_b_eq;
  logic        is_equal_clip;

  assign operand_b_eq = (operator_i == ALU_CLIPU) ? '0 : operand_b_neg;
  assign is_equal_clip = operand_a_i == operand_b_eq;

  always_comb begin
    cmp_signed = 4'b0;
    unique case (operator_i)
      ALU_GTS, ALU_GES, ALU_LTS, ALU_LES, ALU_SLTS, ALU_SLETS,
      ALU_MIN, ALU_MAX, ALU_ABS, ALU_CLIP, ALU_CLIPU: begin
        case (vector_mode_i)
          VEC_MODE8:  cmp_signed = 4'b1111;
          VEC_MODE16: cmp_signed = 4'b1010;
          default:    cmp_signed = 4'b1000;
        endcase
      end
      default: ;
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

  // ---------------- min/max/abs ----------------
  logic [31:0] result_minmax, minmax_b;
  logic [3:0]  sel_minmax;
  logic        do_min;

  assign minmax_b = (operator_i == ALU_ABS) ? adder_result : operand_b_i;
  assign do_min = (operator_i == ALU_MIN) || (operator_i == ALU_MINU) ||
                  (operator_i == ALU_CLIP) || (operator_i == ALU_CLIPU);
  assign sel_minmax = is_greater ^ {4{do_min}};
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
  logic [31:0] bmask_first, bmask_inv, bextins_and, bextins_result, bclr_result, bset_result;

  assign bmask_first = {32'hFFFFFFFE} << bmask_a_i;
  assign bmask = (~bmask_first) << bmask_b_i;
  assign bmask_inv = ~bmask;

  assign bextins_and = (operator_i == ALU_BINS) ? operand_c_i : {32{extract_sign}};
  assign extract_sign = (operator_i == ALU_BEXT) & gshift_result[bmask_a_i];
  assign bextins_result = (bmask & gshift_result) | (bextins_and & bmask_inv);
  assign bclr_result = operand_a_i & bmask_inv;
  assign bset_result = operand_a_i | bmask;

  // ---------------- bit reverse ----------------
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  for (genvar j = 0; j < 32; j++) begin : g_r2
    assign radix_2_rev[j] = gshift_result[31-j];
  end
  for (genvar j = 0; j < 16; j++) begin : g_r4
    assign radix_4_rev[2*j+1:2*j] = gshift_result[31-j*2:31-j*2-1];
  end
  for (genvar j = 0; j < 10; j++) begin : g_r8
    assign radix_8_rev[3*j+2:3*j] = gshift_result[31-j*3:31-j*3-2];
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
  assign div_valid = enable_i & ((operator_i == ALU_DIV) || (operator_i == ALU_DIVU) ||
                     (operator_i == ALU_REM) || (operator_i == ALU_REMU));

  cv32e40p_alu_div alu_div_i (
      .Clk_CI(clk), .Rst_RBI(rst_n),
      .OpA_DI(operand_b_i), .OpB_DI(gshift_left_result),
      .OpBShift_DI(div_shift), .OpBIsZero_SI((cnt_result == 0)),
      .OpBSign_SI(div_op_a_signed), .OpCode_SI(operator_i[1:0]),
      .Res_DO(result_div),
      .InVld_SI(div_valid), .OutRdy_SI(ex_ready_i), .OutVld_SO(div_ready)
  );

  // ---------------- result mux ----------------
  always_comb begin
    result_o = '0;
    unique case (operator_i)
      ALU_AND: result_o = operand_a_i & operand_b_i;
      ALU_OR:  result_o = operand_a_i | operand_b_i;
      ALU_XOR: result_o = operand_a_i ^ operand_b_i;
      ALU_ADD, ALU_ADDR, ALU_ADDU, ALU_ADDUR,
      ALU_SUB, ALU_SUBR, ALU_SUBU, ALU_SUBUR: result_o = nshift_right;
      ALU_SLL, ALU_SRL, ALU_SRA, ALU_ROR: result_o = gshift_result;
      ALU_BINS, ALU_BEXT, ALU_BEXTU: result_o = bextins_result;
      ALU_BCLR: result_o = bclr_result;
      ALU_BSET: result_o = bset_result;
      ALU_BREV: result_o = reverse_result;
      ALU_SHUF, ALU_SHUF2, ALU_PCKLO, ALU_PCKHI, ALU_EXT, ALU_EXTS, ALU_INS:
          result_o = pack_result;
      ALU_MIN, ALU_MINU, ALU_MAX, ALU_MAXU: result_o = result_minmax;
      ALU_ABS: result_o = is_clpx_i ? {adder_result[31:16], operand_a_i[15:0]} : result_minmax;
      ALU_CLIP, ALU_CLIPU: result_o = clip_result;
      ALU_EQ, ALU_NE, ALU_GTU, ALU_GEU, ALU_LTU, ALU_LEU, ALU_GTS, ALU_GES, ALU_LTS, ALU_LES:
          result_o = {{8{cmp_result[3]}}, {8{cmp_result[2]}}, {8{cmp_result[1]}}, {8{cmp_result[0]}}};
      ALU_SLTS, ALU_SLTU, ALU_SLETS, ALU_SLETU: result_o = {31'b0, comparison_result_o};
      ALU_FF1, ALU_FL1, ALU_CLB, ALU_CNT: result_o = {26'h0, bitop_result};
      ALU_DIV, ALU_DIVU, ALU_REM, ALU_REMU: result_o = result_div;
      default: ;
    endcase
  end

  assign ready_o = div_ready;

endmodule

// Sklansky parallel-prefix adder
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

// inclusive prefix OR: y[i] = |x[i:0]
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

// inclusive prefix AND: y[i] = &x[i:0]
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

  // negation via prefix-OR: (-X)[i] = X[i] ^ (|X[i-1:0])
  logic [C_WIDTH-1:0] OutOrc_P, NegOut_D;
  pfx_or #(.W(C_WIDTH)) u_neg (.x(OutMux_D), .y(OutOrc_P));
  assign NegOut_D = OutMux_D ^ {OutOrc_P[C_WIDTH-2:0], 1'b0};
  assign Res_DO = ResInv_SP ? NegOut_D : OutMux_D;

  // unified add/sub; during DIVIDE it computes A-B, whose carry-out is the
  // unsigned A>=B comparison (shared with the datapath subtractor)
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
