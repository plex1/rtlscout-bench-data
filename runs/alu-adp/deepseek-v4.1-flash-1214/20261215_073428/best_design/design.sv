// Optimized CV32E40P ALU
module cv32e40p_alu
(
    input logic               clk,
    input logic               rst_n,
    input logic               enable_i,
    input logic [ 6:0]        operator_i,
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

  localparam logic [6:0] ALU_ADD   = 7'b0011000;
  localparam logic [6:0] ALU_SUB   = 7'b0011001;
  localparam logic [6:0] ALU_ADDU  = 7'b0011010;
  localparam logic [6:0] ALU_SUBU  = 7'b0011011;
  localparam logic [6:0] ALU_ADDR  = 7'b0011100;
  localparam logic [6:0] ALU_SUBR  = 7'b0011101;
  localparam logic [6:0] ALU_ADDUR = 7'b0011110;
  localparam logic [6:0] ALU_SUBUR = 7'b0011111;
  localparam logic [6:0] ALU_XOR   = 7'b0101111;
  localparam logic [6:0] ALU_OR    = 7'b0101110;
  localparam logic [6:0] ALU_AND   = 7'b0010101;
  localparam logic [6:0] ALU_SRA   = 7'b0100100;
  localparam logic [6:0] ALU_SRL   = 7'b0100101;
  localparam logic [6:0] ALU_ROR   = 7'b0100110;
  localparam logic [6:0] ALU_SLL   = 7'b0100111;
  localparam logic [6:0] ALU_BEXT  = 7'b0101000;
  localparam logic [6:0] ALU_BEXTU = 7'b0101001;
  localparam logic [6:0] ALU_BINS  = 7'b0101010;
  localparam logic [6:0] ALU_BCLR  = 7'b0101011;
  localparam logic [6:0] ALU_BSET  = 7'b0101100;
  localparam logic [6:0] ALU_BREV  = 7'b1001001;
  localparam logic [6:0] ALU_FF1   = 7'b0110110;
  localparam logic [6:0] ALU_FL1   = 7'b0110111;
  localparam logic [6:0] ALU_CNT   = 7'b0110100;
  localparam logic [6:0] ALU_CLB   = 7'b0110101;
  localparam logic [6:0] ALU_EXTS  = 7'b0111110;
  localparam logic [6:0] ALU_EXT   = 7'b0111111;
  localparam logic [6:0] ALU_LTS   = 7'b0000000;
  localparam logic [6:0] ALU_LTU   = 7'b0000001;
  localparam logic [6:0] ALU_LES   = 7'b0000100;
  localparam logic [6:0] ALU_LEU   = 7'b0000101;
  localparam logic [6:0] ALU_GTS   = 7'b0001000;
  localparam logic [6:0] ALU_GTU   = 7'b0001001;
  localparam logic [6:0] ALU_GES   = 7'b0001010;
  localparam logic [6:0] ALU_GEU   = 7'b0001011;
  localparam logic [6:0] ALU_EQ    = 7'b0001100;
  localparam logic [6:0] ALU_NE    = 7'b0001101;
  localparam logic [6:0] ALU_SLTS  = 7'b0000010;
  localparam logic [6:0] ALU_SLTU  = 7'b0000011;
  localparam logic [6:0] ALU_SLETS = 7'b0000110;
  localparam logic [6:0] ALU_SLETU = 7'b0000111;
  localparam logic [6:0] ALU_ABS   = 7'b0010100;
  localparam logic [6:0] ALU_CLIP  = 7'b0010110;
  localparam logic [6:0] ALU_CLIPU = 7'b0010111;
  localparam logic [6:0] ALU_INS   = 7'b0101101;
  localparam logic [6:0] ALU_MIN   = 7'b0010000;
  localparam logic [6:0] ALU_MINU  = 7'b0010001;
  localparam logic [6:0] ALU_MAX   = 7'b0010010;
  localparam logic [6:0] ALU_MAXU  = 7'b0010011;
  localparam logic [6:0] ALU_DIVU  = 7'b0110000;
  localparam logic [6:0] ALU_DIV   = 7'b0110001;
  localparam logic [6:0] ALU_REMU  = 7'b0110010;
  localparam logic [6:0] ALU_REM   = 7'b0110011;
  localparam logic [6:0] ALU_SHUF  = 7'b0111010;
  localparam logic [6:0] ALU_SHUF2 = 7'b0111011;
  localparam logic [6:0] ALU_PCKLO = 7'b0111000;
  localparam logic [6:0] ALU_PCKHI = 7'b0111001;
  localparam logic [1:0] VEC_MODE32 = 2'b00;
  localparam logic [1:0] VEC_MODE16 = 2'b10;
  localparam logic [1:0] VEC_MODE8  = 2'b11;

  logic m32, m16, m8;
  assign m32 = (vector_mode_i == VEC_MODE32);
  assign m16 = (vector_mode_i == VEC_MODE16);
  assign m8  = (vector_mode_i == VEC_MODE8);

  // ------------------------------------------------------------------
  // bit reversals of operand a
  // ------------------------------------------------------------------
  logic [31:0] operand_a_rev, operand_a_neg_rev;
  genvar k;
  generate
    for (k = 0; k < 32; k++) begin : gen_rev
      assign operand_a_rev[k]     = operand_a_i[31-k];
      assign operand_a_neg_rev[k] = ~operand_a_i[31-k];
    end
  endgenerate

  // ------------------------------------------------------------------
  // bmask : run of bmask_a_i+1 ones starting at bit bmask_b_i
  // ------------------------------------------------------------------
  logic [5:0]  bmask_hi;
  logic [31:0] bmask, bmask_inv;
  assign bmask_hi = {1'b0, bmask_b_i} + {1'b0, bmask_a_i} + 6'd1;
  genvar m;
  generate
    for (m = 0; m < 32; m++) begin : gen_bmask
      assign bmask[m] = (bmask_b_i <= m) && (bmask_hi > m);
    end
  endgenerate
  assign bmask_inv = ~bmask;

  // ------------------------------------------------------------------
  // main adder (per-lane, carries killed at lane boundaries)
  // ------------------------------------------------------------------
  logic        adder_op_b_negate, adder_cin, adder_cout, adder_sign33;
  logic [31:0] adder_op_a, adder_op_b, adder_result;

  assign adder_op_b_negate = (operator_i == ALU_SUB) || (operator_i == ALU_SUBR) ||
                             (operator_i == ALU_SUBU) || (operator_i == ALU_SUBUR) || is_subrot_i;
  assign adder_cin = adder_op_b_negate || (operator_i == ALU_ABS) || (operator_i == ALU_CLIP);

  assign adder_op_a = (operator_i == ALU_ABS) ? ~operand_a_i :
                      (is_subrot_i ? {operand_b_i[15:0], operand_a_i[31:16]} : operand_a_i);
  assign adder_op_b = adder_op_b_negate ?
                      (is_subrot_i ? ~{operand_a_i[15:0], operand_b_i[31:16]} : ~operand_b_i) :
                      operand_b_i;

  alu_add32 u_adder (
      .a    (adder_op_a),
      .b    (adder_op_b),
      .cin  (adder_cin),
      .m16  (m16),
      .m8   (m8),
      .sum  (adder_result),
      .cout (adder_cout)
  );

  assign adder_sign33 = adder_op_a[31] ^ adder_op_b[31] ^ adder_cout;

  // rounding stage
  logic        round_op;
  logic [31:0] adder_round_value, adder_round_result;
  assign round_op = (operator_i == ALU_ADDR) || (operator_i == ALU_SUBR) ||
                    (operator_i == ALU_ADDUR) || (operator_i == ALU_SUBUR);
  assign adder_round_value = round_op ? {1'b0, bmask[31:1]} : 32'b0;

  assign adder_round_result = adder_result + adder_round_value;

  // ------------------------------------------------------------------
  // shifter
  // ------------------------------------------------------------------
  logic        shift_left, shift_use_round, shift_arithmetic, ror32;
  logic [31:0] shift_amt, shift_amt_left, shift_amt_int, shift_amt_norm;
  logic [31:0] shift_op_a, shift_result, shift_right_result, shift_left_result;
  logic [ 5:0] div_shift;
  logic        div_valid;
  logic        div_signed, div_op_a_signed;

  assign ror32 = (operator_i == ALU_ROR) && m32;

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
      default: shift_amt_left[31:0] = shift_amt[31:0];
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

  assign shift_op_a = shift_left ? operand_a_rev :
                      (shift_use_round ? adder_round_result : operand_a_i);

  assign shift_amt_norm = is_clpx_i ? {14'b0, clpx_shift_i, 14'b0, clpx_shift_i}
                                    : {4{3'b000, bmask_b_i}};
  assign shift_amt_int = shift_use_round ? shift_amt_norm :
                         (shift_left ? shift_amt_left : shift_amt);

  // per byte-lane shift amounts (5 bits each)
  logic [3:0][4:0] enb;
  always_comb begin
    for (int p = 0; p < 4; p++) begin
      if (m32)      enb[p] = shift_amt_int[4:0];
      else if (m16) enb[p] = {1'b0, shift_amt_int[(p/2)*16 +: 4]};
      else          enb[p] = {2'b00, shift_amt_int[p*8 +: 3]};
    end
  end

  // per byte-lane sign (fill) bit
  logic [3:0] lane_fill;
  assign lane_fill[3] = shift_op_a[31];
  assign lane_fill[2] = m8 ? shift_op_a[23] : shift_op_a[31];
  assign lane_fill[1] = m32 ? shift_op_a[31] : shift_op_a[15];
  assign lane_fill[0] = m32 ? shift_op_a[31] : (m16 ? shift_op_a[15] : shift_op_a[7]);

  logic [31:0] fill_bits;
  genvar fb;
  generate
    for (fb = 0; fb < 32; fb++) begin : gen_fill
      assign fill_bits[fb] = shift_arithmetic & lane_fill[fb/8];
    end
  endgenerate

  logic [31:0] sh_stage [0:5];
  assign sh_stage[0] = shift_op_a;

  genvar st, bi;
  generate
    for (st = 0; st < 5; st++) begin : gen_sh_stage
      localparam int SH = 1 << st;
      for (bi = 0; bi < 32; bi++) begin : gen_sh_bit
        localparam bit C8  = ((bi % 8) + SH) < 8;
        localparam bit C16 = ((bi % 16) + SH) < 16;
        localparam bit C32 = (bi + SH) < 32;
        if (C8) begin : g_full
          assign sh_stage[st+1][bi] = enb[bi/8][st] ? sh_stage[st][bi+SH] : sh_stage[st][bi];
        end else if (!C32) begin : g_fill
          assign sh_stage[st+1][bi] = enb[bi/8][st] ?
                 (ror32 ? sh_stage[st][bi+SH-32] : fill_bits[bi]) : sh_stage[st][bi];
        end else begin : g_mix
          assign sh_stage[st+1][bi] = enb[bi/8][st] ?
                 ((m32 | (m16 & C16)) ? sh_stage[st][bi+SH] : fill_bits[bi]) : sh_stage[st][bi];
        end
      end
    end
  endgenerate

  assign shift_right_result = sh_stage[5];
  genvar j;
  generate
    for (j = 0; j < 32; j++) begin : gen_shift_left_result
      assign shift_left_result[j] = shift_right_result[31-j];
    end
  endgenerate
  assign shift_result = shift_left ? shift_left_result : shift_right_result;

  // ------------------------------------------------------------------
  // comparisons
  // ------------------------------------------------------------------
  logic [3:0] is_equal, is_greater, cmp_signed, is_equal_vec, is_greater_vec;
  logic [31:0] operand_b_eq;
  logic        is_equal_clip;

  assign operand_b_eq = (operator_i == ALU_CLIPU) ? 32'b0 : ~operand_b_i;
  assign is_equal_clip = (operand_a_i == operand_b_eq);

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

  genvar i;
  generate
    for (i = 0; i < 4; i++) begin : gen_is_vec
      assign is_equal_vec[i] = (operand_a_i[8*i+7:8*i] == operand_b_i[8*i+7:i*8]);
      assign is_greater_vec[i] = $signed({operand_a_i[8*i+7] & cmp_signed[i], operand_a_i[8*i+7:8*i]}) >
                                 $signed({operand_b_i[8*i+7] & cmp_signed[i], operand_b_i[8*i+7:i*8]});
    end
  endgenerate

  always_comb begin
    is_equal[3:0]   = {4{is_equal_vec[3] & is_equal_vec[2] & is_equal_vec[1] & is_equal_vec[0]}};
    is_greater[3:0] = {4{is_greater_vec[3] | (is_equal_vec[3] & (is_greater_vec[2]
                      | (is_equal_vec[2] & (is_greater_vec[1]
                      | (is_equal_vec[1] & (is_greater_vec[0]))))))}};
    case (vector_mode_i)
      VEC_MODE16: begin
        is_equal[1:0]   = {2{is_equal_vec[0] & is_equal_vec[1]}};
        is_equal[3:2]   = {2{is_equal_vec[2] & is_equal_vec[3]}};
        is_greater[1:0] = {2{is_greater_vec[1] | (is_equal_vec[1] & is_greater_vec[0])}};
        is_greater[3:2] = {2{is_greater_vec[3] | (is_equal_vec[3] & is_greater_vec[2])}};
      end
      VEC_MODE8: begin
        is_equal[3:0]   = is_equal_vec[3:0];
        is_greater[3:0] = is_greater_vec[3:0];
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

  // ------------------------------------------------------------------
  // min / max / abs / clip
  // ------------------------------------------------------------------
  logic [31:0] result_minmax, minmax_b, clip_result;
  logic [ 3:0] sel_minmax;
  logic        do_min;

  assign minmax_b = (operator_i == ALU_ABS) ? adder_result : operand_b_i;
  assign do_min   = (operator_i == ALU_MIN) || (operator_i == ALU_MINU) ||
                    (operator_i == ALU_CLIP) || (operator_i == ALU_CLIPU);
  assign sel_minmax = is_greater ^ {4{do_min}};
  assign result_minmax[31:24] = sel_minmax[3] ? operand_a_i[31:24] : minmax_b[31:24];
  assign result_minmax[23:16] = sel_minmax[2] ? operand_a_i[23:16] : minmax_b[23:16];
  assign result_minmax[15:8]  = sel_minmax[1] ? operand_a_i[15:8]  : minmax_b[15:8];
  assign result_minmax[7:0]   = sel_minmax[0] ? operand_a_i[7:0]   : minmax_b[7:0];

  always_comb begin
    if (operator_i == ALU_CLIPU) begin
      clip_result = (operand_a_i[31] || is_equal_clip) ? 32'b0 : result_minmax;
    end else begin
      clip_result = (adder_sign33 || is_equal_clip) ? ~operand_b_i : result_minmax;
    end
  end

  // ------------------------------------------------------------------
  // shuffle / pack / extract / insert
  // ------------------------------------------------------------------
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0]      shuffle_reg_sel;
  logic [1:0]      shuffle_reg1_sel, shuffle_reg0_sel;
  logic [3:0]      shuffle_through;
  logic [31:0]     shuffle_r1, shuffle_r0, shuffle_r1_in, shuffle_r0_in;
  logic [31:0]     shuffle_result, pack_result;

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
        end else begin
          shuffle_reg_sel = 4'b0011;
        end
      end

      ALU_PCKHI: begin
        shuffle_reg1_sel = 2'b00;
        if (vector_mode_i == VEC_MODE8) begin
          shuffle_through = 4'b1100;
          shuffle_reg_sel = 4'b0100;
        end else begin
          shuffle_reg_sel = 4'b0011;
        end
      end

      ALU_SHUF2: begin
        unique case (vector_mode_i)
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
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_reg0_sel = 2'b00;
            unique case (imm_vec_ext_i)
              2'b00: shuffle_reg_sel[3:0] = 4'b1110;
              2'b01: shuffle_reg_sel[3:0] = 4'b1101;
              2'b10: shuffle_reg_sel[3:0] = 4'b1011;
              2'b11: shuffle_reg_sel[3:0] = 4'b0111;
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
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3] = imm_vec_ext_i[1:0];
            shuffle_byte_sel[2] = imm_vec_ext_i[1:0];
            shuffle_byte_sel[1] = imm_vec_ext_i[1:0];
            shuffle_byte_sel[0] = imm_vec_ext_i[1:0];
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
        unique case (vector_mode_i)
          VEC_MODE8:  shuffle_byte_sel = {2'b00, 2'b00, 2'b00, 2'b00};
          VEC_MODE16: shuffle_byte_sel = {2'b01, 2'b00, 2'b01, 2'b00};
          default: ;
        endcase
      end

      ALU_PCKHI: begin
        unique case (vector_mode_i)
          VEC_MODE8:  shuffle_byte_sel = {2'b00, 2'b00, 2'b00, 2'b00};
          VEC_MODE16: shuffle_byte_sel = {2'b11, 2'b10, 2'b11, 2'b10};
          default: ;
        endcase
      end

      ALU_SHUF2, ALU_SHUF: begin
        unique case (vector_mode_i)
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

      ALU_INS: shuffle_byte_sel = {2'b11, 2'b10, 2'b01, 2'b00};
      default: ;
    endcase
  end

  assign shuffle_r0_in = shuffle_reg0_sel[1] ? operand_a_i :
                         (shuffle_reg0_sel[0] ? {2{operand_a_i[15:0]}} : {4{operand_a_i[7:0]}});
  assign shuffle_r1_in = shuffle_reg1_sel[1] ? {{8{operand_a_i[31]}}, {8{operand_a_i[23]}},
                                               {8{operand_a_i[15]}}, {8{operand_a_i[7]}}} :
                         (shuffle_reg1_sel[0] ? operand_c_i : operand_b_i);

  genvar q;
  generate
    for (q = 0; q < 4; q++) begin : gen_shuf
      assign shuffle_r0[8*q +: 8] = shuffle_byte_sel[q][1] ?
             (shuffle_byte_sel[q][0] ? shuffle_r0_in[31:24] : shuffle_r0_in[23:16]) :
             (shuffle_byte_sel[q][0] ? shuffle_r0_in[15:8]  : shuffle_r0_in[7:0]);
      assign shuffle_r1[8*q +: 8] = shuffle_byte_sel[q][1] ?
             (shuffle_byte_sel[q][0] ? shuffle_r1_in[31:24] : shuffle_r1_in[23:16]) :
             (shuffle_byte_sel[q][0] ? shuffle_r1_in[15:8]  : shuffle_r1_in[7:0]);
      assign shuffle_result[8*q +: 8] = shuffle_reg_sel[q] ? shuffle_r1[8*q +: 8] : shuffle_r0[8*q +: 8];
      assign pack_result[8*q +: 8]    = shuffle_through[q] ? shuffle_result[8*q +: 8] : operand_c_i[8*q +: 8];
    end
  endgenerate

  // ------------------------------------------------------------------
  // bit counting
  // ------------------------------------------------------------------
  logic [31:0] ff_input;
  logic [ 5:0] cnt_result, clb_result, bitop_result;
  logic [ 4:0] ff1_result, fl1_result;
  logic        ff_no_one;

  cv32e40p_popcnt popcnt_i (.in_i(operand_a_i), .result_o(cnt_result));

  always_comb begin
    ff_input = '0;
    case (operator_i)
      ALU_FF1: ff_input = operand_a_i;
      ALU_DIVU, ALU_REMU, ALU_FL1: ff_input = operand_a_rev;
      ALU_DIV, ALU_REM, ALU_CLB:   ff_input = operand_a_i[31] ? operand_a_neg_rev : operand_a_rev;
      default: ;
    endcase
  end

  ff_one32 ff_one_i (.in_i(ff_input), .first_one_o(ff1_result), .no_ones_o(ff_no_one));

  assign fl1_result = 5'd31 - ff1_result;
  assign clb_result = {1'b0, ff1_result} - 6'd1;

  always_comb begin
    bitop_result = '0;
    case (operator_i)
      ALU_FF1: bitop_result = ff_no_one ? 6'd32 : {1'b0, ff1_result};
      ALU_FL1: bitop_result = ff_no_one ? 6'd32 : {1'b0, fl1_result};
      ALU_CNT: bitop_result = cnt_result;
      ALU_CLB: begin
        if (ff_no_one) bitop_result = operand_a_i[31] ? 6'd31 : 6'd0;
        else           bitop_result = clb_result;
      end
      default: ;
    endcase
  end

  // ------------------------------------------------------------------
  // bit manipulation
  // ------------------------------------------------------------------
  logic        extract_sign;
  logic [31:0] bextins_and, bextins_result, bclr_result, bset_result;

  assign extract_sign   = (operator_i == ALU_BEXT) & shift_result[bmask_a_i];
  assign bextins_and    = (operator_i == ALU_BINS) ? operand_c_i : {32{extract_sign}};
  assign bextins_result = (bmask & shift_result) | (bextins_and & bmask_inv);
  assign bclr_result    = operand_a_i & bmask_inv;
  assign bset_result    = operand_a_i | bmask;

  // ------------------------------------------------------------------
  // bit reverse
  // ------------------------------------------------------------------
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;

  generate
    for (j = 0; j < 32; j++) begin : gen_radix_2_rev
      assign radix_2_rev[j] = shift_result[31-j];
    end
    for (j = 0; j < 16; j++) begin : gen_radix_4_rev
      assign radix_4_rev[2*j+1:2*j] = shift_result[31-j*2:31-j*2-1];
    end
    for (j = 0; j < 10; j++) begin : gen_radix_8_rev
      assign radix_8_rev[3*j+2:3*j] = shift_result[31-j*3:31-j*3-2];
    end
  endgenerate
  assign radix_8_rev[31:30] = 2'b0;

  always_comb begin
    unique case (bmask_a_i[1:0])
      2'b00:   reverse_result = radix_2_rev;
      2'b01:   reverse_result = radix_4_rev;
      2'b10:   reverse_result = radix_8_rev;
      default: reverse_result = radix_2_rev;
    endcase
  end

  // ------------------------------------------------------------------
  // divider
  // ------------------------------------------------------------------
  logic [31:0] result_div;
  logic        div_ready;
  logic [ 5:0] div_shift_int;

  assign div_signed      = operator_i[0];
  assign div_op_a_signed = operand_a_i[31] & div_signed;
  assign div_shift_int   = ff_no_one ? 6'd31 : clb_result;
  assign div_shift       = div_shift_int + (div_op_a_signed ? 6'd0 : 6'd1);
  assign div_valid       = enable_i & ((operator_i == ALU_DIV) || (operator_i == ALU_DIVU) ||
                                       (operator_i == ALU_REM) || (operator_i == ALU_REMU));

  cv32e40p_alu_div alu_div_i (
      .Clk_CI       (clk),
      .Rst_RBI      (rst_n),
      .OpA_DI       (operand_b_i),
      .OpB_DI       (shift_result),
      .OpBShift_DI  (div_shift),
      .OpBIsZero_SI (operand_a_i == 32'b0),
      .OpBSign_SI   (div_op_a_signed),
      .OpCode_SI    (operator_i[1:0]),
      .Res_DO       (result_div),
      .InVld_SI     (div_valid),
      .OutRdy_SI    (ex_ready_i),
      .OutVld_SO    (div_ready)
  );

  // ------------------------------------------------------------------
  // result mux
  // ------------------------------------------------------------------
  always_comb begin
    result_o = '0;
    unique case (operator_i)
      ALU_AND: result_o = operand_a_i & operand_b_i;
      ALU_OR:  result_o = operand_a_i | operand_b_i;
      ALU_XOR: result_o = operand_a_i ^ operand_b_i;

      ALU_ADD, ALU_ADDR, ALU_ADDU, ALU_ADDUR,
      ALU_SUB, ALU_SUBR, ALU_SUBU, ALU_SUBUR,
      ALU_SLL, ALU_SRL, ALU_SRA, ALU_ROR: result_o = shift_result;

      ALU_BINS, ALU_BEXT, ALU_BEXTU: result_o = bextins_result;
      ALU_BCLR: result_o = bclr_result;
      ALU_BSET: result_o = bset_result;
      ALU_BREV: result_o = reverse_result;

      ALU_SHUF, ALU_SHUF2, ALU_PCKLO, ALU_PCKHI,
      ALU_EXT, ALU_EXTS, ALU_INS: result_o = pack_result;

      ALU_MIN, ALU_MINU, ALU_MAX, ALU_MAXU: result_o = result_minmax;

      ALU_ABS: result_o = is_clpx_i ? {adder_result[31:16], operand_a_i[15:0]} : result_minmax;

      ALU_CLIP, ALU_CLIPU: result_o = clip_result;

      ALU_EQ, ALU_NE, ALU_GTU, ALU_GEU, ALU_LTU, ALU_LEU,
      ALU_GTS, ALU_GES, ALU_LTS, ALU_LES: begin
        result_o[31:24] = {8{cmp_result[3]}};
        result_o[23:16] = {8{cmp_result[2]}};
        result_o[15:8]  = {8{cmp_result[1]}};
        result_o[7:0]   = {8{cmp_result[0]}};
      end

      ALU_SLTS, ALU_SLTU, ALU_SLETS, ALU_SLETU: result_o = {31'b0, comparison_result_o};
      ALU_FF1, ALU_FL1, ALU_CLB, ALU_CNT:       result_o = {26'h0, bitop_result[5:0]};
      ALU_DIV, ALU_DIVU, ALU_REM, ALU_REMU:     result_o = result_div;
      default: ;
    endcase
  end

  assign ready_o = div_ready;

endmodule

// -----------------------------------------------------------------------------
// 32-bit Sklansky prefix adder with carry-in and lane-boundary carry breaks
// -----------------------------------------------------------------------------
module alu_add32 (
    input  logic [31:0] a,
    input  logic [31:0] b,
    input  logic        cin,
    input  logic        m16,
    input  logic        m8,
    output logic [31:0] sum,
    output logic        cout
);
  logic [31:0] ps, g, p;
  genvar i;
  generate
    for (i = 0; i < 32; i++) begin : g_ps
      assign ps[i] = a[i] ^ b[i];
    end
  endgenerate

  always_comb begin
    for (int idx = 0; idx < 32; idx++) begin
      g[idx] = a[idx] & b[idx];
      p[idx] = ps[idx];
    end
    // carry-in folded into bit 0
    g[0] = g[0] | (ps[0] & cin);
    // lane boundary breaks: force the boundary bit to generate exactly cin
    if (m8) begin
      g[7] = cin;  p[7] = 1'b0;
      g[15] = cin; p[15] = 1'b0;
      g[23] = cin; p[23] = 1'b0;
    end else if (m16) begin
      g[15] = cin; p[15] = 1'b0;
    end
  end

  logic [31:0] G [0:5];
  logic [31:0] P [0:5];
  assign G[0] = g;
  assign P[0] = p;

  genvar l, kk;
  generate
    for (l = 0; l < 5; l++) begin : g_lvl
      for (kk = 0; kk < 32; kk++) begin : g_idx
        if ((kk >> l) & 1) begin : g_c
          localparam int J = (kk & ~((1 << (l + 1)) - 1)) + (1 << l) - 1;
          assign G[l+1][kk] = G[l][kk] | (P[l][kk] & G[l][J]);
          assign P[l+1][kk] = P[l][kk] & P[l][J];
        end else begin : g_w
          assign G[l+1][kk] = G[l][kk];
          assign P[l+1][kk] = P[l][kk];
        end
      end
    end
  endgenerate

  logic [31:0] carry;
  assign carry[0] = cin;
  generate
    for (i = 1; i < 32; i++) begin : g_carry
      assign carry[i] = G[5][i-1];
    end
  endgenerate
  assign sum  = ps ^ carry;
  assign cout = G[5][31];
endmodule

// -----------------------------------------------------------------------------
// popcount
// -----------------------------------------------------------------------------
module cv32e40p_popcnt (
    input  logic [31:0] in_i,
    output logic [ 5:0] result_o
);
  logic [15:0][1:0] cnt_l1;
  logic [ 7:0][2:0] cnt_l2;
  logic [ 3:0][3:0] cnt_l3;
  logic [ 1:0][4:0] cnt_l4;
  genvar l, m, n, p;
  generate
    for (l = 0; l < 16; l++) begin : gen_cnt_l1
      assign cnt_l1[l] = {1'b0, in_i[2*l]} + {1'b0, in_i[2*l+1]};
    end
    for (m = 0; m < 8; m++) begin : gen_cnt_l2
      assign cnt_l2[m] = {1'b0, cnt_l1[2*m]} + {1'b0, cnt_l1[2*m+1]};
    end
    for (n = 0; n < 4; n++) begin : gen_cnt_l3
      assign cnt_l3[n] = {1'b0, cnt_l2[2*n]} + {1'b0, cnt_l2[2*n+1]};
    end
    for (p = 0; p < 2; p++) begin : gen_cnt_l4
      assign cnt_l4[p] = {1'b0, cnt_l3[2*p]} + {1'b0, cnt_l3[2*p+1]};
    end
  endgenerate
  assign result_o = {1'b0, cnt_l4[0]} + {1'b0, cnt_l4[1]};
endmodule

// -----------------------------------------------------------------------------
// hierarchical find-first-one (LSB first)
// -----------------------------------------------------------------------------
module ff_one32 (
    input  logic [31:0] in_i,
    output logic [ 4:0] first_one_o,
    output logic        no_ones_o
);
  logic [3:0]       any_b;
  logic [3:0][2:0]  idx_b;
  genvar b;
  generate
    for (b = 0; b < 4; b++) begin : g_byte
      logic [7:0] v;
      logic       lo4;
      logic [3:0] sub;
      assign v       = in_i[8*b +: 8];
      assign any_b[b] = |v;
      assign lo4     = |v[3:0];
      assign sub     = lo4 ? v[3:0] : v[7:4];
      assign idx_b[b][2] = ~lo4;
      assign idx_b[b][1] = ~(|sub[1:0]);
      assign idx_b[b][0] = idx_b[b][1] ? ~sub[2] : ~sub[0];
    end
  endgenerate

  logic [1:0] hi;
  assign hi[1] = ~(any_b[0] | any_b[1]);
  assign hi[0] = ~any_b[0] & (any_b[1] | ~any_b[2]);

  logic [2:0] lo;
  always_comb begin
    unique case (hi)
      2'b00:   lo = idx_b[0];
      2'b01:   lo = idx_b[1];
      2'b10:   lo = idx_b[2];
      default: lo = idx_b[3];
    endcase
  end

  assign first_one_o = {hi, lo};
  assign no_ones_o   = ~(|any_b);
endmodule

// -----------------------------------------------------------------------------
// serial divider (behaviourally identical to the reference, subtractor reused as
// the magnitude comparator)
// -----------------------------------------------------------------------------
module cv32e40p_alu_div #(
    parameter C_WIDTH     = 32,
    parameter C_LOG_WIDTH = 6
) (
    input  logic                   Clk_CI,
    input  logic                   Rst_RBI,
    input  logic [    C_WIDTH-1:0] OpA_DI,
    input  logic [    C_WIDTH-1:0] OpB_DI,
    input  logic [C_LOG_WIDTH-1:0] OpBShift_DI,
    input  logic                   OpBIsZero_SI,
    input  logic                   OpBSign_SI,
    input  logic [            1:0] OpCode_SI,
    input  logic                   InVld_SI,
    input  logic                   OutRdy_SI,
    output logic                   OutVld_SO,
    output logic [    C_WIDTH-1:0] Res_DO
);
  logic [C_WIDTH-1:0] ResReg_DP, ResReg_DN, ResReg_DP_rev;
  logic [C_WIDTH-1:0] AReg_DP, AReg_DN, BReg_DP, BReg_DN;
  logic RemSel_SN, RemSel_SP, CompInv_SN, CompInv_SP, ResInv_SN, ResInv_SP;
  logic [C_WIDTH-1:0] AddMux_D, AddOut_D, AddTmp_D, BMux_D, OutMux_D;
  logic [C_LOG_WIDTH-1:0] Cnt_DP, Cnt_DN;
  logic CntZero_S;
  logic ARegEn_S, BRegEn_S, ResRegEn_S, ABComp_S, PmSel_S, LoadEn_S;
  logic AddSub_S, AddCout_S, AddNz_S, AddGt_S, AddEq_S;
  enum logic [1:0] {IDLE, DIVIDE, FINISH} State_SN, State_SP;

  assign PmSel_S  = LoadEn_S & ~(OpCode_SI[0] & (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI));
  assign AddSub_S = ~PmSel_S;
  assign AddMux_D = (LoadEn_S) ? OpA_DI : BReg_DP;
  assign AddTmp_D = (LoadEn_S) ? {C_WIDTH{1'b0}} : AReg_DP;
  assign {AddCout_S, AddOut_D} = {1'b0, AddTmp_D} +
                                 {1'b0, (AddMux_D ^ {C_WIDTH{AddSub_S}})} + AddSub_S;
  assign BMux_D   = (LoadEn_S) ? OpB_DI : {CompInv_SP, (BReg_DP[$high(BReg_DP):1])};

  genvar index;
  generate
    for (index = 0; index < C_WIDTH; index++) begin : gen_bit_swapping
      assign ResReg_DP_rev[index] = ResReg_DP[C_WIDTH-1-index];
    end
  endgenerate

  assign OutMux_D = (RemSel_SP) ? AReg_DP : ResReg_DP_rev;
  assign Res_DO   = (ResInv_SP) ? -$signed(OutMux_D) : OutMux_D;

  // in DIVIDE the adder always subtracts, so it doubles as the comparator
  assign AddNz_S  = |AddOut_D;
  assign AddGt_S  = AddCout_S & AddNz_S;
  assign AddEq_S  = AddCout_S & ~AddNz_S;
  assign ABComp_S = (AddEq_S | (AddGt_S ^ CompInv_SP)) & ((|AReg_DP) | OpBIsZero_SI);

  assign Cnt_DN    = (LoadEn_S) ? OpBShift_DI : (~CntZero_S) ? Cnt_DP - 1 : Cnt_DP;
  assign CntZero_S = ~(|Cnt_DP);

  always_comb begin : p_fsm
    State_SN   = State_SP;
    OutVld_SO  = 1'b0;
    LoadEn_S   = 1'b0;
    ARegEn_S   = 1'b0;
    BRegEn_S   = 1'b0;
    ResRegEn_S = 1'b0;
    case (State_SP)
      IDLE: begin
        OutVld_SO = 1'b1;
        if (InVld_SI) begin
          OutVld_SO = 1'b0;
          ARegEn_S  = 1'b1;
          BRegEn_S  = 1'b1;
          LoadEn_S  = 1'b1;
          State_SN  = DIVIDE;
        end
      end
      DIVIDE: begin
        ARegEn_S   = ABComp_S;
        BRegEn_S   = 1'b1;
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

  assign RemSel_SN  = (LoadEn_S) ? OpCode_SI[1] : RemSel_SP;
  assign CompInv_SN = (LoadEn_S) ? OpBSign_SI : CompInv_SP;
  assign ResInv_SN  = (LoadEn_S) ? (~OpBIsZero_SI | OpCode_SI[1]) & OpCode_SI[0] &
                                   (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI) : ResInv_SP;

  assign AReg_DN   = (ARegEn_S) ? AddOut_D : AReg_DP;
  assign BReg_DN   = (BRegEn_S) ? BMux_D : BReg_DP;
  assign ResReg_DN = (LoadEn_S) ? '0 : (ResRegEn_S) ? {ABComp_S, ResReg_DP[$high(ResReg_DP):1]} : ResReg_DP;

  always_ff @(posedge Clk_CI or negedge Rst_RBI) begin : p_regs
    if (~Rst_RBI) begin
      State_SP   <= IDLE;
      AReg_DP    <= '0;
      BReg_DP    <= '0;
      ResReg_DP  <= '0;
      Cnt_DP     <= '0;
      RemSel_SP  <= 1'b0;
      CompInv_SP <= 1'b0;
      ResInv_SP  <= 1'b0;
    end else begin
      State_SP   <= State_SN;
      AReg_DP    <= AReg_DN;
      BReg_DP    <= BReg_DN;
      ResReg_DP  <= ResReg_DN;
      Cnt_DP     <= Cnt_DN;
      RemSel_SP  <= RemSel_SN;
      CompInv_SP <= CompInv_SN;
      ResInv_SP  <= ResInv_SN;
    end
  end
endmodule
