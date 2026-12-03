// Optimized CV32E40P ALU (RV32IM + XPULP), behaviour-identical to starting_point.sv
module cv32e40p_alu
(
    input  logic        clk,
    input  logic        rst_n,
    input  logic        enable_i,
    input  logic [6:0]  operator_i,
    input  logic [31:0] operand_a_i,
    input  logic [31:0] operand_b_i,
    input  logic [31:0] operand_c_i,
    input  logic [1:0]  vector_mode_i,
    input  logic [4:0]  bmask_a_i,
    input  logic [4:0]  bmask_b_i,
    input  logic [1:0]  imm_vec_ext_i,
    input  logic        is_clpx_i,
    input  logic        is_subrot_i,
    input  logic [1:0]  clpx_shift_i,
    output logic [31:0] result_o,
    output logic        comparison_result_o,
    output logic        ready_o,
    input  logic        ex_ready_i
);

  localparam logic [6:0] ALU_ADD = 7'b0011000, ALU_SUB = 7'b0011001, ALU_ADDU = 7'b0011010,
                       ALU_SUBU = 7'b0011011, ALU_ADDR = 7'b0011100, ALU_SUBR = 7'b0011101,
                       ALU_ADDUR = 7'b0011110, ALU_SUBUR = 7'b0011111, ALU_AND = 7'b0010101,
                       ALU_OR = 7'b0101110, ALU_XOR = 7'b0101111, ALU_SRA = 7'b0100100,
                       ALU_SRL = 7'b0100101, ALU_ROR = 7'b0100110, ALU_SLL = 7'b0100111,
                       ALU_BEXT = 7'b0101000, ALU_BEXTU = 7'b0101001, ALU_BINS = 7'b0101010,
                       ALU_BCLR = 7'b0101011, ALU_BSET = 7'b0101100, ALU_BREV = 7'b1001001,
                       ALU_FF1 = 7'b0110110, ALU_FL1 = 7'b0110111, ALU_CNT = 7'b0110100,
                       ALU_CLB = 7'b0110101, ALU_EXTS = 7'b0111110, ALU_EXT = 7'b0111111,
                       ALU_INS = 7'b0101101, ALU_MIN = 7'b0010000, ALU_MINU = 7'b0010001,
                       ALU_MAX = 7'b0010010, ALU_MAXU = 7'b0010011, ALU_ABS = 7'b0010100,
                       ALU_CLIP = 7'b0010110, ALU_CLIPU = 7'b0010111, ALU_SHUF = 7'b0111010,
                       ALU_SHUF2 = 7'b0111011, ALU_PCKLO = 7'b0111000, ALU_PCKHI = 7'b0111001;

  logic [6:0] op;
  assign op = operator_i;

  logic mode16, mode8;
  assign mode16 = (vector_mode_i == 2'b10);
  assign mode8  = (vector_mode_i == 2'b11);
  assign mode32 = (vector_mode_i == 2'b00);

  logic is_add, is_sub_c, is_addu, is_subu, is_addr, is_subr, is_addur, is_subur;
  assign is_add   = (op == ALU_ADD);
  assign is_sub_c = (op == ALU_SUB);
  assign is_addu  = (op == ALU_ADDU);
  assign is_subu  = (op == ALU_SUBU);
  assign is_addr  = (op == ALU_ADDR);
  assign is_subr  = (op == ALU_SUBR);
  assign is_addur = (op == ALU_ADDUR);
  assign is_subur = (op == ALU_SUBUR);

  logic is_addfam, is_round;
  assign is_addfam = (op[6:3] == 4'b0011);
  assign is_round  = is_addfam & op[2];

  logic is_divu, is_div, is_remu, is_rem, is_divop, div_signed;
  assign is_divu  = (op == 7'b0110000);
  assign is_div   = (op == 7'b0110001);
  assign is_remu  = (op == 7'b0110010);
  assign is_rem   = (op == 7'b0110011);
  assign is_divop = (op[6:2] == 5'b01100);
  assign div_signed = op[0];

  // ------------------------------------------------------------------
  // adder
  // ------------------------------------------------------------------
  logic       adder_op_b_negate;
  logic [31:0] adder_op_a, adder_op_b;
  logic [35:0] adder_in_a, adder_in_b;
  logic [36:0] adder_result_expanded;
  logic [31:0] adder_result;
  assign adder_op_b_negate = is_sub_c | is_subr | is_subu | is_subur | is_subrot_i;
  assign adder_op_a = (op == ALU_ABS) ? ~operand_a_i :
                      (is_subrot_i ? {operand_b_i[15:0], operand_a_i[31:16]} : operand_a_i);
  assign adder_op_b = adder_op_b_negate ?
                      (is_subrot_i ? ~{operand_a_i[15:0], operand_b_i[31:16]} : ~operand_b_i) :
                      operand_b_i;

  always_comb begin
    adder_in_a = {1'b1, adder_op_a[31:24], 1'b1, adder_op_a[23:16], 1'b1, adder_op_a[15:8],
                  1'b1, adder_op_a[7:0], 1'b1};
    adder_in_b = {1'b0, adder_op_b[31:24], 1'b0, adder_op_b[23:16], 1'b0, adder_op_b[15:8],
                  1'b0, adder_op_b[7:0], 1'b0};
    if (adder_op_b_negate | (op == ALU_ABS) | (op == ALU_CLIP)) begin
      adder_in_b[0] = 1'b1;
      if (mode16) adder_in_b[18] = 1'b1;
      if (mode8) begin
        adder_in_b[9]  = 1'b1;
        adder_in_b[18] = 1'b1;
        adder_in_b[27] = 1'b1;
      end
    end else begin
      if (mode16) adder_in_a[18] = 1'b0;
      if (mode8) begin
        adder_in_a[9]  = 1'b0;
        adder_in_a[18] = 1'b0;
        adder_in_a[27] = 1'b0;
      end
    end
  end

  logic [31:0] adder_sum;
  logic        adder_carry;
  alu_pfx_add #(.N(37)) u_add (
      .a_i({adder_op_a[31], adder_in_a}), .b_i({adder_op_b[31], adder_in_b}), .ci_i(1'b0),
      .s_o(adder_result_expanded), .co_o());
  assign adder_result = {adder_result_expanded[35:28], adder_result_expanded[26:19],
                         adder_result_expanded[17:10], adder_result_expanded[8:1]};

  // rounding
  logic [31:0] bmask, bmask_first, bmask_inv;
  assign bmask_first = 32'hFFFFFFFE << bmask_a_i;
  assign bmask       = (~bmask_first) << bmask_b_i;
  assign bmask_inv   = ~bmask;

  logic [31:0] adder_round_result;
  alu_pfx_add #(.N(32)) u_round (
      .a_i(adder_result), .b_i(is_round ? {1'b0, bmask[31:1]} : 32'b0), .ci_i(1'b0),
      .s_o(adder_round_result), .co_o());

  // ------------------------------------------------------------------
  // bit reverse helpers
  // ------------------------------------------------------------------
  logic [31:0] operand_a_rev, operand_a_neg_rev, operand_b_rev;
  genvar k;
  generate
    for (k = 0; k < 32; k++) begin : g_rev
      assign operand_a_rev[k]     = operand_a_i[31-k];
      assign operand_a_neg_rev[k] = ~operand_a_i[31-k];
      assign operand_b_rev[k]     = operand_b_i[31-k];
    end
  endgenerate

  // ------------------------------------------------------------------
  // shifter
  // ------------------------------------------------------------------
  logic       shift_left, shift_use_round, shift_arithmetic;
  logic [31:0] shift_amt, shift_amt_left, shift_amt_int, shift_amt_norm;
  logic [31:0] shift_op_a, shift_result, shift_right_result, shift_left_result;
  logic [15:0] clpx_shift_ex;

  assign shift_left = (op == ALU_SLL) | (op == ALU_BINS) | (op == ALU_FL1) | (op == ALU_CLB) |
                      is_divop | (op == ALU_BREV);
  assign shift_use_round = is_addfam;
  assign shift_arithmetic = (op == ALU_SRA) | (op == ALU_BEXT) | (is_add | is_sub_c | is_addr | is_subr);

  assign shift_amt = div_valid ? div_shift : operand_b_i;
  always_comb begin
    shift_amt_left = shift_amt;
    if (mode16) begin
      shift_amt_left[15:0]  = shift_amt[31:16];
      shift_amt_left[31:16] = shift_amt[15:0];
    end else if (mode8) begin
      shift_amt_left[7:0]   = shift_amt[31:24];
      shift_amt_left[15:8]  = shift_amt[23:16];
      shift_amt_left[23:16] = shift_amt[15:8];
      shift_amt_left[31:24] = shift_amt[7:0];
    end
  end

  assign clpx_shift_ex  = $unsigned(clpx_shift_i);
  assign shift_amt_norm = is_clpx_i ? {clpx_shift_ex, clpx_shift_ex} : {4{3'b000, bmask_b_i}};

  assign shift_op_a    = shift_left ? operand_a_rev :
                         (shift_use_round ? adder_round_result : operand_a_i);
  assign shift_amt_int = shift_use_round ? shift_amt_norm :
                         (shift_left ? shift_amt_left : shift_amt);

  logic [63:0] shift_op_a_32;
  assign shift_op_a_32 = (op == ALU_ROR) ? {shift_op_a, shift_op_a} :
                         $signed({{32{shift_arithmetic & shift_op_a[31]}}, shift_op_a});

  always_comb begin
    if (mode16) begin
      shift_right_result[31:16] = $signed({shift_arithmetic & shift_op_a[31], shift_op_a[31:16]}) >>> shift_amt_int[19:16];
      shift_right_result[15:0]  = $signed({shift_arithmetic & shift_op_a[15], shift_op_a[15:0]}) >>> shift_amt_int[3:0];
    end else if (mode8) begin
      shift_right_result[31:24] = $signed({shift_arithmetic & shift_op_a[31], shift_op_a[31:24]}) >>> shift_amt_int[26:24];
      shift_right_result[23:16] = $signed({shift_arithmetic & shift_op_a[23], shift_op_a[23:16]}) >>> shift_amt_int[18:16];
      shift_right_result[15:8]  = $signed({shift_arithmetic & shift_op_a[15], shift_op_a[15:8]}) >>> shift_amt_int[10:8];
      shift_right_result[7:0]   = $signed({shift_arithmetic & shift_op_a[7],  shift_op_a[7:0]})  >>> shift_amt_int[2:0];
    end else begin
      shift_right_result = shift_op_a_32 >> shift_amt_int[4:0];
    end
  end

  generate
    for (k = 0; k < 32; k++) begin : g_shift_left_result
      assign shift_left_result[k] = shift_right_result[31-k];
    end
  endgenerate
  assign shift_result = shift_left ? shift_left_result : shift_right_result;

  // ------------------------------------------------------------------
  // comparisons
  // ------------------------------------------------------------------
  logic [3:0] cmp_signed, is_equal_vec, is_greater_vec, is_equal, is_greater, cmp_result;
  logic       is_equal_clip;

  assign is_equal_clip = (operand_a_i == (op == ALU_CLIPU ? 32'b0 : ~operand_b_i));

  always_comb begin
    cmp_signed = 4'b0;
    case (op)
      7'b0001000, 7'b0001010, 7'b0000000, 7'b0000100, 7'b0000010, 7'b0000110,
      ALU_MIN, ALU_MAX, ALU_ABS, ALU_CLIP, ALU_CLIPU: begin
        if (mode8)       cmp_signed = 4'b1111;
        else if (mode16) cmp_signed = 4'b1010;
        else             cmp_signed = 4'b1000;
      end
      default: ;
    endcase
  end

  generate
    for (k = 0; k < 4; k++) begin : g_cmp
      assign is_equal_vec[k]   = (operand_a_i[8*k+7:8*k] == operand_b_i[8*k+7:8*k]);
      assign is_greater_vec[k] = $signed({operand_a_i[8*k+7] & cmp_signed[k], operand_a_i[8*k+7:8*k]}) >
                                 $signed({operand_b_i[8*k+7] & cmp_signed[k], operand_b_i[8*k+7:8*k]});
    end
  endgenerate

  always_comb begin
    is_equal[3:0]   = {4{is_equal_vec[3] & is_equal_vec[2] & is_equal_vec[1] & is_equal_vec[0]}};
    is_greater[3:0] = {4{is_greater_vec[3] | (is_equal_vec[3] & (is_greater_vec[2] |
                        (is_equal_vec[2] & (is_greater_vec[1] | (is_equal_vec[1] & is_greater_vec[0])))))}};
    if (mode16) begin
      is_equal[1:0]   = {2{is_equal_vec[0] & is_equal_vec[1]}};
      is_equal[3:2]   = {2{is_equal_vec[2] & is_equal_vec[3]}};
      is_greater[1:0] = {2{is_greater_vec[1] | (is_equal_vec[1] & is_greater_vec[0])}};
      is_greater[3:2] = {2{is_greater_vec[3] | (is_equal_vec[3] & is_greater_vec[2])}};
    end else if (mode8) begin
      is_equal[3:0]   = is_equal_vec;
      is_greater[3:0] = is_greater_vec;
    end
  end

  always_comb begin
    cmp_result = is_equal;
    case (op)
      7'b0001100:                            cmp_result = is_equal;                // EQ
      7'b0001101:                            cmp_result = ~is_equal;              // NE
      7'b0001000, 7'b0001001:                cmp_result = is_greater;             // GTS GTU
      7'b0001010, 7'b0001011:                cmp_result = is_greater | is_equal;  // GES GEU
      7'b0000000, 7'b0000010, 7'b0000001, 7'b0000011: cmp_result = ~(is_greater | is_equal); // LTS SLTS LTU SLTU
      7'b0000110, 7'b0000111, 7'b0000100, 7'b0000101: cmp_result = ~is_greater;   // SLETS SLETU LES LEU
      default: ;
    endcase
  end

  assign comparison_result_o = cmp_result[3];

  // minmax
  logic [31:0] result_minmax, minmax_b;
  logic [3:0] sel_minmax;
  logic       do_min;

  assign minmax_b    = (op == ALU_ABS) ? adder_result : operand_b_i;
  assign do_min      = (op == ALU_MIN) | (op == ALU_MINU) | (op == ALU_CLIP) | (op == ALU_CLIPU);
  assign sel_minmax  = is_greater ^ {4{do_min}};
  assign result_minmax[31:24] = sel_minmax[3] ? operand_a_i[31:24] : minmax_b[31:24];
  assign result_minmax[23:16] = sel_minmax[2] ? operand_a_i[23:16] : minmax_b[23:16];
  assign result_minmax[15:8]  = sel_minmax[1] ? operand_a_i[15:8]  : minmax_b[15:8];
  assign result_minmax[7:0]   = sel_minmax[0] ? operand_a_i[7:0]   : minmax_b[7:0];

  // clip
  logic [31:0] clip_result;
  always_comb begin
    if (op == ALU_CLIPU) begin
      clip_result = (operand_a_i[31] | is_equal_clip) ? 32'b0 : result_minmax;
    end else begin
      clip_result = (adder_result_expanded[36] | is_equal_clip) ? ~operand_b_i : result_minmax;
    end
  end

  // ------------------------------------------------------------------
  // shuffle / pack / extract / insert
  // ------------------------------------------------------------------
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0]      shuffle_reg_sel;
  logic [1:0]      shuffle_reg1_sel, shuffle_reg0_sel;
  logic [3:0]      shuffle_through;
  logic [31:0] shuffle_r1, shuffle_r0, shuffle_r1_in, shuffle_r0_in, shuffle_result, pack_result;

  always_comb begin
    shuffle_reg_sel  = '0;
    shuffle_reg1_sel = 2'b01;
    shuffle_reg0_sel = 2'b10;
    shuffle_through  = '1;
    case (op)
      ALU_EXT, ALU_EXTS: begin
        if (op == ALU_EXTS) shuffle_reg1_sel = 2'b11;
        if (mode8) begin
          shuffle_reg_sel[3:1] = 3'b111;
          shuffle_reg_sel[0]   = 1'b0;
        end else begin
          shuffle_reg_sel[3:2] = 2'b11;
          shuffle_reg_sel[1:0] = 2'b00;
        end
      end
      ALU_PCKLO: begin
        shuffle_reg1_sel = 2'b00;
        if (mode8) begin
          shuffle_through = 4'b0011;
          shuffle_reg_sel = 4'b0001;
        end else begin
          shuffle_reg_sel = 4'b0011;
        end
      end
      ALU_PCKHI: begin
        shuffle_reg1_sel = 2'b00;
        if (mode8) begin
          shuffle_through = 4'b1100;
          shuffle_reg_sel = 4'b0100;
        end else begin
          shuffle_reg_sel = 4'b0011;
        end
      end
      ALU_SHUF2: begin
        if (mode8) begin
          shuffle_reg_sel[3] = ~operand_b_i[26];
          shuffle_reg_sel[2] = ~operand_b_i[18];
          shuffle_reg_sel[1] = ~operand_b_i[10];
          shuffle_reg_sel[0] = ~operand_b_i[2];
        end else if (mode16) begin
          shuffle_reg_sel[3] = ~operand_b_i[17];
          shuffle_reg_sel[2] = ~operand_b_i[17];
          shuffle_reg_sel[1] = ~operand_b_i[1];
          shuffle_reg_sel[0] = ~operand_b_i[1];
        end
      end
      ALU_INS: begin
        if (mode8) begin
          shuffle_reg0_sel = 2'b00;
          case (imm_vec_ext_i)
            2'b00: shuffle_reg_sel[3:0] = 4'b1110;
            2'b01: shuffle_reg_sel[3:0] = 4'b1101;
            2'b10: shuffle_reg_sel[3:0] = 4'b1011;
            2'b11: shuffle_reg_sel[3:0] = 4'b0111;
          endcase
        end else if (mode16) begin
          shuffle_reg0_sel   = 2'b01;
          shuffle_reg_sel[3] = ~imm_vec_ext_i[0];
          shuffle_reg_sel[2] = ~imm_vec_ext_i[0];
          shuffle_reg_sel[1] = imm_vec_ext_i[0];
          shuffle_reg_sel[0] = imm_vec_ext_i[0];
        end
      end
      default: ;
    endcase
  end

  always_comb begin
    shuffle_byte_sel = '0;
    case (op)
      ALU_EXTS, ALU_EXT: begin
        if (mode8) begin
          shuffle_byte_sel[3] = imm_vec_ext_i[1:0];
          shuffle_byte_sel[2] = imm_vec_ext_i[1:0];
          shuffle_byte_sel[1] = imm_vec_ext_i[1:0];
          shuffle_byte_sel[0] = imm_vec_ext_i[1:0];
        end else if (mode16) begin
          shuffle_byte_sel[3] = {imm_vec_ext_i[0], 1'b1};
          shuffle_byte_sel[2] = {imm_vec_ext_i[0], 1'b1};
          shuffle_byte_sel[1] = {imm_vec_ext_i[0], 1'b1};
          shuffle_byte_sel[0] = {imm_vec_ext_i[0], 1'b0};
        end
      end
      ALU_PCKLO: begin
        if (mode8) begin
          shuffle_byte_sel[3] = 2'b00;
          shuffle_byte_sel[2] = 2'b00;
          shuffle_byte_sel[1] = 2'b00;
          shuffle_byte_sel[0] = 2'b00;
        end else if (mode16) begin
          shuffle_byte_sel[3] = 2'b01;
          shuffle_byte_sel[2] = 2'b00;
          shuffle_byte_sel[1] = 2'b01;
          shuffle_byte_sel[0] = 2'b00;
        end
      end
      ALU_PCKHI: begin
        if (mode8) begin
          shuffle_byte_sel[3] = 2'b00;
          shuffle_byte_sel[2] = 2'b00;
          shuffle_byte_sel[1] = 2'b00;
          shuffle_byte_sel[0] = 2'b00;
        end else if (mode16) begin
          shuffle_byte_sel[3] = 2'b11;
          shuffle_byte_sel[2] = 2'b10;
          shuffle_byte_sel[1] = 2'b11;
          shuffle_byte_sel[0] = 2'b10;
        end
      end
      ALU_SHUF2, ALU_SHUF: begin
        if (mode8) begin
          shuffle_byte_sel[3] = operand_b_i[25:24];
          shuffle_byte_sel[2] = operand_b_i[17:16];
          shuffle_byte_sel[1] = operand_b_i[9:8];
          shuffle_byte_sel[0] = operand_b_i[1:0];
        end else if (mode16) begin
          shuffle_byte_sel[3] = {operand_b_i[16], 1'b1};
          shuffle_byte_sel[2] = {operand_b_i[16], 1'b0};
          shuffle_byte_sel[1] = {operand_b_i[0], 1'b1};
          shuffle_byte_sel[0] = {operand_b_i[0], 1'b0};
        end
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

  generate
    for (k = 0; k < 4; k++) begin : g_shuf
      assign shuffle_r0[8*k+7:8*k] = shuffle_byte_sel[k][1] ?
                                     (shuffle_byte_sel[k][0] ? shuffle_r0_in[31:24] : shuffle_r0_in[23:16]) :
                                     (shuffle_byte_sel[k][0] ? shuffle_r0_in[15:8]  : shuffle_r0_in[7:0]);
      assign shuffle_r1[8*k+7:8*k] = shuffle_byte_sel[k][1] ?
                                     (shuffle_byte_sel[k][0] ? shuffle_r1_in[31:24] : shuffle_r1_in[23:16]) :
                                     (shuffle_byte_sel[k][0] ? shuffle_r1_in[15:8]  : shuffle_r1_in[7:0]);
      assign shuffle_result[8*k+7:8*k] = shuffle_reg_sel[k] ? shuffle_r1[8*k+7:8*k] : shuffle_r0[8*k+7:8*k];
      assign pack_result[8*k+7:8*k]    = shuffle_through[k] ? shuffle_result[8*k+7:8*k] : operand_c_i[8*k+7:8*k];
    end
  endgenerate

  // ------------------------------------------------------------------
  // bit counting
  // ------------------------------------------------------------------
  logic [31:0] ff_input;
  logic [5:0]  cnt_result;
  logic [4:0]  ff1_result, fl1_result;
  logic        ff_no_one;
  logic [5:0]  bitop_result;

  cv32e40p_popcnt popcnt_i (.in_i(operand_a_i), .result_o(cnt_result));

  always_comb begin
    ff_input = '0;
    case (op)
      ALU_FF1:                ff_input = operand_a_i;
      7'b0110000, 7'b0110010, ALU_FL1: ff_input = operand_a_rev;
      7'b0110001, 7'b0110011, ALU_CLB: begin
        ff_input = operand_a_i[31] ? operand_a_neg_rev : operand_a_rev;
      end
      default: ;
    endcase
  end

  cv32e40p_ff_one ff_one_i (.in_i(ff_input), .first_one_o(ff1_result), .no_ones_o(ff_no_one));

  assign fl1_result = 5'd31 - ff1_result;

  always_comb begin
    bitop_result = '0;
    case (op)
      ALU_FF1: bitop_result = ff_no_one ? 6'd32 : {1'b0, ff1_result};
      ALU_FL1: bitop_result = ff_no_one ? 6'd32 : {1'b0, fl1_result};
      ALU_CNT: bitop_result = cnt_result;
      ALU_CLB: begin
        if (ff_no_one) begin
          if (operand_a_i[31]) bitop_result = 6'd31;
          else                 bitop_result = 6'd0;
        end else begin
          bitop_result = {1'b0, ff1_result} - 6'd1;
        end
      end
      default: ;
    endcase
  end

  // ------------------------------------------------------------------
  // bit manipulation
  // ------------------------------------------------------------------
  logic extract_sign;
  logic [31:0] bextins_and, bextins_result, bclr_result, bset_result;
  assign extract_sign    = (op == ALU_BEXT) & shift_result[bmask_a_i];
  assign bextins_and     = (op == ALU_BINS) ? operand_c_i : {32{extract_sign}};
  assign bextins_result  = (bmask & shift_result) | (bextins_and & bmask_inv);
  assign bclr_result     = operand_a_i & bmask_inv;
  assign bset_result     = operand_a_i | bmask;

  // bit reverse
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  logic [1:0]  radix_mux_sel;
  assign radix_mux_sel = bmask_a_i[1:0];
  generate
    for (k = 0; k < 32; k++) begin : g_radix_2
      assign radix_2_rev[k] = shift_result[31-k];
    end
    for (k = 0; k < 16; k++) begin : g_radix_4
      assign radix_4_rev[2*k+1:2*k] = shift_result[31-k*2:31-k*2-1];
    end
    for (k = 0; k < 10; k++) begin : g_radix_8
      assign radix_8_rev[3*k+2:3*k] = shift_result[31-k*3:31-k*3-2];
    end
    assign radix_8_rev[31:30] = 2'b0;
  endgenerate

  always_comb begin
    unique case (radix_mux_sel)
      2'b01:   reverse_result = radix_4_rev;
      2'b10:   reverse_result = radix_8_rev;
      default: reverse_result = radix_2_rev;
    endcase
  end

  // ------------------------------------------------------------------
  // divider
  // ------------------------------------------------------------------
  logic [31:0] result_div;
  logic        div_ready, div_valid, div_op_a_signed;
  logic [5:0]  div_shift, div_shift_int, clb_result;

  assign div_op_a_signed = operand_a_i[31] & div_signed;
  assign clb_result      = {1'b0, ff1_result} - 6'd1;
  assign div_shift_int   = ff_no_one ? 6'd31 : clb_result;
  assign div_shift       = div_shift_int + (div_op_a_signed ? 6'd0 : 6'd1);
  assign div_valid       = enable_i & is_divop;

  cv32e40p_alu_div alu_div_i (
      .Clk_CI(clk), .Rst_RBI(rst_n),
      .OpA_DI(operand_b_i), .OpB_DI(shift_left_result), .OpBShift_DI(div_shift),
      .OpBIsZero_SI(cnt_result == 0), .OpBSign_SI(div_op_a_signed), .OpCode_SI(op[1:0]),
      .Res_DO(result_div),
      .InVld_SI(div_valid), .OutRdy_SI(ex_ready_i), .OutVld_SO(div_ready));

  // ------------------------------------------------------------------
  // result mux
  // ------------------------------------------------------------------
  always_comb begin
    result_o = '0;
    unique case (op)
      ALU_AND:   result_o = operand_a_i & operand_b_i;
      ALU_OR:    result_o = operand_a_i | operand_b_i;
      ALU_XOR:   result_o = operand_a_i ^ operand_b_i;
      ALU_ADD, ALU_ADDR, ALU_ADDU, ALU_ADDUR, ALU_SUB, ALU_SUBR, ALU_SUBU, ALU_SUBUR,
      ALU_SLL, ALU_SRL, ALU_SRA, ALU_ROR:
                 result_o = shift_result;
      ALU_BINS, ALU_BEXT, ALU_BEXTU:
                 result_o = bextins_result;
      ALU_BCLR:  result_o = bclr_result;
      ALU_BSET:  result_o = bset_result;
      ALU_BREV:  result_o = reverse_result;
      ALU_SHUF, ALU_SHUF2, ALU_PCKLO, ALU_PCKHI, ALU_EXT, ALU_EXTS, ALU_INS:
                 result_o = pack_result;
      ALU_MIN, ALU_MINU, ALU_MAX, ALU_MAXU:
                 result_o = result_minmax;
      ALU_ABS:   result_o = is_clpx_i ? {adder_result[31:16], operand_a_i[15:0]} : result_minmax;
      ALU_CLIP, ALU_CLIPU:
                 result_o = clip_result;
      7'b0001100, 7'b0001101, 7'b0001001, 7'b0001011, 7'b0000001, 7'b0000101,
      7'b0001000, 7'b0001010, 7'b0000000, 7'b0000100: begin
        result_o = {{8{cmp_result[3]}}, {8{cmp_result[2]}}, {8{cmp_result[1]}}, {8{cmp_result[0]}}};
      end
      7'b0000010, 7'b0000011, 7'b0000110, 7'b0000111:
                 result_o = {31'b0, comparison_result_o};
      ALU_FF1, ALU_FL1, ALU_CLB, ALU_CNT:
                 result_o = {26'b0, bitop_result};
      7'b0110000, 7'b0110001, 7'b0110010, 7'b0110011:
                 result_o = result_div;
      default: ;
    endcase
  end

  assign ready_o = div_ready;

endmodule

`include "submodules.sv"
