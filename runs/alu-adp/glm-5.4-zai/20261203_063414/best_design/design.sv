// Optimized CV32E40P ALU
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

  localparam logic [6:0] ALU_ADD = 7'b0011000;
  localparam logic [6:0] ALU_SUB = 7'b0011001;
  localparam logic [6:0] ALU_ADDU = 7'b0011010;
  localparam logic [6:0] ALU_SUBU = 7'b0011011;
  localparam logic [6:0] ALU_ADDR = 7'b0011100;
  localparam logic [6:0] ALU_SUBR = 7'b0011101;
  localparam logic [6:0] ALU_ADDUR = 7'b0011110;
  localparam logic [6:0] ALU_SUBUR = 7'b0011111;
  localparam logic [6:0] ALU_XOR = 7'b0101111;
  localparam logic [6:0] ALU_OR = 7'b0101110;
  localparam logic [6:0] ALU_AND = 7'b0010101;
  localparam logic [6:0] ALU_SRA = 7'b0100100;
  localparam logic [6:0] ALU_SRL = 7'b0100101;
  localparam logic [6:0] ALU_ROR = 7'b0100110;
  localparam logic [6:0] ALU_SLL = 7'b0100111;
  localparam logic [6:0] ALU_BEXT = 7'b0101000;
  localparam logic [6:0] ALU_BEXTU = 7'b0101001;
  localparam logic [6:0] ALU_BINS = 7'b0101010;
  localparam logic [6:0] ALU_BCLR = 7'b0101011;
  localparam logic [6:0] ALU_BSET = 7'b0101100;
  localparam logic [6:0] ALU_BREV = 7'b1001001;
  localparam logic [6:0] ALU_FF1 = 7'b0110110;
  localparam logic [6:0] ALU_FL1 = 7'b0110111;
  localparam logic [6:0] ALU_CNT = 7'b0110100;
  localparam logic [6:0] ALU_CLB = 7'b0110101;
  localparam logic [6:0] ALU_EXTS = 7'b0111110;
  localparam logic [6:0] ALU_EXT = 7'b0111111;
  localparam logic [6:0] ALU_LTS = 7'b0000000;
  localparam logic [6:0] ALU_LTU = 7'b0000001;
  localparam logic [6:0] ALU_LES = 7'b0000100;
  localparam logic [6:0] ALU_LEU = 7'b0000101;
  localparam logic [6:0] ALU_GTS = 7'b0001000;
  localparam logic [6:0] ALU_GTU = 7'b0001001;
  localparam logic [6:0] ALU_GES = 7'b0001010;
  localparam logic [6:0] ALU_GEU = 7'b0001011;
  localparam logic [6:0] ALU_EQ = 7'b0001100;
  localparam logic [6:0] ALU_NE = 7'b0001101;
  localparam logic [6:0] ALU_SLTS = 7'b0000010;
  localparam logic [6:0] ALU_SLTU = 7'b0000011;
  localparam logic [6:0] ALU_SLETS = 7'b0000110;
  localparam logic [6:0] ALU_SLETU = 7'b0000111;
  localparam logic [6:0] ALU_ABS = 7'b0010100;
  localparam logic [6:0] ALU_CLIP = 7'b0010110;
  localparam logic [6:0] ALU_CLIPU = 7'b0010111;
  localparam logic [6:0] ALU_INS = 7'b0101101;
  localparam logic [6:0] ALU_MIN = 7'b0010000;
  localparam logic [6:0] ALU_MINU = 7'b0010001;
  localparam logic [6:0] ALU_MAX = 7'b0010010;
  localparam logic [6:0] ALU_MAXU = 7'b0010011;
  localparam logic [6:0] ALU_DIVU = 7'b0110000;
  localparam logic [6:0] ALU_DIV = 7'b0110001;
  localparam logic [6:0] ALU_REMU = 7'b0110010;
  localparam logic [6:0] ALU_REM = 7'b0110011;
  localparam logic [6:0] ALU_SHUF = 7'b0111010;
  localparam logic [6:0] ALU_SHUF2 = 7'b0111011;
  localparam logic [6:0] ALU_PCKLO = 7'b0111000;
  localparam logic [6:0] ALU_PCKHI = 7'b0111001;
  localparam logic [1:0] VEC_MODE32 = 2'b00;
  localparam logic [1:0] VEC_MODE16 = 2'b10;
  localparam logic [1:0] VEC_MODE8 = 2'b11;

  // ------------------------------------------------------------------
  // shared precomputed signals
  // ------------------------------------------------------------------
  logic [31:0] a, b, c;
  assign a = operand_a_i;
  assign b = operand_b_i;
  assign c = operand_c_i;

  logic is_add, is_sub, is_addu, is_subu, is_addr, is_subr, is_addur, is_subur;
  logic is_addfam, is_addfam_round, is_addfam_signed, is_addfam_sub;

  assign is_add   = (operator_i == ALU_ADD);
  assign is_sub   = (operator_i == ALU_SUB);
  assign is_addu  = (operator_i == ALU_ADDU);
  assign is_subu  = (operator_i == ALU_SUBU);
  assign is_addr  = (operator_i == ALU_ADDR);
  assign is_subr  = (operator_i == ALU_SUBR);
  assign is_addur = (operator_i == ALU_ADDUR);
  assign is_subur = (operator_i == ALU_SUBUR);

  assign is_addfam        = is_add | is_sub | is_addu | is_subu | is_addr | is_subr | is_addur | is_subur;
  assign is_addfam_round  = is_addr | is_subr | is_addur | is_subur;
  assign is_addfam_signed = is_add | is_sub | is_addr | is_subr;
  assign is_addfam_sub    = is_sub | is_subr | is_subu | is_subur | is_subrot_i;

  // opcode group decodes
  logic op_and, op_or, op_xor;
  logic op_sll, op_srl, op_sra, op_ror;
  logic op_bext, op_bextu, op_bins, op_bclr, op_bset, op_brev;
  logic op_ff1, op_fl1, op_cnt, op_clb;
  logic op_ext, op_exts, op_ins;
  logic op_cmp_vec, op_cmp_slt;
  logic op_min, op_minu, op_max, op_maxu, op_abs, op_clip, op_clipu;
  logic op_divu, op_div, op_remu, op_rem, op_divfam;
  logic op_shuf, op_shuf2, op_pcklo, op_pckhi;
  logic mode16, mode8;

  assign op_and  = (operator_i == ALU_AND);
  assign op_or   = (operator_i == ALU_OR);
  assign op_xor  = (operator_i == ALU_XOR);
  assign op_sll  = (operator_i == ALU_SLL);
  assign op_srl  = (operator_i == ALU_SRL);
  assign op_sra  = (operator_i == ALU_SRA);
  assign op_ror  = (operator_i == ALU_ROR);
  assign op_bext = (operator_i == ALU_BEXT);
  assign op_bextu= (operator_i == ALU_BEXTU);
  assign op_bins = (operator_i == ALU_BINS);
  assign op_bclr = (operator_i == ALU_BCLR);
  assign op_bset = (operator_i == ALU_BSET);
  assign op_brev = (operator_i == ALU_BREV);
  assign op_ff1  = (operator_i == ALU_FF1);
  assign op_fl1  = (operator_i == ALU_FL1);
  assign op_cnt  = (operator_i == ALU_CNT);
  assign op_clb  = (operator_i == ALU_CLB);
  assign op_ext  = (operator_i == ALU_EXT);
  assign op_exts = (operator_i == ALU_EXTS);
  assign op_ins  = (operator_i == ALU_INS);
  assign op_min   = (operator_i == ALU_MIN);
  assign op_minu  = (operator_i == ALU_MINU);
  assign op_max   = (operator_i == ALU_MAX);
  assign op_maxu  = (operator_i == ALU_MAXU);
  assign op_abs   = (operator_i == ALU_ABS);
  assign op_clip  = (operator_i == ALU_CLIP);
  assign op_clipu = (operator_i == ALU_CLIPU);
  assign op_divu  = (operator_i == ALU_DIVU);
  assign op_div   = (operator_i == ALU_DIV);
  assign op_remu  = (operator_i == ALU_REMU);
  assign op_rem   = (operator_i == ALU_REM);
  assign op_divfam= op_divu | op_div | op_remu | op_rem;
  assign op_shuf  = (operator_i == ALU_SHUF);
  assign op_shuf2 = (operator_i == ALU_SHUF2);
  assign op_pcklo = (operator_i == ALU_PCKLO);
  assign op_pckhi = (operator_i == ALU_PCKHI);

  assign mode16 = (vector_mode_i == VEC_MODE16);
  assign mode8  = (vector_mode_i == VEC_MODE8);

  // ------------------------------------------------------------------
  // bit mask (adder rounding + bit manipulation)
  //   bmask = run of (bmask_a_i+1) ones starting at bit bmask_b_i.
  //   Built from two constant-input decoders instead of a variable
  //   barrel shifter: ones from lo..31 ANDed with ones from 0..lo+len
  // ------------------------------------------------------------------
  logic [31:0] bmask, bmask_inv;
  logic [ 5:0] bmask_top;
  assign bmask_top = {1'b0, bmask_a_i} + {1'b0, bmask_b_i} + 6'd1;
  assign bmask     = (32'hFFFFFFFF << bmask_b_i) & ~(32'hFFFFFFFF << bmask_top);
  assign bmask_inv = ~bmask;

  // ------------------------------------------------------------------
  // adder (36-bit interleaved so that lanes can be split)
  // ------------------------------------------------------------------
  logic [31:0] adder_op_a, adder_op_b;
  logic [35:0] adder_in_a, adder_in_b;
  logic [31:0] adder_result;
  logic [36:0] adder_result_expanded;

  assign adder_op_a = op_abs ? ~a : (is_subrot_i ? {b[15:0], a[31:16]} : a);
  assign adder_op_b = is_addfam_sub ? (is_subrot_i ? ~{a[15:0], b[31:16]} : ~b) : b;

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

    if (is_addfam_sub || op_abs || op_clip) begin
      adder_in_b[0] = 1'b1;
      case (vector_mode_i)
        VEC_MODE16: adder_in_b[18] = 1'b1;
        VEC_MODE8:  begin adder_in_b[9] = 1'b1; adder_in_b[18] = 1'b1; adder_in_b[27] = 1'b1; end
        default: ;
      endcase
    end else begin
      case (vector_mode_i)
        VEC_MODE16: adder_in_a[18] = 1'b0;
        VEC_MODE8:  begin adder_in_a[9] = 1'b0; adder_in_a[18] = 1'b0; adder_in_a[27] = 1'b0; end
        default: ;
      endcase
    end
  end

  assign adder_result_expanded = $signed(adder_in_a) + $signed(adder_in_b);
  assign adder_result = {
    adder_result_expanded[35:28],
    adder_result_expanded[26:19],
    adder_result_expanded[17:10],
    adder_result_expanded[8:1]
  };

  logic [31:0] adder_round_result;
  logic [31:0] adder_round_value;
  assign adder_round_value = is_addfam_round ? {1'b0, bmask[31:1]} : 32'h0;
  assign adder_round_result = adder_result + adder_round_value;

  // ------------------------------------------------------------------
  // shifter
  // ------------------------------------------------------------------
  logic [31:0] shift_amt;      // per-lane right shift amount
  logic [31:0] shift_amt_l;    // per-lane left shift amount
  logic        shift_left, shift_use_round, shift_arith;
  logic [31:0] shift_op_a;
  logic [31:0] shift_result;
  logic [ 5:0] div_shift;
  logic        div_valid;

  // per-lane shift amount: for left shifts the lane order is reversed so that
  // the shared right-shifter can be used on the bit-reversed operand
  always_comb begin
    shift_amt = div_valid ? {26'b0, div_shift} : b;
    if (mode16) begin
      shift_amt_l = {shift_amt[15:0], shift_amt[31:16]};
    end else if (mode8) begin
      shift_amt_l = {shift_amt[7:0], shift_amt[15:8], shift_amt[23:16], shift_amt[31:24]};
    end else begin
      shift_amt_l = shift_amt;
    end
  end

  assign shift_left = op_sll | op_bins | op_fl1 | op_clb | op_brev | op_divfam;
  assign shift_use_round = is_addfam;
  assign shift_arith = op_sra | op_bext | is_addfam_signed;

  // normalization shift amount for the adder family
  logic [31:0] shift_amt_norm;
  assign shift_amt_norm = is_clpx_i ? {14'b0, clpx_shift_i, 14'b0, clpx_shift_i} : {4{3'b000, bmask_b_i}};
  logic [31:0] shift_amt_sel;
  assign shift_amt_sel = shift_use_round ? shift_amt_norm : (shift_left ? shift_amt_l : shift_amt);

  assign shift_op_a = shift_left ? a_rev : (shift_use_round ? adder_round_result : a);

  // right shift per lane
  logic [31:0] shr_result;
  logic [31:0] shl_result;
  always_comb begin
    if (mode16) begin
      shr_result[31:16] = $signed({shift_arith & shift_op_a[31], shift_op_a[31:16]}) >>> shift_amt_sel[19:16];
      shr_result[15:0]  = $signed({shift_arith & shift_op_a[15], shift_op_a[15:0]}) >>> shift_amt_sel[3:0];
    end else if (mode8) begin
      shr_result[31:24] = $signed({shift_arith & shift_op_a[31], shift_op_a[31:24]}) >>> shift_amt_sel[26:24];
      shr_result[23:16] = $signed({shift_arith & shift_op_a[23], shift_op_a[23:16]}) >>> shift_amt_sel[18:16];
      shr_result[15:8]  = $signed({shift_arith & shift_op_a[15], shift_op_a[15:8]}) >>> shift_amt_sel[10:8];
      shr_result[7:0]   = $signed({shift_arith & shift_op_a[7],  shift_op_a[7:0]})  >>> shift_amt_sel[2:0];
    end else begin
      // 32-bit mode; ROR uses concatenation
      if (op_ror) begin
        shr_result = ({shift_op_a, shift_op_a}) >> shift_amt_sel[4:0];
      end else begin
        shr_result = $signed({{32{shift_arith & shift_op_a[31]}}, shift_op_a}) >>> shift_amt_sel[4:0];
      end
    end
    // adder family results are right-shifted per lane; the lower lane
    // boundaries must be masked off for logical (unsigned) variants
    if (shift_use_round && !shift_arith) begin
      // unused placeholder
    end
  end

  genvar j;
  generate
    for (j = 0; j < 32; j++) begin : g_shl
      assign shl_result[j] = shr_result[31-j];
    end
  endgenerate

  assign shift_result = shift_left ? shl_result : shr_result;

  // bit reversed a
  logic [31:0] a_rev;
  generate
    for (j = 0; j < 32; j++) begin : g_arev
      assign a_rev[j] = a[31-j];
    end
  endgenerate

  logic [31:0] a_neg_rev;
  generate
    for (j = 0; j < 32; j++) begin : g_anegrev
      assign a_neg_rev[j] = ~a[31-j];
    end
  endgenerate

  // ------------------------------------------------------------------
  // comparisons
  // ------------------------------------------------------------------
  logic [3:0] cmp_signed;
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

  logic [3:0] is_equal_vec, is_greater_vec;
  generate
    for (j = 0; j < 4; j++) begin : g_cmp
      assign is_equal_vec[j]   = (a[8*j+7:8*j] == b[8*j+7:8*j]);
      assign is_greater_vec[j] = $signed({a[8*j+7] & cmp_signed[j], a[8*j+7:8*j]}) >
                                 $signed({b[8*j+7] & cmp_signed[j], b[8*j+7:8*j]});
    end
  endgenerate

  logic [3:0] is_equal, is_greater;
  always_comb begin
    // 32-bit default
    is_equal[3:0]   = {4{&is_equal_vec}};
    is_greater[3:0] = {4{is_greater_vec[3] | (is_equal_vec[3] & (is_greater_vec[2] |
                      (is_equal_vec[2] & (is_greater_vec[1] | (is_equal_vec[1] & is_greater_vec[0])))))}};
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
  // min/max/abs
  // ------------------------------------------------------------------
  logic [31:0] result_minmax;
  logic [ 3:0] sel_minmax;
  logic        do_min;
  logic [31:0] minmax_b;
  logic        abs_sel;

  assign minmax_b = op_abs ? adder_result : b;
  assign do_min   = op_min | op_minu | op_clip | op_clipu;
  assign sel_minmax[3:0] = is_greater ^ {4{do_min}};

  generate
    for (j = 0; j < 4; j++) begin : g_minmax
      assign result_minmax[8*j+7:8*j] = sel_minmax[j] ? a[8*j+7:8*j] : minmax_b[8*j+7:8*j];
    end
  endgenerate

  // ------------------------------------------------------------------
  // clip
  // ------------------------------------------------------------------
  logic [31:0] clip_result;
  logic        clip_eq;

  assign clip_eq = (a == (op_clipu ? 32'h0 : ~b));

  always_comb begin
    if (op_clipu) begin
      clip_result = (a[31] | clip_eq) ? 32'h0 : result_minmax;
    end else begin
      // CLIP: a + ~b + 1 ; carry out means a >= b+1, i.e. a > b (signed)
      clip_result = (adder_result_expanded[36] | clip_eq) ? ~b : result_minmax;
    end
  end

  // ------------------------------------------------------------------
  // shuffle / pack
  // ------------------------------------------------------------------
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0]      shuffle_reg_sel;
  logic [1:0]      shuffle_reg1_sel;
  logic [1:0]      shuffle_reg0_sel;
  logic [3:0]      shuffle_through;
  logic [31:0] shuffle_r1, shuffle_r0, shuffle_r1_in, shuffle_r0_in;
  logic [31:0] shuffle_result, pack_result;

  always_comb begin
    shuffle_reg_sel  = '0;
    shuffle_reg1_sel = 2'b01;
    shuffle_reg0_sel = 2'b10;
    shuffle_through  = '1;
    unique case (operator_i)
      ALU_EXT, ALU_EXTS: begin
        if (op_exts) shuffle_reg1_sel = 2'b11;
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
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_reg_sel[3] = ~b[26];
            shuffle_reg_sel[2] = ~b[18];
            shuffle_reg_sel[1] = ~b[10];
            shuffle_reg_sel[0] = ~b[2];
          end
          VEC_MODE16: begin
            shuffle_reg_sel[3] = ~b[17];
            shuffle_reg_sel[2] = ~b[17];
            shuffle_reg_sel[1] = ~b[1];
            shuffle_reg_sel[0] = ~b[1];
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
          VEC_MODE8: shuffle_byte_sel = '0;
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
        unique case (vector_mode_i)
          VEC_MODE8: shuffle_byte_sel = '0;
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
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3] = b[25:24];
            shuffle_byte_sel[2] = b[17:16];
            shuffle_byte_sel[1] = b[9:8];
            shuffle_byte_sel[0] = b[1:0];
          end
          VEC_MODE16: begin
            shuffle_byte_sel[3] = {b[16], 1'b1};
            shuffle_byte_sel[2] = {b[16], 1'b0};
            shuffle_byte_sel[1] = {b[0], 1'b1};
            shuffle_byte_sel[0] = {b[0], 1'b0};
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

  assign shuffle_r0_in = shuffle_reg0_sel[1] ? a :
                          (shuffle_reg0_sel[0] ? {2{a[15:0]}} : {4{a[7:0]}});
  assign shuffle_r1_in = shuffle_reg1_sel[1] ?
      {{8{a[31]}}, {8{a[23]}}, {8{a[15]}}, {8{a[7]}}}
      : (shuffle_reg1_sel[0] ? c : b);

  generate
    for (j = 0; j < 4; j++) begin : g_shf
      assign shuffle_r0[8*j+7:8*j] = shuffle_byte_sel[j][1] ?
          (shuffle_byte_sel[j][0] ? shuffle_r0_in[31:24] : shuffle_r0_in[23:16]) :
          (shuffle_byte_sel[j][0] ? shuffle_r0_in[15:8] : shuffle_r0_in[7:0]);
      assign shuffle_r1[8*j+7:8*j] = shuffle_byte_sel[j][1] ?
          (shuffle_byte_sel[j][0] ? shuffle_r1_in[31:24] : shuffle_r1_in[23:16]) :
          (shuffle_byte_sel[j][0] ? shuffle_r1_in[15:8] : shuffle_r1_in[7:0]);
      assign shuffle_result[8*j+7:8*j] = shuffle_reg_sel[j] ? shuffle_r1[8*j+7:8*j] : shuffle_r0[8*j+7:8*j];
      assign pack_result[8*j+7:8*j]    = shuffle_through[j] ? shuffle_result[8*j+7:8*j] : c[8*j+7:8*j];
    end
  endgenerate

  // ------------------------------------------------------------------
  // bit counting
  // ------------------------------------------------------------------
  logic [31:0] ff_input;
  logic [ 5:0] cnt_result;
  logic [ 5:0] clb_result;
  logic [ 4:0] ff1_result;
  logic        ff_no_one;
  logic [ 4:0] fl1_result;
  logic [ 5:0] bitop_result;

  cv32e40p_popcnt popcnt_i (.in_i(a), .result_o(cnt_result));

  always_comb begin
    ff_input = '0;
    case (operator_i)
      ALU_FF1: ff_input = a;
      ALU_DIVU, ALU_REMU, ALU_FL1: ff_input = a_rev;
      ALU_DIV, ALU_REM, ALU_CLB: ff_input = a[31] ? a_neg_rev : a_rev;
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
        if (ff_no_one) begin
          if (a[31]) bitop_result = 6'd31;
          else bitop_result = '0;
        end else begin
          bitop_result = clb_result;
        end
      end
      default: ;
    endcase
  end

  // ------------------------------------------------------------------
  // bit manipulation
  // ------------------------------------------------------------------
  logic extract_is_signed, extract_sign;
  logic [31:0] bextins_and, bextins_result, bclr_result, bset_result;

  assign bextins_and = op_bins ? c : {32{extract_sign}};
  assign extract_is_signed = op_bext;
  assign extract_sign = extract_is_signed & shift_result[bmask_a_i];
  assign bextins_result = (bmask & shift_result) | (bextins_and & bmask_inv);
  assign bclr_result = a & bmask_inv;
  assign bset_result = a | bmask;

  // BREV
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  logic [1:0] radix_mux_sel;
  assign radix_mux_sel = bmask_a_i[1:0];

  generate
    for (j = 0; j < 32; j++) begin : g_r2
      assign radix_2_rev[j] = shift_result[31-j];
    end
    for (j = 0; j < 16; j++) begin : g_r4
      assign radix_4_rev[2*j+1:2*j] = shift_result[31-j*2:31-j*2-1];
    end
    for (j = 0; j < 10; j++) begin : g_r8
      assign radix_8_rev[3*j+2:3*j] = shift_result[31-j*3:31-j*3-2];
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
  logic        div_ready;
  logic        div_signed;
  logic        div_op_a_signed;
  logic [ 5:0] div_shift_int;

  assign div_signed = operator_i[0];
  assign div_op_a_signed = a[31] & div_signed;
  assign div_shift_int = ff_no_one ? 6'd31 : clb_result;
  assign div_shift = div_shift_int + (div_op_a_signed ? 6'd0 : 6'd1);

  assign div_valid = enable_i & op_divfam;

  cv32e40p_alu_div alu_div_i (
      .Clk_CI (clk),
      .Rst_RBI(rst_n),
      .OpA_DI      (b),
      .OpB_DI      (shl_result),
      .OpBShift_DI (div_shift),
      .OpBIsZero_SI((cnt_result == 0)),
      .OpBSign_SI(div_op_a_signed),
      .OpCode_SI (operator_i[1:0]),
      .Res_DO(result_div),
      .InVld_SI (div_valid),
      .OutRdy_SI(ex_ready_i),
      .OutVld_SO(div_ready)
  );

  // ------------------------------------------------------------------
  // result mux
  // ------------------------------------------------------------------
  always_comb begin
    result_o = '0;
    unique case (operator_i)
      ALU_AND: result_o = a & b;
      ALU_OR:  result_o = a | b;
      ALU_XOR: result_o = a ^ b;
      ALU_ADD, ALU_ADDR, ALU_ADDU, ALU_ADDUR,
      ALU_SUB, ALU_SUBR, ALU_SUBU, ALU_SUBUR,
      ALU_SLL, ALU_SRL, ALU_SRA, ALU_ROR:
        result_o = shift_result;
      ALU_BINS, ALU_BEXT, ALU_BEXTU: result_o = bextins_result;
      ALU_BCLR: result_o = bclr_result;
      ALU_BSET: result_o = bset_result;
      ALU_BREV: result_o = reverse_result;
      ALU_SHUF, ALU_SHUF2, ALU_PCKLO, ALU_PCKHI, ALU_EXT, ALU_EXTS, ALU_INS: result_o = pack_result;
      ALU_MIN, ALU_MINU, ALU_MAX, ALU_MAXU: result_o = result_minmax;
      ALU_ABS: result_o = is_clpx_i ? {adder_result[31:16], a[15:0]} : result_minmax;
      ALU_CLIP, ALU_CLIPU: result_o = clip_result;
      ALU_EQ, ALU_NE, ALU_GTU, ALU_GEU, ALU_LTU, ALU_LEU, ALU_GTS, ALU_GES, ALU_LTS, ALU_LES: begin
        result_o[31:24] = {8{cmp_result[3]}};
        result_o[23:16] = {8{cmp_result[2]}};
        result_o[15:8]  = {8{cmp_result[1]}};
        result_o[7:0]   = {8{cmp_result[0]}};
      end
      ALU_SLTS, ALU_SLTU, ALU_SLETS, ALU_SLETU: result_o = {31'b0, comparison_result_o};
      ALU_FF1, ALU_FL1, ALU_CLB, ALU_CNT: result_o = {26'h0, bitop_result[5:0]};
      ALU_DIV, ALU_DIVU, ALU_REM, ALU_REMU: result_o = result_div;
      default: ;
    endcase
  end

  assign ready_o = div_ready;

endmodule

// ----------------------------------------------------------------------
// popcount
// ----------------------------------------------------------------------
module cv32e40p_popcnt (
    input  logic [31:0] in_i,
    output logic [ 5:0] result_o
);
  logic [15:0][1:0] cnt_l1;
  logic [ 7:0][2:0] cnt_l2;
  logic [ 3:0][3:0] cnt_l3;
  logic [ 1:0][4:0] cnt_l4;
  genvar l;
  generate
    for (l = 0; l < 16; l++) begin : gen_cnt_l1
      assign cnt_l1[l] = {1'b0, in_i[2*l]} + {1'b0, in_i[2*l+1]};
    end
    for (l = 0; l < 8; l++) begin : gen_cnt_l2
      assign cnt_l2[l] = {1'b0, cnt_l1[2*l]} + {1'b0, cnt_l1[2*l+1]};
    end
    for (l = 0; l < 4; l++) begin : gen_cnt_l3
      assign cnt_l3[l] = {1'b0, cnt_l2[2*l]} + {1'b0, cnt_l2[2*l+1]};
    end
    for (l = 0; l < 2; l++) begin : gen_cnt_l4
      assign cnt_l4[l] = {1'b0, cnt_l3[2*l]} + {1'b0, cnt_l3[2*l+1]};
    end
  endgenerate
  assign result_o = {1'b0, cnt_l4[0]} + {1'b0, cnt_l4[1]};
endmodule

// ----------------------------------------------------------------------
// find first one
// ----------------------------------------------------------------------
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

  generate
    genvar j;
    for (j = 0; j < LEN; j++) begin : gen_index_lut
      assign index_lut[j] = $unsigned(j);
    end
  endgenerate

  generate
    genvar k;
    genvar l;
    genvar level;
    assign sel_nodes[2**NUM_LEVELS-1] = 1'b0;
    for (level = 0; level < NUM_LEVELS; level++) begin : gen_tree
      if (level < NUM_LEVELS - 1) begin : gen_non_root_level
        for (l = 0; l < 2 ** level; l++) begin : gen_node
          assign sel_nodes[2**level-1+l]   = sel_nodes[2**(level+1)-1+l*2] | sel_nodes[2**(level+1)-1+l*2+1];
          assign index_nodes[2**level-1+l] = (sel_nodes[2**(level+1)-1+l*2] == 1'b1) ?
                                           index_nodes[2**(level+1)-1+l*2] : index_nodes[2**(level+1)-1+l*2+1];
        end
      end
      if (level == NUM_LEVELS - 1) begin : gen_root_level
        for (k = 0; k < 2 ** level; k++) begin : gen_node
          if (k * 2 < LEN - 1) begin : gen_two
            assign sel_nodes[2**level-1+k] = in_i[k*2] | in_i[k*2+1];
            assign index_nodes[2**level-1+k] = (in_i[k*2] == 1'b1) ? index_lut[k*2] : index_lut[k*2+1];
          end
          if (k * 2 == LEN - 1) begin : gen_one
            assign sel_nodes[2**level-1+k]   = in_i[k*2];
            assign index_nodes[2**level-1+k] = index_lut[k*2];
          end
          if (k * 2 > LEN - 1) begin : gen_out_of_range
            assign sel_nodes[2**level-1+k]   = 1'b0;
            assign index_nodes[2**level-1+k] = '0;
          end
        end
      end
    end
  endgenerate

  assign first_one_o = index_nodes[0];
  assign no_ones_o   = ~sel_nodes[0];
endmodule

// ----------------------------------------------------------------------
// serial divider (unchanged)
// ----------------------------------------------------------------------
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
  logic [C_WIDTH-1:0] ResReg_DP, ResReg_DN;
  logic [C_WIDTH-1:0] ResReg_DP_rev;
  logic [C_WIDTH-1:0] AReg_DP, AReg_DN;
  logic [C_WIDTH-1:0] BReg_DP, BReg_DN;
  logic RemSel_SN, RemSel_SP;
  logic CompInv_SN, CompInv_SP;
  logic ResInv_SN, ResInv_SP;
  logic [C_WIDTH-1:0] AddMux_D, AddOut_D, AddTmp_D, BMux_D, OutMux_D;
  logic [C_LOG_WIDTH-1:0] Cnt_DP, Cnt_DN;
  logic CntZero_S;
  logic ARegEn_S, BRegEn_S, ResRegEn_S, ABComp_S, PmSel_S, LoadEn_S;

  enum logic [1:0] { IDLE, DIVIDE, FINISH } State_SN, State_SP;

  assign PmSel_S  = LoadEn_S & ~(OpCode_SI[0] & (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI));
  assign AddMux_D = (LoadEn_S) ? OpA_DI : BReg_DP;
  assign BMux_D   = (LoadEn_S) ? OpB_DI : {CompInv_SP, (BReg_DP[$high(BReg_DP):1])};

  genvar index;
  generate
    for (index = 0; index < C_WIDTH; index++) begin : gen_bit_swapping
      assign ResReg_DP_rev[index] = ResReg_DP[C_WIDTH-1-index];
    end
  endgenerate

  assign OutMux_D = (RemSel_SP) ? AReg_DP : ResReg_DP_rev;
  assign Res_DO = (ResInv_SP) ? -$signed(OutMux_D) : OutMux_D;
  assign AddTmp_D = (LoadEn_S) ? 0 : AReg_DP;

  // main adder, kept wide so that the borrow of the subtraction is available:
  // during DIVIDE the adder computes AReg - BReg, so the comparison
  // AReg >= BReg / AReg == BReg can be recovered from borrow and zero flags
  // instead of a separate 32-bit comparator.
  logic [C_WIDTH:0] AddOutFull_D;
  always_comb begin
    if (PmSel_S) AddOutFull_D = {1'b0, AddTmp_D} + {1'b0, AddMux_D};
    else         AddOutFull_D = {1'b0, AddTmp_D} + {1'b0, ~AddMux_D} + {{C_WIDTH{1'b0}}, 1'b1};
  end
  assign AddOut_D = AddOutFull_D[C_WIDTH-1:0];
  assign ABComp_S = (CompInv_SP ? (~AddOutFull_D[C_WIDTH] | ~(|AddOutFull_D[C_WIDTH-1:0])) : AddOutFull_D[C_WIDTH])
                    & ((|AReg_DP) | OpBIsZero_SI);
  assign Cnt_DN = (LoadEn_S) ? OpBShift_DI : (~CntZero_S) ? Cnt_DP - 1 : Cnt_DP;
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

  assign RemSel_SN = (LoadEn_S) ? OpCode_SI[1] : RemSel_SP;
  assign CompInv_SN = (LoadEn_S) ? OpBSign_SI : CompInv_SP;
  assign ResInv_SN = (LoadEn_S) ? (~OpBIsZero_SI | OpCode_SI[1]) & OpCode_SI[0] & (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI) : ResInv_SP;
  assign AReg_DN = (ARegEn_S) ? AddOut_D : AReg_DP;
  assign BReg_DN = (BRegEn_S) ? BMux_D : BReg_DP;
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
