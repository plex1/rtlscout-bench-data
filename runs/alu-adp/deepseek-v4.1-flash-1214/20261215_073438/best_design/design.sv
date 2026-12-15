// Optimized CV32E40P ALU (cycle-identical to upstream cv32e40p_alu)
// v1: comparator-based bit mask + structured Sklansky prefix adder for the
//     lane add/sub, upstream shifter retained.

module cv32e40p_alu
(
    input  logic               clk,
    input  logic               rst_n,
    input  logic               enable_i,
    input  logic [ 6:0] operator_i,
    input  logic        [31:0] operand_a_i,
    input  logic        [31:0] operand_b_i,
    input  logic        [31:0] operand_c_i,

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

  // ===========================================================================
  // Bit mask generator: run of (bmask_a+1) ones starting at bmask_b
  //   hierarchical: 5-bit decode + local comparators (cheap, log depth)
  // ===========================================================================
  logic [31:0] bmask;
  logic [ 5:0] bmask_hi;
  genvar gi;
  // fast 6-bit carry-lookahead adder for bmask_b + bmask_a
  logic [5:0] ma6, mb6, mg, mp, mc;
  assign ma6 = {1'b0, bmask_a_i};
  assign mb6 = {1'b0, bmask_b_i};
  assign mg  = ma6 & mb6;
  assign mp  = ma6 ^ mb6;
  assign mc[0] = 1'b0;
  assign mc[1] = mg[0];
  assign mc[2] = mg[1] | (mp[1] & mg[0]);
  assign mc[3] = mg[2] | (mp[2] & mg[1]) | (mp[2] & mp[1] & mg[0]);
  assign mc[4] = mg[3] | (mp[3] & mg[2]) | (mp[3] & mp[2] & mg[1]) |
                 (mp[3] & mp[2] & mp[1] & mg[0]);
  assign mc[5] = mg[4] | (mp[4] & mg[3]) | (mp[4] & mp[3] & mg[2]) |
                 (mp[4] & mp[3] & mp[2] & mg[1]) |
                 (mp[4] & mp[3] & mp[2] & mp[1] & mg[0]);
  assign bmask_hi = mp ^ mc;

  // decode: in-range = (gi >= bmask_b) && (gi <= bmask_hi)
  generate
    for (gi = 0; gi < 32; gi++) begin : gen_bmask
      logic ge_lo, le_hi;
      assign ge_lo = (gi[5:0] >= {1'b0, bmask_b_i});
      assign le_hi = (gi[5:0] <= bmask_hi);
      assign bmask[gi] = ge_lo & le_hi;
    end
  endgenerate

  // ===========================================================================
  // Bit reverse of operand a
  // ===========================================================================
  logic [31:0] operand_a_rev;
  generate
    for (gi = 0; gi < 32; gi++) begin : gen_a_rev
      assign operand_a_rev[gi] = operand_a_i[31-gi];
    end
  endgenerate

  // ===========================================================================
  // Lane add/sub with structured prefix adder (upstream 9-bit lane encoding)
  // ===========================================================================
  logic        adder_op_b_negate;
  logic [31:0] adder_op_a, adder_op_b;
  logic [35:0] adder_in_a, adder_in_b;
  logic [35:0] add_g, add_p, add_go;
  logic [35:0] adder_sum36;
  logic [31:0] adder_result;
  logic        adder_carry36;
  logic        adder_sign36;

  assign adder_op_b_negate = (operator_i == ALU_SUB) || (operator_i == ALU_SUBR) ||
                             (operator_i == ALU_SUBU) || (operator_i == ALU_SUBUR) || is_subrot_i;

  assign adder_op_a = (operator_i == ALU_ABS) ? ~operand_a_i :
                      (is_subrot_i ? {operand_b_i[15:0], operand_a_i[31:16]} : operand_a_i);

  assign adder_op_b = adder_op_b_negate ?
                      (is_subrot_i ? ~{operand_a_i[15:0], operand_b_i[31:16]} : ~operand_b_i) :
                      operand_b_i;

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

    if (adder_op_b_negate || (operator_i == ALU_ABS) || (operator_i == ALU_CLIP)) begin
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

  assign add_g = adder_in_a & adder_in_b;
  assign add_p = adder_in_a ^ adder_in_b;

  alu_prefix36 prefix_i (.gi(add_g), .pi(add_p), .go(add_go));

  always_comb begin
    adder_sum36[0] = add_p[0] ^ 1'b0;
    for (int i = 1; i < 36; i++) adder_sum36[i] = add_p[i] ^ add_go[i-1];
  end

  assign adder_carry36 = add_go[35];
  assign adder_result  = {adder_sum36[35:28], adder_sum36[26:19],
                          adder_sum36[17:10], adder_sum36[8:1]};
  // bit 36 of the 37-bit signed sum (only used by CLIP)
  assign adder_sign36  = adder_in_a[35] ^ adder_in_b[35] ^ adder_carry36;

  // rounding
  logic [31:0] adder_round_value;
  logic [31:0] adder_round_result;
  assign adder_round_value = ((operator_i == ALU_ADDR) || (operator_i == ALU_SUBR) ||
                              (operator_i == ALU_ADDUR) || (operator_i == ALU_SUBUR)) ?
                             {1'b0, bmask[31:1]} : 32'b0;
  logic [31:0] rnd_g, rnd_p, rnd_go, rnd_sum;
  assign rnd_g = adder_result & adder_round_value;
  assign rnd_p = adder_result ^ adder_round_value;
  alu_prefix32 prefix_rnd (.gi(rnd_g), .pi(rnd_p), .go(rnd_go));
  always_comb begin
    rnd_sum[0] = rnd_p[0];
    for (int i = 1; i < 32; i++) rnd_sum[i] = rnd_p[i] ^ rnd_go[i-1];
  end
  assign adder_round_result = rnd_sum;

  // ===========================================================================
  // Shifter (upstream structure)
  // ===========================================================================
  logic [ 5:0] div_shift;
  logic        div_valid;
  logic        shift_left, shift_use_round, shift_arithmetic;
  logic [31:0] shift_amt, shift_amt_left, shift_amt_int, shift_amt_norm;
  logic [31:0] shift_op_a, shift_result, shift_right_result, shift_left_result;
  logic [15:0] clpx_shift_ex;
  logic [63:0] shift_op_a_32;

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
                      (operator_i == ALU_FL1) || (operator_i == ALU_CLB) ||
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

  assign shift_op_a    = shift_left ? operand_a_rev :
                         (shift_use_round ? adder_round_result : operand_a_i);
  assign shift_amt_int = shift_use_round ? shift_amt_norm :
                         (shift_left ? shift_amt_left : shift_amt);
  assign shift_amt_norm = is_clpx_i ? {clpx_shift_ex, clpx_shift_ex} : {4{3'b000, bmask_b_i}};
  assign clpx_shift_ex  = {14'b0, clpx_shift_i};

  // ---- staged SIMD barrel shifter (log depth, per-lane amounts) ----
  logic [4:0]  amt_b [0:31];
  logic [31:0] lane_sign, fillv;
  logic [31:0] stg [0:5];
  logic        rot32;

  assign rot32 = (operator_i == ALU_ROR) && (vector_mode_i == VEC_MODE32);

  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin
        for (int i = 0; i < 16; i++)  lane_sign[i] = shift_op_a[15];
        for (int i = 16; i < 32; i++) lane_sign[i] = shift_op_a[31];
      end
      VEC_MODE8: begin
        for (int l = 0; l < 4; l++)
          for (int i = 0; i < 8; i++) lane_sign[8*l+i] = shift_op_a[8*l+7];
      end
      default: lane_sign = {32{shift_op_a[31]}};
    endcase
    fillv = lane_sign & {32{shift_arithmetic}};
  end

  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin
        for (int i = 0; i < 16; i++)  amt_b[i] = {1'b0, shift_amt_int[3:0]};
        for (int i = 16; i < 32; i++) amt_b[i] = {1'b0, shift_amt_int[19:16]};
      end
      VEC_MODE8: begin
        for (int l = 0; l < 4; l++)
          for (int i = 0; i < 8; i++) amt_b[8*l+i] = {2'b00, shift_amt_int[8*l +: 3]};
      end
      default: begin
        for (int i = 0; i < 32; i++) amt_b[i] = shift_amt_int[4:0];
      end
    endcase
  end

  assign stg[0] = shift_op_a;

  generate
    for (gi = 0; gi < 5; gi++) begin : gen_sh_stage
      localparam int SH = 1 << gi;
      logic [31:0] shifted;
      for (genvar bi = 0; bi < 32; bi++) begin : gen_sh_bit
        logic inlane;
        if (gi >= 4) begin : g4
          assign inlane = (bi + SH < 32);
        end else if (gi == 3) begin : g3
          assign inlane = (vector_mode_i == VEC_MODE16) ? ((bi % 16) + SH < 16) : (bi + SH < 32);
        end else begin : gx
          assign inlane = (vector_mode_i == VEC_MODE16) ? ((bi % 16) + SH < 16) :
                          (vector_mode_i == VEC_MODE8)  ? ((bi % 8) + SH < 8)  :
                                                          (bi + SH < 32);
        end
        if (bi + SH < 32) begin : g_in
          assign shifted[bi] = inlane ? stg[gi][bi+SH] : fillv[bi];
        end else begin : g_out
          assign shifted[bi] = inlane ? stg[gi][bi+SH] :
                               (rot32 ? stg[gi][bi+SH-32] : fillv[bi]);
        end
        assign stg[gi+1][bi] = amt_b[bi][gi] ? shifted[bi] : stg[gi][bi];
      end
    end
  endgenerate

  assign shift_right_result = stg[5];

  generate
    for (gi = 0; gi < 32; gi++) begin : gen_shift_left
      assign shift_left_result[gi] = shift_right_result[31-gi];
    end
  endgenerate

  assign shift_result = shift_left ? shift_left_result : shift_right_result;

  // ===========================================================================
  // Comparisons
  // ===========================================================================
  logic [3:0] cmp_signed;
  logic [3:0] is_equal_vec;
  logic [3:0] is_greater_vec;
  logic [3:0] is_equal, is_greater;
  logic [3:0] cmp_result;
  logic [31:0] operand_b_neg;
  logic        is_equal_clip;

  assign operand_b_neg = ~operand_b_i;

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

  generate
    for (gi = 0; gi < 4; gi++) begin : gen_cmp8
      logic [8:0] aa, bb;
      assign aa = {operand_a_i[8*gi+7] ^ cmp_signed[gi], operand_a_i[8*gi+7:8*gi]};
      assign bb = {operand_b_i[8*gi+7] ^ cmp_signed[gi], operand_b_i[8*gi+7:8*gi]};
      assign is_equal_vec[gi]   = (operand_a_i[8*gi+7:8*gi] == operand_b_i[8*gi+7:8*gi]);
      assign is_greater_vec[gi] = (aa > bb);
    end
  endgenerate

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
        is_equal   = is_equal_vec[3:0];
        is_greater = is_greater_vec[3:0];
      end
      default: ;
    endcase
  end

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

  // min/max/abs
  logic [31:0] result_minmax;
  logic [3:0]  sel_minmax;
  logic        do_min;
  logic [31:0] minmax_b;

  assign minmax_b = (operator_i == ALU_ABS) ? adder_result : operand_b_i;
  assign do_min   = (operator_i == ALU_MIN) || (operator_i == ALU_MINU) ||
                    (operator_i == ALU_CLIP) || (operator_i == ALU_CLIPU);
  assign sel_minmax = is_greater ^ {4{do_min}};

  generate
    for (gi = 0; gi < 4; gi++) begin : gen_minmax
      assign result_minmax[8*gi+7:8*gi] = sel_minmax[gi] ?
                                          operand_a_i[8*gi+7:8*gi] : minmax_b[8*gi+7:8*gi];
    end
  endgenerate

  // clip
  logic [31:0] clip_result;
  assign is_equal_clip = (operand_a_i == ((operator_i == ALU_CLIPU) ? 32'b0 : operand_b_neg));

  always_comb begin
    clip_result = result_minmax;
    if (operator_i == ALU_CLIPU) begin
      if (operand_a_i[31] || is_equal_clip) clip_result = '0;
      else clip_result = result_minmax;
    end else begin
      if (adder_sign36 || is_equal_clip) clip_result = operand_b_neg;
      else clip_result = result_minmax;
    end
  end

  // ===========================================================================
  // Shuffle / pack / extract / insert
  // ===========================================================================
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0]      shuffle_reg_sel;
  logic [1:0]      shuffle_reg1_sel;
  logic [1:0]      shuffle_reg0_sel;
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
            case (imm_vec_ext_i)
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
        case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3] = 2'b00;
            shuffle_byte_sel[2] = 2'b00;
            shuffle_byte_sel[1] = 2'b00;
            shuffle_byte_sel[0] = 2'b00;
          end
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
          VEC_MODE8: begin
            shuffle_byte_sel[3] = 2'b00;
            shuffle_byte_sel[2] = 2'b00;
            shuffle_byte_sel[1] = 2'b00;
            shuffle_byte_sel[0] = 2'b00;
          end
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
                         {{8{operand_a_i[31]}}, {8{operand_a_i[23]}},
                          {8{operand_a_i[15]}}, {8{operand_a_i[7]}}} :
                         (shuffle_reg1_sel[0] ? operand_c_i : operand_b_i);

  generate
    for (gi = 0; gi < 4; gi++) begin : gen_shuf
      assign shuffle_r0[8*gi+7:8*gi] = shuffle_byte_sel[gi][1] ?
                                       (shuffle_byte_sel[gi][0] ? shuffle_r0_in[31:24] : shuffle_r0_in[23:16]) :
                                       (shuffle_byte_sel[gi][0] ? shuffle_r0_in[15:8]  : shuffle_r0_in[7:0]);
      assign shuffle_r1[8*gi+7:8*gi] = shuffle_byte_sel[gi][1] ?
                                       (shuffle_byte_sel[gi][0] ? shuffle_r1_in[31:24] : shuffle_r1_in[23:16]) :
                                       (shuffle_byte_sel[gi][0] ? shuffle_r1_in[15:8]  : shuffle_r1_in[7:0]);
      assign shuffle_result[8*gi+7:8*gi] = shuffle_reg_sel[gi] ? shuffle_r1[8*gi+7:8*gi] : shuffle_r0[8*gi+7:8*gi];
      assign pack_result[8*gi+7:8*gi]    = shuffle_through[gi] ? shuffle_result[8*gi+7:8*gi] : operand_c_i[8*gi+7:8*gi];
    end
  endgenerate

  // ===========================================================================
  // Bit counting
  // ===========================================================================
  logic [31:0] ff_input;
  logic [ 5:0] cnt_result;
  logic [ 5:0] clb_result;
  logic [ 4:0] ff1_result;
  logic        ff_no_one;
  logic [ 4:0] fl1_result;
  logic [ 5:0] bitop_result;

  cv32e40p_popcnt popcnt_i (.in_i(operand_a_i), .result_o(cnt_result));

  always_comb begin
    ff_input = '0;
    case (operator_i)
      ALU_FF1:                     ff_input = operand_a_i;
      ALU_DIVU, ALU_REMU, ALU_FL1: ff_input = operand_a_rev;
      ALU_DIV, ALU_REM, ALU_CLB: begin
        if (operand_a_i[31]) ff_input = ~operand_a_rev;
        else ff_input = operand_a_rev;
      end
      default: ;
    endcase
  end

  cv32e40p_ff_one ff_one_i (.in_i(ff_input), .first_one_o(ff1_result), .no_ones_o(ff_no_one));

  assign fl1_result = 5'd31 - ff1_result;
  assign clb_result = {1'b0, ff1_result} - 6'd1;

  always_comb begin
    bitop_result = '0;
    case (operator_i)
      ALU_FF1: bitop_result = ff_no_one ? 6'd32 : {1'b0, ff1_result};
      ALU_FL1: bitop_result = ff_no_one ? 6'd32 : {1'b0, fl1_result};
      ALU_CNT: bitop_result = cnt_result;
      ALU_CLB: begin
        if (ff_no_one) begin
          if (operand_a_i[31]) bitop_result = 6'd31;
          else bitop_result = '0;
        end else begin
          bitop_result = clb_result;
        end
      end
      default: ;
    endcase
  end

  // ===========================================================================
  // Bit manipulation: one shared mux/merge datapath
  //   result = (bmask & P) | (~bmask & Q)
  // ===========================================================================
  logic        extract_is_signed, extract_sign;
  logic [31:0] bmask_inv;
  logic [31:0] bm_p, bm_q, bextins_result;
  logic        bm_is_set, bm_is_clr, bm_is_bins;

  assign bmask_inv         = ~bmask;
  assign extract_is_signed = (operator_i == ALU_BEXT);
  assign extract_sign      = extract_is_signed & shift_result[bmask_a_i];
  assign bm_is_set         = (operator_i == ALU_BSET);
  assign bm_is_clr         = (operator_i == ALU_BCLR);
  assign bm_is_bins        = (operator_i == ALU_BINS);

  assign bm_p = bm_is_set ? 32'hFFFFFFFF :
                (bm_is_clr ? 32'b0 : shift_result);
  assign bm_q = (bm_is_set || bm_is_clr) ? operand_a_i :
                (bm_is_bins ? operand_c_i : {32{extract_sign}});
  assign bextins_result = (bmask & bm_p) | (bmask_inv & bm_q);

  // ===========================================================================
  // Bit reverse (BREV)
  // ===========================================================================
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  logic [1:0]  radix_mux_sel;

  assign radix_mux_sel = bmask_a_i[1:0];

  generate
    for (gi = 0; gi < 32; gi++) begin : gen_radix2
      assign radix_2_rev[gi] = shift_result[31-gi];
    end
    for (gi = 0; gi < 16; gi++) begin : gen_radix4
      assign radix_4_rev[2*gi+1:2*gi] = shift_result[31-gi*2:30-gi*2];
    end
    for (gi = 0; gi < 10; gi++) begin : gen_radix8
      assign radix_8_rev[3*gi+2:3*gi] = shift_result[31-gi*3:29-gi*3];
    end
  endgenerate
  assign radix_8_rev[31:30] = 2'b0;

  always_comb begin
    unique case (radix_mux_sel)
      2'b00:   reverse_result = radix_2_rev;
      2'b01:   reverse_result = radix_4_rev;
      2'b10:   reverse_result = radix_8_rev;
      default: reverse_result = radix_2_rev;
    endcase
  end

  // ===========================================================================
  // Serial divider instance
  // ===========================================================================
  logic [31:0] result_div;
  logic        div_ready;
  logic        div_signed, div_op_a_signed;
  logic [ 5:0] div_shift_int;

  assign div_signed      = operator_i[0];
  assign div_op_a_signed = operand_a_i[31] & div_signed;
  assign div_shift_int   = ff_no_one ? 6'd31 : clb_result;
  assign div_shift       = div_shift_int + (div_op_a_signed ? 6'd0 : 6'd1);
  assign div_valid       = enable_i & (operator_i[6:2] == 5'b01100);

  cv32e40p_alu_div alu_div_i (
      .Clk_CI      (clk),
      .Rst_RBI     (rst_n),
      .OpA_DI      (operand_b_i),
      .OpB_DI      (shift_left_result),
      .OpBShift_DI (div_shift),
      .OpBIsZero_SI(~(|operand_a_i)),
      .OpBSign_SI  (div_op_a_signed),
      .OpCode_SI   (operator_i[1:0]),
      .Res_DO      (result_div),
      .InVld_SI    (div_valid),
      .OutRdy_SI   (ex_ready_i),
      .OutVld_SO   (div_ready)
  );

  // ===========================================================================
  // Result mux
  // ===========================================================================
  always_comb begin
    result_o = '0;
    unique case (operator_i)
      ALU_AND: result_o = operand_a_i & operand_b_i;
      ALU_OR:  result_o = operand_a_i | operand_b_i;
      ALU_XOR: result_o = operand_a_i ^ operand_b_i;

      ALU_ADD, ALU_ADDR, ALU_ADDU, ALU_ADDUR,
      ALU_SUB, ALU_SUBR, ALU_SUBU, ALU_SUBUR,
      ALU_SLL, ALU_SRL, ALU_SRA, ALU_ROR:
      result_o = shift_result;

      ALU_BINS, ALU_BEXT, ALU_BEXTU, ALU_BCLR, ALU_BSET: result_o = bextins_result;
      ALU_BREV: result_o = reverse_result;

      ALU_SHUF, ALU_SHUF2, ALU_PCKLO, ALU_PCKHI, ALU_EXT, ALU_EXTS, ALU_INS:
      result_o = pack_result;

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

      ALU_FF1, ALU_FL1, ALU_CLB, ALU_CNT: result_o = {26'h0, bitop_result[5:0]};

      ALU_DIV, ALU_DIVU, ALU_REM, ALU_REMU: result_o = result_div;

      default: ;
    endcase
  end

  assign ready_o = div_ready;

endmodule

// ============================================================================
// Sklansky prefix network, 36 bits
// ============================================================================
module alu_prefix36 (
    input  logic [35:0] gi,
    input  logic [35:0] pi,
    output logic [35:0] go
);
  logic [35:0] g [0:6];
  logic [35:0] p [0:6];

  assign g[0] = gi;
  assign p[0] = pi;

  genvar lvl, k;
  generate
    for (lvl = 0; lvl < 6; lvl++) begin : gen_lvl
      localparam int STEP = 1 << lvl;
      for (k = 0; k < 36; k++) begin : gen_bit
        if ((k & STEP) != 0) begin : gen_black
          localparam int J = (k & ~(STEP - 1)) - 1;
          assign g[lvl+1][k] = g[lvl][k] | (p[lvl][k] & g[lvl][J]);
          assign p[lvl+1][k] = p[lvl][k] & p[lvl][J];
        end else begin : gen_white
          assign g[lvl+1][k] = g[lvl][k];
          assign p[lvl+1][k] = p[lvl][k];
        end
      end
    end
  endgenerate

  assign go = g[6];
endmodule

// ============================================================================
// Sklansky prefix network, 32 bits
// ============================================================================
module alu_prefix32 (
    input  logic [31:0] gi,
    input  logic [31:0] pi,
    output logic [31:0] go
);
  logic [31:0] g [0:5];
  logic [31:0] p [0:5];

  assign g[0] = gi;
  assign p[0] = pi;

  genvar lvl, k;
  generate
    for (lvl = 0; lvl < 5; lvl++) begin : gen_lvl
      localparam int STEP = 1 << lvl;
      for (k = 0; k < 32; k++) begin : gen_bit
        if ((k & STEP) != 0) begin : gen_black
          localparam int J = (k & ~(STEP - 1)) - 1;
          assign g[lvl+1][k] = g[lvl][k] | (p[lvl][k] & g[lvl][J]);
          assign p[lvl+1][k] = p[lvl][k] & p[lvl][J];
        end else begin : gen_white
          assign g[lvl+1][k] = g[lvl][k];
          assign p[lvl+1][k] = p[lvl][k];
        end
      end
    end
  endgenerate

  assign go = g[5];
endmodule

// ============================================================================
// population count
// ============================================================================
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

// ============================================================================
// find first one
// ============================================================================
module cv32e40p_ff_one #(
    parameter LEN = 32
) (
    input  logic [LEN-1:0]          in_i,
    output logic [$clog2(LEN)-1:0]  first_one_o,
    output logic                    no_ones_o
);
  // recursive pair-merge tree: each level muxes only as many index bits as needed
  logic [15:0]      a1;
  logic [15:0]      i1;
  logic [ 7:0]      a2;
  logic [ 7:0][1:0] i2;
  logic [ 3:0]      a3;
  logic [ 3:0][2:0] i3;
  logic [ 1:0]      a4;
  logic [ 1:0][3:0] i4;
  logic             a5;
  logic [ 4:0]      i5;

  genvar j;
  generate
    for (j = 0; j < 16; j++) begin : g1
      assign a1[j] = in_i[2*j] | in_i[2*j+1];
      assign i1[j] = ~in_i[2*j];
    end
    for (j = 0; j < 8; j++) begin : g2
      assign a2[j] = a1[2*j] | a1[2*j+1];
      assign i2[j] = a1[2*j] ? {1'b0, i1[2*j]} : {1'b1, i1[2*j+1]};
    end
    for (j = 0; j < 4; j++) begin : g3
      assign a3[j] = a2[2*j] | a2[2*j+1];
      assign i3[j] = a2[2*j] ? {1'b0, i2[2*j]} : {1'b1, i2[2*j+1]};
    end
    for (j = 0; j < 2; j++) begin : g4
      assign a4[j] = a3[2*j] | a3[2*j+1];
      assign i4[j] = a3[2*j] ? {1'b0, i3[2*j]} : {1'b1, i3[2*j+1]};
    end
  endgenerate

  assign a5 = a4[0] | a4[1];
  assign i5 = a4[0] ? {1'b0, i4[0]} : {1'b1, i4[1]};

  assign first_one_o = i5;
  assign no_ones_o   = ~a5;
endmodule

// ============================================================================
// serial divider (unchanged)
// ============================================================================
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

  logic [C_WIDTH-1:0] AddMux_D;
  logic [C_WIDTH-1:0] AddOut_D;
  logic [C_WIDTH-1:0] AddTmp_D;
  logic [C_WIDTH-1:0] BMux_D;
  logic [C_WIDTH-1:0] OutMux_D;

  logic [C_LOG_WIDTH-1:0] Cnt_DP, Cnt_DN;
  logic CntZero_S;

  logic ARegEn_S, BRegEn_S, ResRegEn_S, ABComp_S, PmSel_S, LoadEn_S;

  enum logic [1:0] {
    IDLE,
    DIVIDE,
    FINISH
  } State_SN, State_SP;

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
  assign Res_DO   = (ResInv_SP) ? -$signed(OutMux_D) : OutMux_D;

  // single adder serves both the comparison and the datapath update
  //   PmSel_S == 1: AddOut = AddTmp + AddMux
  //   PmSel_S == 0: AddOut = AddTmp - AddMux
  logic [C_WIDTH:0]   sum_ext;
  logic [C_WIDTH-1:0] sum_res;
  logic               sum_neg;
  logic               sum_zero;

  assign AddTmp_D = (LoadEn_S) ? '0 : AReg_DP;
  assign sum_ext  = {1'b0, AddTmp_D} +
                    {1'b0, (AddMux_D ^ {C_WIDTH{~PmSel_S}})} +
                    {{C_WIDTH{1'b0}}, ~PmSel_S};
  assign sum_res  = sum_ext[C_WIDTH-1:0];
  assign sum_neg  = sum_ext[C_WIDTH];
  assign sum_zero = ~(|sum_res);
  assign AddOut_D = sum_res;

  // during DIVIDE, LoadEn_S==0 so PmSel_S==0 and sum_res == AReg_DP - BReg_DP.
  // sum_neg is the 33-bit carry-out: 1 means AReg >= BReg (no borrow).
  assign ABComp_S = ((sum_zero | ((sum_neg & ~sum_zero) ^ CompInv_SP)) &
                     ((|AReg_DP) | OpBIsZero_SI));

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
        if (CntZero_S) begin
          State_SN = FINISH;
        end
      end
      FINISH: begin
        OutVld_SO = 1'b1;
        if (OutRdy_SI) begin
          State_SN = IDLE;
        end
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
