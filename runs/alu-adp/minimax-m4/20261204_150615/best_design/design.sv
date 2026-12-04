// Optimized CV32E40P (RI5CY) execution-stage ALU.
// Behaviour is cycle-identical to the upstream cv32e40p_alu.

module cv32e40p_alu (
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

  // ------------------------------------------------------------------ opcodes
  localparam logic [6:0] ALU_ADD    = 7'b0011000;
  localparam logic [6:0] ALU_SUB    = 7'b0011001;
  localparam logic [6:0] ALU_ADDU   = 7'b0011010;
  localparam logic [6:0] ALU_SUBU   = 7'b0011011;
  localparam logic [6:0] ALU_ADDR   = 7'b0011100;
  localparam logic [6:0] ALU_SUBR   = 7'b0011101;
  localparam logic [6:0] ALU_ADDUR  = 7'b0011110;
  localparam logic [6:0] ALU_SUBUR  = 7'b0011111;
  localparam logic [6:0] ALU_XOR    = 7'b0101111;
  localparam logic [6:0] ALU_OR     = 7'b0101110;
  localparam logic [6:0] ALU_AND    = 7'b0010101;
  localparam logic [6:0] ALU_SRA    = 7'b0100100;
  localparam logic [6:0] ALU_SRL    = 7'b0100101;
  localparam logic [6:0] ALU_ROR    = 7'b0100110;
  localparam logic [6:0] ALU_SLL    = 7'b0100111;
  localparam logic [6:0] ALU_BEXT   = 7'b0101000;
  localparam logic [6:0] ALU_BEXTU  = 7'b0101001;
  localparam logic [6:0] ALU_BINS   = 7'b0101010;
  localparam logic [6:0] ALU_BCLR   = 7'b0101011;
  localparam logic [6:0] ALU_BSET   = 7'b0101100;
  localparam logic [6:0] ALU_BREV   = 7'b1001001;
  localparam logic [6:0] ALU_FF1    = 7'b0110110;
  localparam logic [6:0] ALU_FL1    = 7'b0110111;
  localparam logic [6:0] ALU_CNT    = 7'b0110100;
  localparam logic [6:0] ALU_CLB    = 7'b0110101;
  localparam logic [6:0] ALU_EXTS   = 7'b0111110;
  localparam logic [6:0] ALU_EXT    = 7'b0111111;
  localparam logic [6:0] ALU_LTS    = 7'b0000000;
  localparam logic [6:0] ALU_LTU    = 7'b0000001;
  localparam logic [6:0] ALU_LES    = 7'b0000100;
  localparam logic [6:0] ALU_LEU    = 7'b0000101;
  localparam logic [6:0] ALU_GTS    = 7'b0001000;
  localparam logic [6:0] ALU_GTU    = 7'b0001001;
  localparam logic [6:0] ALU_GES    = 7'b0001010;
  localparam logic [6:0] ALU_GEU    = 7'b0001011;
  localparam logic [6:0] ALU_EQ     = 7'b0001100;
  localparam logic [6:0] ALU_NE     = 7'b0001101;
  localparam logic [6:0] ALU_SLTS   = 7'b0000010;
  localparam logic [6:0] ALU_SLTU   = 7'b0000011;
  localparam logic [6:0] ALU_SLETS  = 7'b0000110;
  localparam logic [6:0] ALU_SLETU  = 7'b0000111;
  localparam logic [6:0] ALU_ABS    = 7'b0010100;
  localparam logic [6:0] ALU_CLIP   = 7'b0010110;
  localparam logic [6:0] ALU_CLIPU  = 7'b0010111;
  localparam logic [6:0] ALU_INS    = 7'b0101101;
  localparam logic [6:0] ALU_MIN    = 7'b0010000;
  localparam logic [6:0] ALU_MINU   = 7'b0010001;
  localparam logic [6:0] ALU_MAX    = 7'b0010010;
  localparam logic [6:0] ALU_MAXU   = 7'b0010011;
  localparam logic [6:0] ALU_DIVU   = 7'b0110000;
  localparam logic [6:0] ALU_DIV    = 7'b0110001;
  localparam logic [6:0] ALU_REMU   = 7'b0110010;
  localparam logic [6:0] ALU_REM    = 7'b0110011;
  localparam logic [6:0] ALU_SHUF   = 7'b0111010;
  localparam logic [6:0] ALU_SHUF2  = 7'b0111011;
  localparam logic [6:0] ALU_PCKLO  = 7'b0111000;
  localparam logic [6:0] ALU_PCKHI  = 7'b0111001;
  localparam logic [1:0] VM32       = 2'b00;
  localparam logic [1:0] VM16       = 2'b10;
  localparam logic [1:0] VM8        = 2'b11;

  genvar gk;

  wire vm16 = (vector_mode_i == VM16);
  wire vm8  = (vector_mode_i == VM8);

  logic [31:0] operand_a_rev;
  logic [31:0] operand_a_neg_rev;
  for (gk = 0; gk < 32; gk++) begin : gen_rev
    assign operand_a_rev[gk]     = operand_a_i[31-gk];
    assign operand_a_neg_rev[gk] = ~operand_a_i[31-gk];
  end

  // ------------------------------------------------------------------- bmask
  // bmask = run of (bmask_a_i+1) ones starting at bit bmask_b_i, truncated.
  logic [31:0] ge_b, ge_s, ge_s_raw, bmask;
  logic [5:0]  bsum;
  ppa #(.W(5)) u_bsum (
      .a_i   (bmask_b_i),
      .b_i   (bmask_a_i),
      .cin_i (1'b1),
      .s_o   (bsum[4:0]),
      .cout_o(bsum[5])
  );
  therm5 u_ge_b (.v_i(bmask_b_i), .o_o(ge_b));
  therm5 u_ge_s (.v_i(bsum[4:0]), .o_o(ge_s_raw));
  assign ge_s = ge_s_raw & {32{~bsum[5]}};
  assign bmask = ge_b & ~ge_s;

  // ------------------------------------------------------------------- adder
  wire op_adder = (operator_i[6:3] == 4'b0011);
  wire        adder_op_b_negate = (op_adder & operator_i[0]) | is_subrot_i;
  wire [31:0] adder_op_a = (operator_i == ALU_ABS) ? ~operand_a_i :
                           (is_subrot_i ? {operand_b_i[15:0], operand_a_i[31:16]} : operand_a_i);
  wire [31:0] adder_op_b = adder_op_b_negate ?
                           (is_subrot_i ? ~{operand_a_i[15:0], operand_b_i[31:16]} : ~operand_b_i) :
                           operand_b_i;

  wire neg_or_absclip = adder_op_b_negate | (operator_i == ALU_ABS) | (operator_i == ALU_CLIP);

  logic [35:0] adder_in_a, adder_in_b;
  always_comb begin
    adder_in_a = {adder_op_a[31:24], 1'b1, adder_op_a[23:16],
                  1'b1, adder_op_a[15:8],  1'b1, adder_op_a[7:0], 1'b1};
    adder_in_b = {adder_op_b[31:24], 1'b0, adder_op_b[23:16],
                  1'b0, adder_op_b[15:8],  1'b0, adder_op_b[7:0], 1'b0};
    if (neg_or_absclip) begin
      adder_in_b[0] = 1'b1;
      if (vm16) adder_in_b[18] = 1'b1;
      if (vm8) begin
        adder_in_b[9]  = 1'b1;
        adder_in_b[18] = 1'b1;
        adder_in_b[27] = 1'b1;
      end
    end else begin
      if (vm16) adder_in_a[18] = 1'b0;
      if (vm8) begin
        adder_in_a[9]  = 1'b0;
        adder_in_a[18] = 1'b0;
        adder_in_a[27] = 1'b0;
      end
    end
  end

  wire [36:0] adder_result_expanded;
  wire        add_cout;
  ppa #(.W(36)) u_add (
      .a_i   (adder_in_a),
      .b_i   (adder_in_b),
      .cin_i (1'b0),
      .s_o   (adder_result_expanded[35:0]),
      .cout_o(add_cout)
  );
  // the upstream computes a signed 37-bit sum: bit 36 is the sign-extended MSB
  assign adder_result_expanded[36] = add_cout ^ adder_in_a[35] ^ adder_in_b[35];
  wire [31:0] adder_result = {adder_result_expanded[35:28], adder_result_expanded[26:19],
                              adder_result_expanded[17:10], adder_result_expanded[8:1]};

  wire        is_round_op = (operator_i == ALU_ADDR)  || (operator_i == ALU_SUBR) ||
                            (operator_i == ALU_ADDUR) || (operator_i == ALU_SUBUR);
  wire [31:0] adder_round_value  = is_round_op ? {1'b0, bmask[31:1]} : 32'b0;
  wire [31:0] adder_round_result;
  ppa #(.W(32)) u_rnd (
      .a_i   (adder_result),
      .b_i   (adder_round_value),
      .cin_i (1'b0),
      .s_o   (adder_round_result),
      .cout_o()
  );

  // ----------------------------------------------------------------- shifter
  logic [ 5:0] div_shift;
  logic        div_valid;
  logic        div_ready;
  logic [31:0] result_div;

  wire shift_left = (operator_i == ALU_SLL)  || (operator_i == ALU_BINS) ||
                    (operator_i == ALU_FL1)  || (operator_i == ALU_CLB)  ||
                    (operator_i[6:2] == 5'b01100) || (operator_i == ALU_BREV);
  wire shift_use_round = op_adder;
  wire shift_arithmetic = (operator_i == ALU_SRA)  || (operator_i == ALU_BEXT) ||
                          (operator_i == ALU_ADD)  || (operator_i == ALU_SUB)  ||
                          (operator_i == ALU_ADDR) || (operator_i == ALU_SUBR);
  wire shift_ror32 = (operator_i == ALU_ROR) & (vector_mode_i == VM32);

  wire [31:0] shift_amt = div_valid ? {26'b0, div_shift} : operand_b_i;

  logic [31:0] shift_amt_left;
  always_comb begin
    if (vm16)      shift_amt_left = {shift_amt[15:0], shift_amt[31:16]};
    else if (vm8)  shift_amt_left = {shift_amt[7:0], shift_amt[15:8],
                                     shift_amt[23:16], shift_amt[31:24]};
    else           shift_amt_left = shift_amt;
  end

  wire [31:0] shift_amt_norm = is_clpx_i ? {{14'b0, clpx_shift_i}, {14'b0, clpx_shift_i}}
                                         : {4{3'b000, bmask_b_i}};
  wire [31:0] shift_amt_int  = shift_use_round ? shift_amt_norm
                                               : (shift_left ? shift_amt_left : shift_amt);
  wire [31:0] shift_op_a     = shift_left ? operand_a_rev
                                          : (shift_use_round ? adder_round_result : operand_a_i);

  // per-byte-lane shift controls for each of the 5 barrel levels
  logic [3:0] ctrl0, ctrl1, ctrl2, ctrl3, ctrl4;
  logic [3:0] fillb;
  wire [31:0] amt = shift_amt_int;
  wire        sf  = shift_arithmetic;

  assign ctrl0[0] = amt[0];
  assign ctrl0[1] = vm8 ? amt[8]  : amt[0];
  assign ctrl0[2] = vm8 ? amt[16] : (vm16 ? amt[16] : amt[0]);
  assign ctrl0[3] = vm8 ? amt[24] : (vm16 ? amt[16] : amt[0]);

  assign ctrl1[0] = amt[1];
  assign ctrl1[1] = vm8 ? amt[9]  : amt[1];
  assign ctrl1[2] = vm8 ? amt[17] : (vm16 ? amt[17] : amt[1]);
  assign ctrl1[3] = vm8 ? amt[25] : (vm16 ? amt[17] : amt[1]);

  assign ctrl2[0] = amt[2];
  assign ctrl2[1] = vm8 ? amt[10] : amt[2];
  assign ctrl2[2] = vm8 ? amt[18] : (vm16 ? amt[18] : amt[2]);
  assign ctrl2[3] = vm8 ? amt[26] : (vm16 ? amt[18] : amt[2]);

  assign ctrl3[0] = vm8 ? 1'b0 : amt[3];
  assign ctrl3[1] = vm8 ? 1'b0    : amt[3];
  assign ctrl3[2] = vm8 ? 1'b0    : (vm16 ? amt[19] : amt[3]);
  assign ctrl3[3] = vm8 ? 1'b0    : (vm16 ? amt[19] : amt[3]);

  assign ctrl4[0] = (vm8 | vm16) ? 1'b0 : amt[4];
  assign ctrl4[1] = ctrl4[0];
  assign ctrl4[2] = ctrl4[0];
  assign ctrl4[3] = ctrl4[0];

  assign fillb[0] = vm8 ? (sf & shift_op_a[7])  : (vm16 ? (sf & shift_op_a[15]) : (sf & shift_op_a[31]));
  assign fillb[1] = vm8 ? (sf & shift_op_a[15]) : (vm16 ? (sf & shift_op_a[15]) : (sf & shift_op_a[31]));
  assign fillb[2] = vm8 ? (sf & shift_op_a[23]) : (vm16 ? (sf & shift_op_a[31]) : (sf & shift_op_a[31]));
  assign fillb[3] = vm8 ? (sf & shift_op_a[31]) : (vm16 ? (sf & shift_op_a[31]) : (sf & shift_op_a[31]));

  logic [31:0] sh1, sh2, sh3, sh4, sh5;
  sh_lvl #(.SH(1))  u_l0 (.cur_i(shift_op_a), .ctrl_i(ctrl0), .fill_i(fillb), .ror_i(shift_ror32),
                           .vm8_i(vm8), .vm16_i(vm16), .nxt_o(sh1));
  sh_lvl #(.SH(2))  u_l1 (.cur_i(sh1), .ctrl_i(ctrl1), .fill_i(fillb), .ror_i(shift_ror32),
                           .vm8_i(vm8), .vm16_i(vm16), .nxt_o(sh2));
  sh_lvl #(.SH(4))  u_l2 (.cur_i(sh2), .ctrl_i(ctrl2), .fill_i(fillb), .ror_i(shift_ror32),
                           .vm8_i(vm8), .vm16_i(vm16), .nxt_o(sh3));
  sh_lvl #(.SH(8))  u_l3 (.cur_i(sh3), .ctrl_i(ctrl3), .fill_i(fillb), .ror_i(shift_ror32),
                           .vm8_i(vm8), .vm16_i(vm16), .nxt_o(sh4));
  sh_lvl #(.SH(16)) u_l4 (.cur_i(sh4), .ctrl_i(ctrl4), .fill_i(fillb), .ror_i(shift_ror32),
                           .vm8_i(vm8), .vm16_i(vm16), .nxt_o(sh5));

  wire [31:0] shift_right_result = sh5;
  logic [31:0] shift_left_result;
  for (gk = 0; gk < 32; gk++) begin : gen_slr
    assign shift_left_result[gk] = shift_right_result[31-gk];
  end
  wire [31:0] shift_result = shift_left ? shift_left_result : shift_right_result;

  // ------------------------------------------------------------- comparison
  logic [3:0] is_equal;
  logic [3:0] is_greater;
  logic [3:0] cmp_signed;
  logic [3:0] is_equal_vec;
  logic [3:0] is_greater_vec;

  wire [31:0] operand_b_eq  = (operator_i == ALU_CLIPU) ? 32'b0 : ~operand_b_i;
  wire        is_equal_clip = (operand_a_i == operand_b_eq);

  always_comb begin
    cmp_signed = 4'b0;
    unique case (operator_i)
      ALU_GTS, ALU_GES, ALU_LTS, ALU_LES, ALU_SLTS, ALU_SLETS,
      ALU_MIN, ALU_MAX, ALU_ABS, ALU_CLIP, ALU_CLIPU: begin
        if (vm8)       cmp_signed = 4'b1111;
        else if (vm16) cmp_signed = 4'b1010;
        else           cmp_signed = 4'b1000;
      end
      default: ;
    endcase
  end

  genvar gi;
  for (gi = 0; gi < 4; gi++) begin : gen_is_vec
    assign is_equal_vec[gi] = (operand_a_i[8*gi+7:8*gi] == operand_b_i[8*gi+7:8*gi]);
    assign is_greater_vec[gi] = $signed({operand_a_i[8*gi+7] & cmp_signed[gi],
                                         operand_a_i[8*gi+7:8*gi]}) >
                                $signed({operand_b_i[8*gi+7] & cmp_signed[gi],
                                         operand_b_i[8*gi+7:8*gi]});
  end

  always_comb begin
    is_equal[3:0] = {4{is_equal_vec[3] & is_equal_vec[2] & is_equal_vec[1] & is_equal_vec[0]}};
    is_greater[3:0] = {4{is_greater_vec[3] | (is_equal_vec[3] & (is_greater_vec[2]
                                     | (is_equal_vec[2] & (is_greater_vec[1]
                                     | (is_equal_vec[1] & is_greater_vec[0])))))}};
    if (vm16) begin
      is_equal[1:0]   = {2{is_equal_vec[0] & is_equal_vec[1]}};
      is_equal[3:2]   = {2{is_equal_vec[2] & is_equal_vec[3]}};
      is_greater[1:0] = {2{is_greater_vec[1] | (is_equal_vec[1] & is_greater_vec[0])}};
      is_greater[3:2] = {2{is_greater_vec[3] | (is_equal_vec[3] & is_greater_vec[2])}};
    end else if (vm8) begin
      is_equal[3:0]   = is_equal_vec[3:0];
      is_greater[3:0] = is_greater_vec[3:0];
    end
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
      default:                                ;
    endcase
  end

  assign comparison_result_o = cmp_result[3];

  // --------------------------------------------------------- min/max/abs/clip
  // single merged datapath: mma_res = sel_mm ? a : mm_b
  logic [ 3:0] sel_minmax;
  logic [ 3:0] sel_mm;
  logic [31:0] mm_b;
  logic [31:0] mma_res;

  wire is_abs  = (operator_i == ALU_ABS);
  wire is_clip = (operator_i == ALU_CLIP) | (operator_i == ALU_CLIPU);

  wire clip_cond = (operator_i == ALU_CLIPU) ? (operand_a_i[31] | is_equal_clip)
                                             : (adder_result_expanded[36] | is_equal_clip);
  wire [31:0] clip_alt = (operator_i == ALU_CLIPU) ? 32'b0 : ~operand_b_i;

  wire do_min = (operator_i == ALU_MIN)  || (operator_i == ALU_MINU) ||
                (operator_i == ALU_CLIP) || (operator_i == ALU_CLIPU);
  assign sel_minmax = is_greater ^ {4{do_min}};
  // complex-conjugate ABS: high half = -a_hi, low half = a_lo
  assign sel_mm = (is_abs & is_clpx_i) ? 4'b0011 : sel_minmax;

  assign mm_b = is_abs ? adder_result
                       : ((is_clip & clip_cond) ? clip_alt : operand_b_i);

  wire clip_force = is_clip & clip_cond;

  assign mma_res[31:24] = (sel_mm[3] & ~clip_force) ? operand_a_i[31:24] : mm_b[31:24];
  assign mma_res[23:16] = (sel_mm[2] & ~clip_force) ? operand_a_i[23:16] : mm_b[23:16];
  assign mma_res[15:8]  = (sel_mm[1] & ~clip_force) ? operand_a_i[15:8]  : mm_b[15:8];
  assign mma_res[7:0]   = (sel_mm[0] & ~clip_force) ? operand_a_i[7:0]   : mm_b[7:0];

  // --------------------------------------------------------- shuffle / pack
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0]      shuffle_reg_sel;
  logic [1:0]      shuffle_reg1_sel;
  logic [1:0]      shuffle_reg0_sel;
  logic [3:0]      shuffle_through;
  logic [31:0]     shuffle_r1, shuffle_r0;
  logic [31:0]     shuffle_r1_in, shuffle_r0_in;
  logic [31:0]     shuffle_result;
  logic [31:0]     pack_result;

  always_comb begin
    shuffle_reg_sel  = '0;
    shuffle_reg1_sel = 2'b01;
    shuffle_reg0_sel = 2'b10;
    shuffle_through  = '1;

    unique case (operator_i)
      ALU_EXT, ALU_EXTS: begin
        if (operator_i == ALU_EXTS) shuffle_reg1_sel = 2'b11;
        if (vm8) begin
          shuffle_reg_sel[3:1] = 3'b111;
          shuffle_reg_sel[0]   = 1'b0;
        end else begin
          shuffle_reg_sel[3:2] = 2'b11;
          shuffle_reg_sel[1:0] = 2'b00;
        end
      end

      ALU_PCKLO: begin
        shuffle_reg1_sel = 2'b00;
        if (vm8) begin
          shuffle_through = 4'b0011;
          shuffle_reg_sel = 4'b0001;
        end else begin
          shuffle_reg_sel = 4'b0011;
        end
      end

      ALU_PCKHI: begin
        shuffle_reg1_sel = 2'b00;
        if (vm8) begin
          shuffle_through = 4'b1100;
          shuffle_reg_sel = 4'b0100;
        end else begin
          shuffle_reg_sel = 4'b0011;
        end
      end

      ALU_SHUF2: begin
        if (vm8) begin
          shuffle_reg_sel[3] = ~operand_b_i[26];
          shuffle_reg_sel[2] = ~operand_b_i[18];
          shuffle_reg_sel[1] = ~operand_b_i[10];
          shuffle_reg_sel[0] = ~operand_b_i[2];
        end else if (vm16) begin
          shuffle_reg_sel[3] = ~operand_b_i[17];
          shuffle_reg_sel[2] = ~operand_b_i[17];
          shuffle_reg_sel[1] = ~operand_b_i[1];
          shuffle_reg_sel[0] = ~operand_b_i[1];
        end
      end

      ALU_INS: begin
        if (vm8) begin
          shuffle_reg0_sel = 2'b00;
          unique case (imm_vec_ext_i)
            2'b00: shuffle_reg_sel[3:0] = 4'b1110;
            2'b01: shuffle_reg_sel[3:0] = 4'b1101;
            2'b10: shuffle_reg_sel[3:0] = 4'b1011;
            2'b11: shuffle_reg_sel[3:0] = 4'b0111;
          endcase
        end else if (vm16) begin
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
    unique case (operator_i)
      ALU_EXTS, ALU_EXT: begin
        if (vm8) begin
          shuffle_byte_sel[3] = imm_vec_ext_i[1:0];
          shuffle_byte_sel[2] = imm_vec_ext_i[1:0];
          shuffle_byte_sel[1] = imm_vec_ext_i[1:0];
          shuffle_byte_sel[0] = imm_vec_ext_i[1:0];
        end else if (vm16) begin
          shuffle_byte_sel[3] = {imm_vec_ext_i[0], 1'b1};
          shuffle_byte_sel[2] = {imm_vec_ext_i[0], 1'b1};
          shuffle_byte_sel[1] = {imm_vec_ext_i[0], 1'b1};
          shuffle_byte_sel[0] = {imm_vec_ext_i[0], 1'b0};
        end
      end

      ALU_PCKLO: begin
        if (vm8) begin
          shuffle_byte_sel[3] = 2'b00;
          shuffle_byte_sel[2] = 2'b00;
          shuffle_byte_sel[1] = 2'b00;
          shuffle_byte_sel[0] = 2'b00;
        end else if (vm16) begin
          shuffle_byte_sel[3] = 2'b01;
          shuffle_byte_sel[2] = 2'b00;
          shuffle_byte_sel[1] = 2'b01;
          shuffle_byte_sel[0] = 2'b00;
        end
      end

      ALU_PCKHI: begin
        if (vm8) begin
          shuffle_byte_sel[3] = 2'b00;
          shuffle_byte_sel[2] = 2'b00;
          shuffle_byte_sel[1] = 2'b00;
          shuffle_byte_sel[0] = 2'b00;
        end else if (vm16) begin
          shuffle_byte_sel[3] = 2'b11;
          shuffle_byte_sel[2] = 2'b10;
          shuffle_byte_sel[1] = 2'b11;
          shuffle_byte_sel[0] = 2'b10;
        end
      end

      ALU_SHUF2, ALU_SHUF: begin
        if (vm8) begin
          shuffle_byte_sel[3] = operand_b_i[25:24];
          shuffle_byte_sel[2] = operand_b_i[17:16];
          shuffle_byte_sel[1] = operand_b_i[9:8];
          shuffle_byte_sel[0] = operand_b_i[1:0];
        end else if (vm16) begin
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

  genvar gs;
  for (gs = 0; gs < 4; gs++) begin : gen_shuf
    wire [1:0] bs = shuffle_byte_sel[gs];
    assign shuffle_r0[8*gs+7:8*gs] = bs[1] ? (bs[0] ? shuffle_r0_in[31:24] : shuffle_r0_in[23:16])
                                         : (bs[0] ? shuffle_r0_in[15:8]  : shuffle_r0_in[7:0]);
    assign shuffle_r1[8*gs+7:8*gs] = bs[1] ? (bs[0] ? shuffle_r1_in[31:24] : shuffle_r1_in[23:16])
                                         : (bs[0] ? shuffle_r1_in[15:8]  : shuffle_r1_in[7:0]);
    assign shuffle_result[8*gs+7:8*gs] = shuffle_reg_sel[gs] ? shuffle_r1[8*gs+7:8*gs]
                                                            : shuffle_r0[8*gs+7:8*gs];
    assign pack_result[8*gs+7:8*gs] = shuffle_through[gs] ? shuffle_result[8*gs+7:8*gs]
                                                         : operand_c_i[8*gs+7:8*gs];
  end

  // --------------------------------------------------------- bit counting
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
      ALU_FF1: ff_input = operand_a_i;
      ALU_DIVU, ALU_REMU, ALU_FL1: ff_input = operand_a_rev;
      ALU_DIV, ALU_REM, ALU_CLB: ff_input = operand_a_i[31] ? operand_a_neg_rev : operand_a_rev;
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
        if (ff_no_one) bitop_result = operand_a_i[31] ? 6'd31 : 6'd0;
        else           bitop_result = clb_result;
      end
      default: ;
    endcase
  end

  // --------------------------------------------------------- bit manipulation
  wire        extract_is_signed = (operator_i == ALU_BEXT);
  wire        extract_sign      = extract_is_signed & shift_result[bmask_a_i];
  wire [31:0] bextins_and       = (operator_i == ALU_BINS) ? operand_c_i : {32{extract_sign}};
  wire [31:0] bextins_result    = (bmask & shift_result) | (bextins_and & ~bmask);
  wire [31:0] bclr_result       = operand_a_i & ~bmask;
  wire [31:0] bset_result       = operand_a_i | bmask;

  // --------------------------------------------------------- bit reverse
  // radix-4 / radix-8 reversal = bit reversal plus a within-group bit swap
  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  genvar gr;
  for (gr = 0; gr < 32; gr++) begin : gen_r2
    assign radix_2_rev[gr] = shift_result[31-gr];
  end
  for (gr = 0; gr < 16; gr++) begin : gen_r4
    assign radix_4_rev[2*gr+1:2*gr] = shift_result[31-gr*2:31-gr*2-1];
  end
  for (gr = 0; gr < 10; gr++) begin : gen_r8
    assign radix_8_rev[3*gr+2:3*gr] = shift_result[31-gr*3:31-gr*3-2];
  end
  assign radix_8_rev[31:30] = 2'b0;

  wire rv_sel2 = (bmask_a_i[1:0] == 2'b01);
  wire rv_sel3 = (bmask_a_i[1:0] == 2'b10);
  for (gr = 0; gr < 32; gr++) begin : gen_rv
    wire [1:0] g4 = (gr / 2) % 2 == 0 ? 2'b00 : 2'b01;
    wire       g8 = (gr % 3) == 0;
    assign reverse_result[gr] = (radix_2_rev[gr] & ~(rv_sel2 | rv_sel3)) |
                                (radix_4_rev[gr] & rv_sel2) |
                                (radix_8_rev[gr] & rv_sel3);
  end

  // --------------------------------------------------------- divider
  wire       div_signed      = operator_i[0];
  wire       div_op_a_signed = operand_a_i[31] & div_signed;
  wire [5:0] div_shift_int   = ff_no_one ? 6'd31 : clb_result;
  assign div_shift = div_shift_int + (div_op_a_signed ? 6'd0 : 6'd1);

  assign div_valid = enable_i & ((operator_i == ALU_DIV)  || (operator_i == ALU_DIVU) ||
                                 (operator_i == ALU_REM)  || (operator_i == ALU_REMU));

  cv32e40p_alu_div alu_div_i (
      .Clk_CI      (clk),
      .Rst_RBI     (rst_n),
      .OpA_DI      (operand_b_i),
      .OpB_DI      (shift_left_result),
      .OpBShift_DI (div_shift),
      .OpBIsZero_SI(operand_a_i == 32'b0),
      .OpBSign_SI  (div_op_a_signed),
      .OpCode_SI   (operator_i[1:0]),
      .Res_DO      (result_div),
      .InVld_SI    (div_valid),
      .OutRdy_SI   (ex_ready_i),
      .OutVld_SO   (div_ready)
  );

  // --------------------------------------------------------- result mux
  // explicit one-hot AND-OR (avoids a deep priority-mux chain)
  wire s_and    = (operator_i == ALU_AND);
  wire s_or     = (operator_i == ALU_OR);
  wire s_xor    = (operator_i == ALU_XOR);
  wire s_shift  = (operator_i[6:3] == 4'b0011) || (operator_i[6:2] == 5'b01001);
  wire s_bextin = (operator_i == ALU_BINS) || (operator_i == ALU_BEXT) || (operator_i == ALU_BEXTU);
  wire s_bclr   = (operator_i == ALU_BCLR);
  wire s_bset   = (operator_i == ALU_BSET);
  wire s_brev   = (operator_i == ALU_BREV);
  wire s_pack   = (operator_i == ALU_SHUF)  || (operator_i == ALU_SHUF2) ||
                  (operator_i == ALU_PCKLO) || (operator_i == ALU_PCKHI) ||
                  (operator_i == ALU_EXT)   || (operator_i == ALU_EXTS)  ||
                  (operator_i == ALU_INS);
  wire s_minmax = (operator_i[6:2] == 5'b00100);
  wire s_abs    = (operator_i == ALU_ABS);
  wire s_clip   = (operator_i == ALU_CLIP) || (operator_i == ALU_CLIPU);
  wire s_cmp    = (operator_i == ALU_EQ)  || (operator_i == ALU_NE)  ||
                  (operator_i == ALU_GTU) || (operator_i == ALU_GEU) ||
                  (operator_i == ALU_LTU) || (operator_i == ALU_LEU) ||
                  (operator_i == ALU_GTS) || (operator_i == ALU_GES) ||
                  (operator_i == ALU_LTS) || (operator_i == ALU_LES);
  wire s_slt    = (operator_i == ALU_SLTS)  || (operator_i == ALU_SLTU) ||
                  (operator_i == ALU_SLETS) || (operator_i == ALU_SLETU);
  wire s_bitop  = (operator_i == ALU_FF1) || (operator_i == ALU_FL1) ||
                  (operator_i == ALU_CLB) || (operator_i == ALU_CNT);
  wire s_div    = (operator_i[6:2] == 5'b01100);

  wire [31:0] logic_res  = ({32{s_and}} & (operand_a_i & operand_b_i)) |
                           ({32{s_or}}  & (operand_a_i | operand_b_i)) |
                           ({32{s_xor}} & (operand_a_i ^ operand_b_i)) |
                           ({32{s_bclr}} & bclr_result) |
                           ({32{s_bset}} & bset_result);
  wire [31:0] cmp_fill   = {{8{cmp_result[3]}}, {8{cmp_result[2]}},
                            {8{cmp_result[1]}}, {8{cmp_result[0]}}};

  // bextins_result = (bmask & shift_result) | (bextins_and & ~bmask)
  // -> fold the shift half into the (late) shift term, keep the fill half early
  wire [31:0] shift_mask = {32{s_shift}} | ({32{s_bextin}} & bmask);
  wire [31:0] bext_fill  = {32{s_bextin}} & bextins_and & ~bmask;

  wire [31:0] early_res =
        logic_res
      | ({32{s_pack}}   & pack_result)
      | ({32{s_cmp}}    & cmp_fill)
      | ({32{s_slt}}    & {31'b0, comparison_result_o})
      | ({32{s_bitop}}  & {26'h0, bitop_result})
      | ({32{s_div}}    & result_div)
      | bext_fill;

  wire [31:0] late_res =
        (shift_result & shift_mask)
      | ({32{s_brev}}   & reverse_result)
      | ({32{s_minmax | s_abs | s_clip}} & mma_res);

  assign result_o = early_res | late_res;

  assign ready_o = div_ready;

endmodule


// ----------------------------------------------------------------------------
// one level of the partitioned barrel shifter
// ----------------------------------------------------------------------------
module sh_lvl #(
    parameter int SH = 1
) (
    input  logic [31:0] cur_i,
    input  logic [3:0]  ctrl_i,   // per byte-lane shift enable
    input  logic [3:0]  fill_i,   // per byte-lane fill value
    input  logic        ror_i,    // 32-bit rotate instead of fill
    input  logic        vm8_i,
    input  logic        vm16_i,
    output logic [31:0] nxt_o
);
  genvar p;
  for (p = 0; p < 32; p++) begin : g
    localparam int IDX  = p + SH;
    localparam int WIDX = (IDX >= 32) ? (IDX - 32) : 0;
    localparam int IN8  = (((p % 8)  + SH) < 8)  ? 1 : 0;
    localparam int IN16 = (((p % 16) + SH) < 16) ? 1 : 0;
    localparam int IN32 = (IDX < 32) ? 1 : 0;
    wire inl, wrp;
    if (IDX < 32) begin : gi
      assign inl = cur_i[IDX];
      assign wrp = 1'b0;
    end else begin : go
      assign inl = 1'b0;
      assign wrp = cur_i[WIDX];
    end
    wire inlane = vm8_i ? (IN8 != 0) : (vm16_i ? (IN16 != 0) : (IN32 != 0));
    wire src    = inlane ? inl : (ror_i ? wrp : fill_i[p/8]);
    assign nxt_o[p] = ctrl_i[p/8] ? src : cur_i[p];
  end
endmodule


// ----------------------------------------------------------------------------
// Kogge-Stone parallel-prefix adder (fanout 2, minimum depth)
// ----------------------------------------------------------------------------
module ppa #(
    parameter int W = 32
) (
    input  logic [W-1:0] a_i,
    input  logic [W-1:0] b_i,
    input  logic         cin_i,
    output logic [W-1:0] s_o,
    output logic         cout_o
);
  localparam int M = $clog2(W);

  genvar l, i;

  logic [(M+1)*W-1:0] G, P;
  wire [W-1:0] gi = a_i & b_i;
  wire [W-1:0] pi = a_i ^ b_i;

  assign G[W-1:0] = {gi[W-1:1], gi[0] | (pi[0] & cin_i)};
  assign P[W-1:0] = {pi[W-1:1], 1'b0};

  for (l = 1; l <= M; l++) begin : gl
    for (i = 0; i < W; i++) begin : gi2
      if (i >= (1 << (l-1))) begin : blk
        localparam int D = 1 << (l-1);
        assign G[l*W+i] = G[(l-1)*W+i] | (P[(l-1)*W+i] & G[(l-1)*W+i-D]);
        assign P[l*W+i] = P[(l-1)*W+i] & P[(l-1)*W+i-D];
      end else begin : pas
        assign G[l*W+i] = G[(l-1)*W+i];
        assign P[l*W+i] = P[(l-1)*W+i];
      end
    end
  end

  assign s_o[0] = pi[0] ^ cin_i;
  for (i = 1; i < W; i++) begin : gs
    assign s_o[i] = pi[i] ^ G[M*W+i-1];
  end
  assign cout_o = G[M*W+W-1];
endmodule


// ----------------------------------------------------------------------------
// thermometer decoder: o_o[i] = (i >= v_i)
// ----------------------------------------------------------------------------
module therm5 (
    input  logic [4:0]  v_i,
    output logic [31:0] o_o
);
  genvar gt;
  logic [3:0] gth, eqh;
  logic [7:0] gel;

  assign gth[0] = 1'b0;
  assign gth[1] = (v_i[4:3] == 2'd0);
  assign gth[2] = (v_i[4:3] == 2'd0) | (v_i[4:3] == 2'd1);
  assign gth[3] = ~(v_i[4] & v_i[3]);

  assign eqh[0] = (v_i[4:3] == 2'd0);
  assign eqh[1] = (v_i[4:3] == 2'd1);
  assign eqh[2] = (v_i[4:3] == 2'd2);
  assign eqh[3] = (v_i[4] & v_i[3]);

  assign gel[0] = (v_i[2:0] == 3'd0);
  assign gel[1] = (v_i[2:0] <= 3'd1);
  assign gel[2] = (v_i[2:0] <= 3'd2);
  assign gel[3] = (v_i[2:0] <= 3'd3);
  assign gel[4] = (v_i[2:0] <= 3'd4);
  assign gel[5] = (v_i[2:0] <= 3'd5);
  assign gel[6] = (v_i[2:0] <= 3'd6);
  assign gel[7] = 1'b1;

  for (gt = 0; gt < 32; gt++) begin : g
    assign o_o[gt] = gth[gt/8] | (eqh[gt/8] & gel[gt%8]);
  end
endmodule


// ----------------------------------------------------------------------------
// population count
// ----------------------------------------------------------------------------
module cv32e40p_popcnt (
    input  logic [31:0] in_i,
    output logic [ 5:0] result_o
);
  genvar gl, gm, gn, gpp;
  logic [15:0][1:0] cnt_l1;
  logic [ 7:0][2:0] cnt_l2;
  logic [ 3:0][3:0] cnt_l3;
  logic [ 1:0][4:0] cnt_l4;

  for (gl = 0; gl < 16; gl++) begin : gen_cnt_l1
    assign cnt_l1[gl] = {1'b0, in_i[2*gl]} + {1'b0, in_i[2*gl+1]};
  end
  for (gm = 0; gm < 8; gm++) begin : gen_cnt_l2
    assign cnt_l2[gm] = {1'b0, cnt_l1[2*gm]} + {1'b0, cnt_l1[2*gm+1]};
  end
  for (gn = 0; gn < 4; gn++) begin : gen_cnt_l3
    assign cnt_l3[gn] = {1'b0, cnt_l2[2*gn]} + {1'b0, cnt_l2[2*gn+1]};
  end
  for (gpp = 0; gpp < 2; gpp++) begin : gen_cnt_l4
    assign cnt_l4[gpp] = {1'b0, cnt_l3[2*gpp]} + {1'b0, cnt_l3[2*gpp+1]};
  end
  assign result_o = {1'b0, cnt_l4[0]} + {1'b0, cnt_l4[1]};
endmodule


// ----------------------------------------------------------------------------
// find first one
// ----------------------------------------------------------------------------
module cv32e40p_ff_one #(
    parameter LEN = 32
) (
    input  logic [LEN-1:0]           in_i,
    output logic [$clog2(LEN)-1:0]   first_one_o,
    output logic                     no_ones_o
);
  localparam NUM_LEVELS = $clog2(LEN);

  genvar gj, gk, gl, glev;

  logic [LEN-1:0][NUM_LEVELS-1:0]          index_lut;
  logic [2**NUM_LEVELS-1:0]                sel_nodes;
  logic [2**NUM_LEVELS-1:0][NUM_LEVELS-1:0] index_nodes;

  for (gj = 0; gj < LEN; gj++) begin : gen_index_lut
    assign index_lut[gj] = $unsigned(gj);
  end

  assign sel_nodes[2**NUM_LEVELS-1] = 1'b0;

  for (glev = 0; glev < NUM_LEVELS; glev++) begin : gen_tree
    if (glev < NUM_LEVELS - 1) begin : gen_non_root_level
      for (gl = 0; gl < 2 ** glev; gl++) begin : gen_node
        assign sel_nodes[2**glev-1+gl]   = sel_nodes[2**(glev+1)-1+gl*2] | sel_nodes[2**(glev+1)-1+gl*2+1];
        assign index_nodes[2**glev-1+gl] = (sel_nodes[2**(glev+1)-1+gl*2] == 1'b1) ?
                                           index_nodes[2**(glev+1)-1+gl*2] : index_nodes[2**(glev+1)-1+gl*2+1];
      end
    end
    if (glev == NUM_LEVELS - 1) begin : gen_root_level
      for (gk = 0; gk < 2 ** glev; gk++) begin : gen_node
        if (gk * 2 < LEN - 1) begin : gen_two
          assign sel_nodes[2**glev-1+gk] = in_i[gk*2] | in_i[gk*2+1];
          assign index_nodes[2**glev-1+gk] = (in_i[gk*2] == 1'b1) ? index_lut[gk*2] : index_lut[gk*2+1];
        end
        if (gk * 2 == LEN - 1) begin : gen_one
          assign sel_nodes[2**glev-1+gk]   = in_i[gk*2];
          assign index_nodes[2**glev-1+gk] = index_lut[gk*2];
        end
        if (gk * 2 > LEN - 1) begin : gen_out_of_range
          assign sel_nodes[2**glev-1+gk]   = 1'b0;
          assign index_nodes[2**glev-1+gk] = '0;
        end
      end
    end
  end

  assign first_one_o = index_nodes[0];
  assign no_ones_o   = ~sel_nodes[0];
endmodule


// ----------------------------------------------------------------------------
// serial divider (cycle-identical to upstream)
// ----------------------------------------------------------------------------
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

  logic ARegEn_S, ResRegEn_S, ABComp_S, PmSel_S, LoadEn_S;

  enum logic [1:0] {IDLE, DIVIDE, FINISH} State_SN, State_SP;

  assign PmSel_S  = LoadEn_S & ~(OpCode_SI[0] & (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI));

  assign AddMux_D = LoadEn_S ? OpA_DI : BReg_DP;
  assign BMux_D   = LoadEn_S ? OpB_DI : {CompInv_SP, BReg_DP[$high(BReg_DP):1]};

  assign OutMux_D = RemSel_SP ? AReg_DP : ResReg_DP_rev;
  assign Res_DO   = ResInv_SP ? -$signed(OutMux_D) : OutMux_D;

  logic [C_WIDTH-1:0] ResReg_DP_rev;
  genvar gidx;
  for (gidx = 0; gidx < C_WIDTH; gidx++) begin : gen_bit_swapping
    assign ResReg_DP_rev[gidx] = ResReg_DP[C_WIDTH-1-gidx];
  end

  assign ABComp_S = (CompInv_SP ? (borrow | (AReg_DP == BReg_DP)) : ~borrow) &
                    ((|AReg_DP) | OpBIsZero_SI);

  assign AddTmp_D = LoadEn_S ? '0 : AReg_DP;
  logic [C_WIDTH-1:0] AddOut_full;
  wire  [C_WIDTH:0]   sub_full = {1'b0, AddTmp_D} - {1'b0, AddMux_D};
  wire  [C_WIDTH:0]   add_full = {1'b0, AddTmp_D} + {1'b0, AddMux_D};
  assign AddOut_full = PmSel_S ? add_full[C_WIDTH-1:0] : sub_full[C_WIDTH-1:0];
  assign AddOut_D    = AddOut_full;
  wire borrow = sub_full[C_WIDTH];

  assign Cnt_DN    = LoadEn_S ? OpBShift_DI : (~CntZero_S) ? Cnt_DP - 1 : Cnt_DP;
  assign CntZero_S = ~(|Cnt_DP);

  always_comb begin : p_fsm
    State_SN   = State_SP;
    OutVld_SO  = 1'b0;
    LoadEn_S   = 1'b0;
    ARegEn_S   = 1'b0;
    ResRegEn_S = 1'b0;
    case (State_SP)
      IDLE: begin
        OutVld_SO = 1'b1;
        if (InVld_SI) begin
          OutVld_SO = 1'b0;
          ARegEn_S  = 1'b1;
          LoadEn_S  = 1'b1;
          State_SN  = DIVIDE;
        end
      end
      DIVIDE: begin
        ARegEn_S   = ABComp_S;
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

  assign RemSel_SN  = LoadEn_S ? OpCode_SI[1] : RemSel_SP;
  assign CompInv_SN = LoadEn_S ? OpBSign_SI  : CompInv_SP;
  assign ResInv_SN  = LoadEn_S ? (~OpBIsZero_SI | OpCode_SI[1]) & OpCode_SI[0] &
                                 (OpA_DI[$high(OpA_DI)] ^ OpBSign_SI) : ResInv_SP;

  assign AReg_DN   = ARegEn_S ? AddOut_D : AReg_DP;
  assign BReg_DN   = BMux_D;
  assign ResReg_DN = LoadEn_S ? '0 : (ResRegEn_S) ? {ABComp_S, ResReg_DP[$high(ResReg_DP):1]} : ResReg_DP;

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
