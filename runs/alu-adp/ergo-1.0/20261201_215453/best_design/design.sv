// Optimized CV32E40P ALU. Helper submodules are included from submods.sv.
`include "submods.sv"

module cv32e40p_alu (
    input  logic        clk,
    input  logic        rst_n,
    input  logic        enable_i,
    input  logic [ 6:0] operator_i,
    input  logic [31:0] operand_a_i,
    input  logic [31:0] operand_b_i,
    input  logic [31:0] operand_c_i,
    input  logic [ 1:0] vector_mode_i,
    input  logic [ 4:0] bmask_a_i,
    input  logic [ 4:0] bmask_b_i,
    input  logic [ 1:0] imm_vec_ext_i,
    input  logic        is_clpx_i,
    input  logic        is_subrot_i,
    input  logic [ 1:0] clpx_shift_i,
    output logic [31:0] result_o,
    output logic        comparison_result_o,
    output logic        ready_o,
    input  logic        ex_ready_i
);

  localparam logic [6:0] ALU_ADD=7'b0011000, ALU_SUB=7'b0011001, ALU_ADDU=7'b0011010, ALU_SUBU=7'b0011011;
  localparam logic [6:0] ALU_ADDR=7'b0011100, ALU_SUBR=7'b0011101, ALU_ADDUR=7'b0011110, ALU_SUBUR=7'b0011111;
  localparam logic [6:0] ALU_XOR=7'b0101111, ALU_OR=7'b0101110, ALU_AND=7'b0010101;
  localparam logic [6:0] ALU_SRA=7'b0100100, ALU_SRL=7'b0100101, ALU_ROR=7'b0100110, ALU_SLL=7'b0100111;
  localparam logic [6:0] ALU_BEXT=7'b0101000, ALU_BEXTU=7'b0101001, ALU_BINS=7'b0101010;
  localparam logic [6:0] ALU_BCLR=7'b0101011, ALU_BSET=7'b0101100, ALU_BREV=7'b1001001;
  localparam logic [6:0] ALU_FF1=7'b0110110, ALU_FL1=7'b0110111, ALU_CNT=7'b0110100, ALU_CLB=7'b0110101;
  localparam logic [6:0] ALU_EXTS=7'b0111110, ALU_EXT=7'b0111111;
  localparam logic [6:0] ALU_LTS=7'b0000000, ALU_LTU=7'b0000001, ALU_LES=7'b0000100, ALU_LEU=7'b0000101;
  localparam logic [6:0] ALU_GTS=7'b0001000, ALU_GTU=7'b0001001, ALU_GES=7'b0001010, ALU_GEU=7'b0001011;
  localparam logic [6:0] ALU_EQ=7'b0001100, ALU_NE=7'b0001101;
  localparam logic [6:0] ALU_SLTS=7'b0000010, ALU_SLTU=7'b0000011, ALU_SLETS=7'b0000110, ALU_SLETU=7'b0000111;
  localparam logic [6:0] ALU_ABS=7'b0010100, ALU_CLIP=7'b0010110, ALU_CLIPU=7'b0010111;
  localparam logic [6:0] ALU_INS=7'b0101101, ALU_MIN=7'b0010000, ALU_MINU=7'b0010001;
  localparam logic [6:0] ALU_MAX=7'b0010010, ALU_MAXU=7'b0010011;
  localparam logic [6:0] ALU_DIVU=7'b0110000, ALU_DIV=7'b0110001, ALU_REMU=7'b0110010, ALU_REM=7'b0110011;
  localparam logic [6:0] ALU_SHUF=7'b0111010, ALU_SHUF2=7'b0111011, ALU_PCKLO=7'b0111000, ALU_PCKHI=7'b0111001;
  localparam logic [1:0] VEC_MODE32=2'b00, VEC_MODE16=2'b10, VEC_MODE8=2'b11;

  logic [31:0] operand_a_rev, operand_a_neg_rev;
  logic [31:0] operand_b_neg;
  logic [31:0] bmask;
  logic [5:0]  div_shift;
  logic        div_valid;

  assign operand_b_neg = ~operand_b_i;
  for (genvar k=0;k<32;k++) begin : g_rev
    assign operand_a_rev[k]     = operand_a_i[31-k];
    assign operand_a_neg_rev[k] = ~operand_a_i[31-k];
  end

  // ------------------------------------------------------------------
  // Adder (4 byte slices, lane carry handling identical to reference)
  // ------------------------------------------------------------------
  logic        adder_op_b_negate;
  logic [31:0] adder_op_a, adder_op_b;
  logic        add_special;
  logic [8:0]  add_b0, add_b1, add_b2, add_b3;
  logic        cin0, cin1, cin2, cin3;
  logic [31:0] adder_result;
  logic        adder_cout;

  wire op_addfam = (operator_i[6:3]==4'b0011);
  assign adder_op_b_negate = (op_addfam & operator_i[0]) || is_subrot_i;
  assign adder_op_a = (operator_i==ALU_ABS) ? ~operand_a_i :
                      (is_subrot_i ? {operand_b_i[15:0],operand_a_i[31:16]} : operand_a_i);
  assign adder_op_b = adder_op_b_negate ?
                      (is_subrot_i ? ~{operand_a_i[15:0],operand_b_i[31:16]} : operand_b_neg) :
                      operand_b_i;
  assign add_special = adder_op_b_negate || (operator_i==ALU_ABS) || (operator_i==ALU_CLIP);

  assign cin0 = add_special;
  assign add_b0 = {1'b0,adder_op_a[7:0]} + {1'b0,adder_op_b[7:0]} + cin0;
  assign cin1 = add_special ? ((vector_mode_i==VEC_MODE8) ? 1'b1 : add_b0[8])
                            : ((vector_mode_i==VEC_MODE8) ? 1'b0 : add_b0[8]);
  assign add_b1 = {1'b0,adder_op_a[15:8]} + {1'b0,adder_op_b[15:8]} + cin1;
  assign cin2 = (vector_mode_i==VEC_MODE32) ? add_b1[8] : add_special;
  assign add_b2 = {1'b0,adder_op_a[23:16]} + {1'b0,adder_op_b[23:16]} + cin2;
  assign cin3 = (vector_mode_i==VEC_MODE8) ? add_special : add_b2[8];
  assign add_b3 = {1'b0,adder_op_a[31:24]} + {1'b0,adder_op_b[31:24]} + cin3;
  assign adder_result = {add_b3[7:0],add_b2[7:0],add_b1[7:0],add_b0[7:0]};
  assign adder_cout = add_b3[8];
  // Sign bit (bit 36) of the reference's 37-bit sign-extended sum.
  logic adder_sign;
  assign adder_sign = adder_op_a[31] ^ adder_op_b[31] ^ add_b3[8];

  // rounding / normalization
  logic [31:0] adder_round_value, adder_round_result;
  logic [31:0] bmask_first;
  assign bmask_first = {32'hFFFFFFFE} << bmask_a_i;
  assign bmask       = (~bmask_first) << bmask_b_i;
  assign adder_round_value = (op_addfam & operator_i[2]) ? {1'b0,bmask[31:1]} : 32'b0;
  assign adder_round_result = adder_result + adder_round_value;

  // ------------------------------------------------------------------
  // Shifter
  // ------------------------------------------------------------------
  logic        shift_left, shift_use_round, shift_arithmetic;
  logic [31:0] shift_amt_left, shift_amt, shift_amt_int, shift_amt_norm;
  logic [31:0] shift_op_a, shift_result, shift_right_result, shift_left_result;
  logic [15:0] clpx_shift_ex;
  logic [63:0] shift_op_a_32;

  assign shift_amt = div_valid ? {26'b0,div_shift} : operand_b_i;
  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin shift_amt_left[15:0]=shift_amt[31:16]; shift_amt_left[31:16]=shift_amt[15:0]; end
      VEC_MODE8:  begin shift_amt_left[7:0]=shift_amt[31:24]; shift_amt_left[15:8]=shift_amt[23:16];
                        shift_amt_left[23:16]=shift_amt[15:8]; shift_amt_left[31:24]=shift_amt[7:0]; end
      default: shift_amt_left = shift_amt;
    endcase
  end
  assign shift_left = (operator_i==ALU_SLL)||(operator_i==ALU_BINS)||(operator_i==ALU_FL1)||
                      (operator_i==ALU_CLB)||(operator_i==ALU_DIV)||(operator_i==ALU_DIVU)||
                      (operator_i==ALU_REM)||(operator_i==ALU_REMU)||(operator_i==ALU_BREV);
  assign shift_use_round = op_addfam;
  assign shift_arithmetic = (operator_i==ALU_SRA)||(operator_i==ALU_BEXT)||(op_addfam & ~operator_i[1]);
  assign clpx_shift_ex = {14'b0,clpx_shift_i};
  assign shift_amt_norm = is_clpx_i ? {clpx_shift_ex,clpx_shift_ex} : {4{3'b000,bmask_b_i}};
  assign shift_op_a = shift_left ? operand_a_rev : (shift_use_round ? adder_round_result : operand_a_i);
  assign shift_amt_int = shift_use_round ? shift_amt_norm : (shift_left ? shift_amt_left : shift_amt);
  assign shift_op_a_32 = (operator_i==ALU_ROR) ? {shift_op_a,shift_op_a} :
                          $signed({{32{shift_arithmetic & shift_op_a[31]}},shift_op_a});
  always_comb begin
    case (vector_mode_i)
      VEC_MODE16: begin
        shift_right_result[31:16] = $signed({shift_arithmetic & shift_op_a[31],shift_op_a[31:16]}) >>> shift_amt_int[19:16];
        shift_right_result[15:0]  = $signed({shift_arithmetic & shift_op_a[15],shift_op_a[15:0]}) >>> shift_amt_int[3:0];
      end
      VEC_MODE8: begin
        shift_right_result[31:24] = $signed({shift_arithmetic & shift_op_a[31],shift_op_a[31:24]}) >>> shift_amt_int[26:24];
        shift_right_result[23:16] = $signed({shift_arithmetic & shift_op_a[23],shift_op_a[23:16]}) >>> shift_amt_int[18:16];
        shift_right_result[15:8]  = $signed({shift_arithmetic & shift_op_a[15],shift_op_a[15:8]}) >>> shift_amt_int[10:8];
        shift_right_result[7:0]   = $signed({shift_arithmetic & shift_op_a[7],shift_op_a[7:0]}) >>> shift_amt_int[2:0];
      end
      default: shift_right_result = shift_op_a_32 >> shift_amt_int[4:0];
    endcase
  end
  for (genvar j=0;j<32;j++) begin : g_shl
    assign shift_left_result[j] = shift_right_result[31-j];
  end
  assign shift_result = shift_left ? shift_left_result : shift_right_result;

  // ------------------------------------------------------------------
  // Comparisons (same byte-building-block structure as reference)
  // ------------------------------------------------------------------
  logic [3:0] is_equal, is_greater, cmp_signed, is_equal_vec, is_greater_vec;
  logic [31:0] operand_b_eq;
  logic is_equal_clip;
  always_comb begin
    operand_b_eq = operand_b_neg;
    if (operator_i==ALU_CLIPU) operand_b_eq = 32'b0;
  end
  assign is_equal_clip = (operand_a_i==operand_b_eq);
  wire [2:0] op_hi = operator_i[6:4];
  wire [2:0] op_lo = operator_i[2:0];
  logic signed_cmp;
  always_comb begin
    signed_cmp = ((op_hi==3'b000) & ~op_lo[0]) |
                 ((op_hi==3'b001) & (~op_lo[0] | (op_lo[2] & op_lo[1])));
  end
  always_comb begin
    case (vector_mode_i)
      VEC_MODE8:  cmp_signed = {4{signed_cmp}};
      VEC_MODE16: cmp_signed = {signed_cmp,1'b0,signed_cmp,1'b0};
      default:    cmp_signed = {signed_cmp,3'b000};
    endcase
  end
  for (genvar i=0;i<4;i++) begin : g_cmp
    assign is_equal_vec[i] = (operand_a_i[8*i+7:8*i]==operand_b_i[8*i+7:8*i]);
    assign is_greater_vec[i] = $signed({operand_a_i[8*i+7]&cmp_signed[i],operand_a_i[8*i+7:8*i]}) >
                               $signed({operand_b_i[8*i+7]&cmp_signed[i],operand_b_i[8*i+7:8*i]});
  end
  always_comb begin
    is_equal = {4{is_equal_vec[3]&is_equal_vec[2]&is_equal_vec[1]&is_equal_vec[0]}};
    is_greater = {4{is_greater_vec[3]|(is_equal_vec[3]&(is_greater_vec[2]|(is_equal_vec[2]&(is_greater_vec[1]|(is_equal_vec[1]&is_greater_vec[0])))))}};
    case (vector_mode_i)
      VEC_MODE16: begin
        is_equal[1:0] = {2{is_equal_vec[0]&is_equal_vec[1]}};
        is_equal[3:2] = {2{is_equal_vec[2]&is_equal_vec[3]}};
        is_greater[1:0] = {2{is_greater_vec[1]|(is_equal_vec[1]&is_greater_vec[0])}};
        is_greater[3:2] = {2{is_greater_vec[3]|(is_equal_vec[3]&is_greater_vec[2])}};
      end
      VEC_MODE8: begin is_equal=is_equal_vec; is_greater=is_greater_vec; end
      default: ;
    endcase
  end
  logic [3:0] cmp_result;
  always_comb begin
    cmp_result = is_equal;
    unique case (operator_i)
      ALU_EQ: cmp_result = is_equal;
      ALU_NE: cmp_result = ~is_equal;
      ALU_GTS,ALU_GTU: cmp_result = is_greater;
      ALU_GES,ALU_GEU: cmp_result = is_greater|is_equal;
      ALU_LTS,ALU_SLTS,ALU_LTU,ALU_SLTU: cmp_result = ~(is_greater|is_equal);
      ALU_SLETS,ALU_SLETU,ALU_LES,ALU_LEU: cmp_result = ~is_greater;
      default: ;
    endcase
  end
  assign comparison_result_o = cmp_result[3];

  // min/max/abs
  logic [31:0] result_minmax, minmax_b;
  logic [3:0] sel_minmax;
  logic do_min;
  assign minmax_b = (operator_i==ALU_ABS) ? adder_result : operand_b_i;
  assign do_min = (op_hi==3'b001) & (op_lo[2]==op_lo[1]);
  assign sel_minmax = is_greater ^ {4{do_min}};
  assign result_minmax[31:24] = sel_minmax[3] ? operand_a_i[31:24] : minmax_b[31:24];
  assign result_minmax[23:16] = sel_minmax[2] ? operand_a_i[23:16] : minmax_b[23:16];
  assign result_minmax[15:8]  = sel_minmax[1] ? operand_a_i[15:8]  : minmax_b[15:8];
  assign result_minmax[7:0]   = sel_minmax[0] ? operand_a_i[7:0]   : minmax_b[7:0];

  logic [31:0] clip_result;
  always_comb begin
    clip_result = result_minmax;
    if (operator_i==ALU_CLIPU) begin
      if (operand_a_i[31]||is_equal_clip) clip_result = 32'b0;
    end else begin
      if (adder_sign||is_equal_clip) clip_result = operand_b_neg;
    end
  end

  // ------------------------------------------------------------------
  // Shuffle / pack / extract / insert (copied structure)
  // ------------------------------------------------------------------
  logic [3:0][1:0] shuffle_byte_sel;
  logic [3:0] shuffle_reg_sel, shuffle_through;
  logic [1:0] shuffle_reg1_sel, shuffle_reg0_sel;
  logic [31:0] shuffle_r1, shuffle_r0, shuffle_r1_in, shuffle_r0_in, shuffle_result, pack_result;
  always_comb begin
    shuffle_reg_sel='0; shuffle_reg1_sel=2'b01; shuffle_reg0_sel=2'b10; shuffle_through='1;
    unique case (operator_i)
      ALU_EXT,ALU_EXTS: begin
        if (operator_i==ALU_EXTS) shuffle_reg1_sel=2'b11;
        if (vector_mode_i==VEC_MODE8) begin shuffle_reg_sel[3:1]=3'b111; shuffle_reg_sel[0]=1'b0; end
        else begin shuffle_reg_sel[3:2]=2'b11; shuffle_reg_sel[1:0]=2'b00; end
      end
      ALU_PCKLO: begin
        shuffle_reg1_sel=2'b00;
        if (vector_mode_i==VEC_MODE8) begin shuffle_through=4'b0011; shuffle_reg_sel=4'b0001; end
        else shuffle_reg_sel=4'b0011;
      end
      ALU_PCKHI: begin
        shuffle_reg1_sel=2'b00;
        if (vector_mode_i==VEC_MODE8) begin shuffle_through=4'b1100; shuffle_reg_sel=4'b0100; end
        else shuffle_reg_sel=4'b0011;
      end
      ALU_SHUF2: begin
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_reg_sel[3]=~operand_b_i[26]; shuffle_reg_sel[2]=~operand_b_i[18];
            shuffle_reg_sel[1]=~operand_b_i[10]; shuffle_reg_sel[0]=~operand_b_i[2];
          end
          VEC_MODE16: begin
            shuffle_reg_sel[3]=~operand_b_i[17]; shuffle_reg_sel[2]=~operand_b_i[17];
            shuffle_reg_sel[1]=~operand_b_i[1]; shuffle_reg_sel[0]=~operand_b_i[1];
          end
          default: ;
        endcase
      end
      ALU_INS: begin
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_reg0_sel=2'b00;
            unique case (imm_vec_ext_i)
              2'b00: shuffle_reg_sel=4'b1110;
              2'b01: shuffle_reg_sel=4'b1101;
              2'b10: shuffle_reg_sel=4'b1011;
              2'b11: shuffle_reg_sel=4'b0111;
            endcase
          end
          VEC_MODE16: begin
            shuffle_reg0_sel=2'b01;
            shuffle_reg_sel[3]=~imm_vec_ext_i[0]; shuffle_reg_sel[2]=~imm_vec_ext_i[0];
            shuffle_reg_sel[1]=imm_vec_ext_i[0]; shuffle_reg_sel[0]=imm_vec_ext_i[0];
          end
          default: ;
        endcase
      end
      default: ;
    endcase
  end
  always_comb begin
    shuffle_byte_sel='0;
    unique case (operator_i)
      ALU_EXTS,ALU_EXT: begin
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3]=imm_vec_ext_i[1:0]; shuffle_byte_sel[2]=imm_vec_ext_i[1:0];
            shuffle_byte_sel[1]=imm_vec_ext_i[1:0]; shuffle_byte_sel[0]=imm_vec_ext_i[1:0];
          end
          VEC_MODE16: begin
            shuffle_byte_sel[3]={imm_vec_ext_i[0],1'b1}; shuffle_byte_sel[2]={imm_vec_ext_i[0],1'b1};
            shuffle_byte_sel[1]={imm_vec_ext_i[0],1'b1}; shuffle_byte_sel[0]={imm_vec_ext_i[0],1'b0};
          end
          default: ;
        endcase
      end
      ALU_PCKLO: begin
        unique case (vector_mode_i)
          VEC_MODE8: begin shuffle_byte_sel[3]=0; shuffle_byte_sel[2]=0; shuffle_byte_sel[1]=0; shuffle_byte_sel[0]=0; end
          VEC_MODE16: begin shuffle_byte_sel[3]=2'b01; shuffle_byte_sel[2]=2'b00; shuffle_byte_sel[1]=2'b01; shuffle_byte_sel[0]=2'b00; end
          default: ;
        endcase
      end
      ALU_PCKHI: begin
        unique case (vector_mode_i)
          VEC_MODE8: begin shuffle_byte_sel[3]=0; shuffle_byte_sel[2]=0; shuffle_byte_sel[1]=0; shuffle_byte_sel[0]=0; end
          VEC_MODE16: begin shuffle_byte_sel[3]=2'b11; shuffle_byte_sel[2]=2'b10; shuffle_byte_sel[1]=2'b11; shuffle_byte_sel[0]=2'b10; end
          default: ;
        endcase
      end
      ALU_SHUF2,ALU_SHUF: begin
        unique case (vector_mode_i)
          VEC_MODE8: begin
            shuffle_byte_sel[3]=operand_b_i[25:24]; shuffle_byte_sel[2]=operand_b_i[17:16];
            shuffle_byte_sel[1]=operand_b_i[9:8]; shuffle_byte_sel[0]=operand_b_i[1:0];
          end
          VEC_MODE16: begin
            shuffle_byte_sel[3]={operand_b_i[16],1'b1}; shuffle_byte_sel[2]={operand_b_i[16],1'b0};
            shuffle_byte_sel[1]={operand_b_i[0],1'b1}; shuffle_byte_sel[0]={operand_b_i[0],1'b0};
          end
          default: ;
        endcase
      end
      ALU_INS: begin shuffle_byte_sel[3]=2'b11; shuffle_byte_sel[2]=2'b10; shuffle_byte_sel[1]=2'b01; shuffle_byte_sel[0]=2'b00; end
      default: ;
    endcase
  end
  assign shuffle_r0_in = shuffle_reg0_sel[1] ? operand_a_i :
                         (shuffle_reg0_sel[0] ? {2{operand_a_i[15:0]}} : {4{operand_a_i[7:0]}});
  assign shuffle_r1_in = shuffle_reg1_sel[1] ? { {8{operand_a_i[31]}},{8{operand_a_i[23]}},
                                                 {8{operand_a_i[15]}},{8{operand_a_i[7]}} } :
                         (shuffle_reg1_sel[0] ? operand_c_i : operand_b_i);
  assign shuffle_r0[31:24] = shuffle_byte_sel[3][1] ? (shuffle_byte_sel[3][0]?shuffle_r0_in[31:24]:shuffle_r0_in[23:16]) :
                                                      (shuffle_byte_sel[3][0]?shuffle_r0_in[15:8]:shuffle_r0_in[7:0]);
  assign shuffle_r0[23:16] = shuffle_byte_sel[2][1] ? (shuffle_byte_sel[2][0]?shuffle_r0_in[31:24]:shuffle_r0_in[23:16]) :
                                                      (shuffle_byte_sel[2][0]?shuffle_r0_in[15:8]:shuffle_r0_in[7:0]);
  assign shuffle_r0[15:8]  = shuffle_byte_sel[1][1] ? (shuffle_byte_sel[1][0]?shuffle_r0_in[31:24]:shuffle_r0_in[23:16]) :
                                                      (shuffle_byte_sel[1][0]?shuffle_r0_in[15:8]:shuffle_r0_in[7:0]);
  assign shuffle_r0[7:0]   = shuffle_byte_sel[0][1] ? (shuffle_byte_sel[0][0]?shuffle_r0_in[31:24]:shuffle_r0_in[23:16]) :
                                                      (shuffle_byte_sel[0][0]?shuffle_r0_in[15:8]:shuffle_r0_in[7:0]);
  assign shuffle_r1[31:24] = shuffle_byte_sel[3][1] ? (shuffle_byte_sel[3][0]?shuffle_r1_in[31:24]:shuffle_r1_in[23:16]) :
                                                      (shuffle_byte_sel[3][0]?shuffle_r1_in[15:8]:shuffle_r1_in[7:0]);
  assign shuffle_r1[23:16] = shuffle_byte_sel[2][1] ? (shuffle_byte_sel[2][0]?shuffle_r1_in[31:24]:shuffle_r1_in[23:16]) :
                                                      (shuffle_byte_sel[2][0]?shuffle_r1_in[15:8]:shuffle_r1_in[7:0]);
  assign shuffle_r1[15:8]  = shuffle_byte_sel[1][1] ? (shuffle_byte_sel[1][0]?shuffle_r1_in[31:24]:shuffle_r1_in[23:16]) :
                                                      (shuffle_byte_sel[1][0]?shuffle_r1_in[15:8]:shuffle_r1_in[7:0]);
  assign shuffle_r1[7:0]   = shuffle_byte_sel[0][1] ? (shuffle_byte_sel[0][0]?shuffle_r1_in[31:24]:shuffle_r1_in[23:16]) :
                                                      (shuffle_byte_sel[0][0]?shuffle_r1_in[15:8]:shuffle_r1_in[7:0]);
  assign shuffle_result[31:24] = shuffle_reg_sel[3]?shuffle_r1[31:24]:shuffle_r0[31:24];
  assign shuffle_result[23:16] = shuffle_reg_sel[2]?shuffle_r1[23:16]:shuffle_r0[23:16];
  assign shuffle_result[15:8]  = shuffle_reg_sel[1]?shuffle_r1[15:8]:shuffle_r0[15:8];
  assign shuffle_result[7:0]   = shuffle_reg_sel[0]?shuffle_r1[7:0]:shuffle_r0[7:0];
  assign pack_result[31:24] = shuffle_through[3]?shuffle_result[31:24]:operand_c_i[31:24];
  assign pack_result[23:16] = shuffle_through[2]?shuffle_result[23:16]:operand_c_i[23:16];
  assign pack_result[15:8]  = shuffle_through[1]?shuffle_result[15:8]:operand_c_i[15:8];
  assign pack_result[7:0]   = shuffle_through[0]?shuffle_result[7:0]:operand_c_i[7:0];

  // ------------------------------------------------------------------
  // Bit counting
  // ------------------------------------------------------------------
  logic [31:0] ff_input;
  logic [5:0] cnt_result, clb_result, bitop_result;
  logic [4:0] ff1_result, fl1_result;
  logic ff_no_one;
  cv32e40p_popcnt popcnt_i(.in_i(operand_a_i),.result_o(cnt_result));
  always_comb begin
    ff_input=32'b0;
    case (operator_i)
      ALU_FF1: ff_input=operand_a_i;
      ALU_DIVU,ALU_REMU,ALU_FL1: ff_input=operand_a_rev;
      ALU_DIV,ALU_REM,ALU_CLB: ff_input=operand_a_i[31]?operand_a_neg_rev:operand_a_rev;
      default: ;
    endcase
  end
  cv32e40p_ff_one ff_one_i(.in_i(ff_input),.first_one_o(ff1_result),.no_ones_o(ff_no_one));
  assign fl1_result = 5'd31-ff1_result;
  assign clb_result = ff1_result-5'd1;
  always_comb begin
    bitop_result=6'b0;
    case (operator_i)
      ALU_FF1: bitop_result = ff_no_one?6'd32:{1'b0,ff1_result};
      ALU_FL1: bitop_result = ff_no_one?6'd32:{1'b0,fl1_result};
      ALU_CNT: bitop_result = cnt_result;
      ALU_CLB: begin
        if (ff_no_one) bitop_result = operand_a_i[31]?6'd31:6'd0;
        else bitop_result = clb_result;
      end
      default: ;
    endcase
  end

  // ------------------------------------------------------------------
  // Bit manipulation
  // ------------------------------------------------------------------
  logic extract_is_signed, extract_sign;
  logic [31:0] bmask_inv, bextins_and, bextins_result, bclr_result, bset_result;
  assign bmask_inv = ~bmask;
  assign bextins_and = (operator_i==ALU_BINS)?operand_c_i:{32{extract_sign}};
  assign extract_is_signed = (operator_i==ALU_BEXT);
  assign extract_sign = extract_is_signed & shift_result[bmask_a_i];
  assign bextins_result = (bmask&shift_result)|(bextins_and&bmask_inv);
  assign bclr_result = operand_a_i&bmask_inv;
  assign bset_result = operand_a_i|bmask;

  logic [31:0] radix_2_rev, radix_4_rev, radix_8_rev, reverse_result;
  logic [1:0] radix_mux_sel;
  assign radix_mux_sel = bmask_a_i[1:0];
  for (genvar j=0;j<32;j++) begin : g_rad2 assign radix_2_rev[j]=shift_result[31-j]; end
  for (genvar j=0;j<16;j++) begin : g_rad4 assign radix_4_rev[2*j+1:2*j]=shift_result[31-j*2:31-j*2-1]; end
  for (genvar j=0;j<10;j++) begin : g_rad8 assign radix_8_rev[3*j+2:3*j]=shift_result[31-j*3:31-j*3-2]; end
  assign radix_8_rev[31:30]=2'b0;
  always_comb begin
    unique case (radix_mux_sel)
      2'b00: reverse_result=radix_2_rev;
      2'b01: reverse_result=radix_4_rev;
      2'b10: reverse_result=radix_8_rev;
      default: reverse_result=radix_2_rev;
    endcase
  end

  // ------------------------------------------------------------------
  // Divider
  // ------------------------------------------------------------------
  logic [31:0] result_div;
  logic div_ready, div_signed, div_op_a_signed;
  logic [5:0] div_shift_int;
  assign div_signed = operator_i[0];
  assign div_op_a_signed = operand_a_i[31]&div_signed;
  assign div_shift_int = ff_no_one?6'd31:clb_result;
  assign div_shift = div_shift_int + (div_op_a_signed?6'd0:6'd1);
  assign div_valid = enable_i&&((operator_i==ALU_DIV)||(operator_i==ALU_DIVU)||
                                (operator_i==ALU_REM)||(operator_i==ALU_REMU));
  cv32e40p_alu_div alu_div_i(
    .Clk_CI(clk),.Rst_RBI(rst_n),
    .OpA_DI(operand_b_i),.OpB_DI(shift_left_result),.OpBShift_DI(div_shift),
    .OpBIsZero_SI(cnt_result==0),.OpBSign_SI(div_op_a_signed),.OpCode_SI(operator_i[1:0]),
    .Res_DO(result_div),.InVld_SI(div_valid),.OutRdy_SI(ex_ready_i),.OutVld_SO(div_ready));

  // ------------------------------------------------------------------
  // Result mux
  // ------------------------------------------------------------------
  always_comb begin
    result_o=32'b0;
    unique case (operator_i)
      ALU_AND: result_o=operand_a_i&operand_b_i;
      ALU_OR: result_o=operand_a_i|operand_b_i;
      ALU_XOR: result_o=operand_a_i^operand_b_i;
      ALU_ADD,ALU_ADDR,ALU_ADDU,ALU_ADDUR,ALU_SUB,ALU_SUBR,ALU_SUBU,ALU_SUBUR,
      ALU_SLL,ALU_SRL,ALU_SRA,ALU_ROR: result_o=shift_result;
      ALU_BINS,ALU_BEXT,ALU_BEXTU: result_o=bextins_result;
      ALU_BCLR: result_o=bclr_result;
      ALU_BSET: result_o=bset_result;
      ALU_BREV: result_o=reverse_result;
      ALU_SHUF,ALU_SHUF2,ALU_PCKLO,ALU_PCKHI,ALU_EXT,ALU_EXTS,ALU_INS: result_o=pack_result;
      ALU_MIN,ALU_MINU,ALU_MAX,ALU_MAXU: result_o=result_minmax;
      ALU_ABS: result_o=is_clpx_i?{adder_result[31:16],operand_a_i[15:0]}:result_minmax;
      ALU_CLIP,ALU_CLIPU: result_o=clip_result;
      ALU_EQ,ALU_NE,ALU_GTU,ALU_GEU,ALU_LTU,ALU_LEU,ALU_GTS,ALU_GES,ALU_LTS,ALU_LES: begin
        result_o[31:24]={8{cmp_result[3]}}; result_o[23:16]={8{cmp_result[2]}};
        result_o[15:8]={8{cmp_result[1]}}; result_o[7:0]={8{cmp_result[0]}};
      end
      ALU_SLTS,ALU_SLTU,ALU_SLETS,ALU_SLETU: result_o={31'b0,comparison_result_o};
      ALU_FF1,ALU_FL1,ALU_CLB,ALU_CNT: result_o={26'b0,bitop_result};
      ALU_DIV,ALU_DIVU,ALU_REM,ALU_REMU: result_o=result_div;
      default: ;
    endcase
  end
  assign ready_o=div_ready;
endmodule