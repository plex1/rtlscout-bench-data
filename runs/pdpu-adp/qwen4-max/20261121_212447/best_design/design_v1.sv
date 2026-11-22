// Pipelined 16-lane posit dot-product-accumulate, bit-exact to pdpu_dot16.
// Optimized: direct 4x4 multiply, XOR+popcount instead of per-lane negation,
// rebalanced pipeline (4 register banks + combinational encoder output = 5 cycles).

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

// full adder
module fulladder(
    input logic x,y,z,
    output logic sum,carry
);
    assign sum = (x ^ y ) ^ z;
    assign carry = ((x ^ y) & z) | (x & y);
endmodule

// 5:3 counter for 4:2 compressor
module counter_5to3(
    input logic x1,x2,x3,x4,cin,
    output logic sum,carry,cout
);
    assign sum = x1 ^ x2 ^ x3 ^ x4 ^ cin;
    assign cout = (x1 ^ x2) & x3 | ~(x1 ^ x2) & x1;
    assign carry = (x1 ^ x2 ^ x3 ^ x4) & cin | ~(x1 ^ x2 ^ x3 ^ x4) & x4;
endmodule

// signed max of two
module comparator #(
    parameter int unsigned WIDTH = 8
)(
    input logic signed [WIDTH:0] operand_a,
    input logic signed [WIDTH:0] operand_b,
    output logic signed [WIDTH:0] result_o
);
    logic [1:0] sign_ab;
    logic [WIDTH-1:0] data_a;
    logic [WIDTH-1:0] data_b;

    assign sign_ab = {operand_a[WIDTH],operand_b[WIDTH]};
    assign data_a = operand_a[WIDTH-1:0];
    assign data_b = operand_b[WIDTH-1:0];

    always_comb begin
        case(sign_ab)
            2'b10: result_o = operand_b;
            2'b01: result_o = operand_a;
            default: result_o = (data_a>data_b) ? operand_a : operand_b;
        endcase
    end
endmodule

module compressor_3to2 #(
    parameter int unsigned WIDTH_I = 8,
    parameter int unsigned WIDTH_O = WIDTH_I + pdpu_pkg::clog2(3)
)(
    input logic [3*WIDTH_I-1:0] operands_i,
    output logic [WIDTH_O-1:0] sum_o,
    output logic [WIDTH_O-1:0] carry_o
);
    logic [WIDTH_I-1:0] sum;
    logic [WIDTH_I-1:0] carry;
    generate
        genvar i;
        for(i=0;i<WIDTH_I;i++) begin
            fulladder u_fulladder(
                .x(operands_i[0*WIDTH_I + i]),
                .y(operands_i[1*WIDTH_I + i]),
                .z(operands_i[2*WIDTH_I + i]),
                .sum(sum[i]),
                .carry(carry[i])
            );
        end
    endgenerate
    assign sum_o = sum;
    assign carry_o = {1'b0,carry,1'b0};
endmodule

module compressor_4to2 #(
    parameter int unsigned WIDTH_I = 8,
    parameter int unsigned WIDTH_O = WIDTH_I + pdpu_pkg::clog2(4)
)(
    input logic [4*WIDTH_I-1:0] operands_i,
    output logic [WIDTH_O-1:0] sum_o,
    output logic [WIDTH_O-1:0] carry_o
);
    logic [WIDTH_I-1:0] sum;
    logic [WIDTH_I:0] cin;
    logic [WIDTH_I-1:0] cout;
    logic [WIDTH_I-1:0] carry;

    assign cin[0] = 1'b0;

    generate
        genvar i;
        for(i=0;i<WIDTH_I;i++) begin
            counter_5to3 u_counter_5to3(
                .x1(operands_i[0*WIDTH_I + i]),
                .x2(operands_i[1*WIDTH_I + i]),
                .x3(operands_i[2*WIDTH_I + i]),
                .x4(operands_i[3*WIDTH_I + i]),
                .cin(cin[i]),
                .sum(sum[i]),
                .carry(carry[i]),
                .cout(cout[i])
            );
            assign cin[i+1] = cout[i];
        end
    endgenerate

    logic [1:0] carry_temp;
    assign sum_o = sum;
    assign carry_temp = carry[WIDTH_I-1]+cin[WIDTH_I];
    assign carry_o = {carry_temp,carry[WIDTH_I-2:0],1'b0};
endmodule

// recursive CSA tree, flat operand vector
module csa_tree #(
    parameter int unsigned N = 8,
    parameter int unsigned WIDTH_I = 8,
    parameter int unsigned WIDTH_O = WIDTH_I + pdpu_pkg::clog2(N)
)(
    input logic [N*WIDTH_I-1:0] operands_i,
    output logic [WIDTH_O-1:0] sum_o,
    output logic [WIDTH_O-1:0] carry_o
);
    localparam int unsigned N_A = N/2;
    localparam int unsigned N_B = N - N_A;

    generate
        if (N==1) begin
            assign sum_o = operands_i[0 +: WIDTH_I];
            assign carry_o = '0;
        end
        else if(N==2) begin
            assign sum_o = operands_i[0 +: WIDTH_I];
            assign carry_o = operands_i[WIDTH_I +: WIDTH_I];
        end
        else if(N==3) begin
            compressor_3to2 #(
                .WIDTH_I(WIDTH_I),
                .WIDTH_O(WIDTH_O)
            ) u_compressor_3to2(
                .operands_i(operands_i),
                .sum_o(sum_o),
                .carry_o(carry_o)
            );
        end
        else if(N==4) begin
            compressor_4to2 #(
                .WIDTH_I(WIDTH_I),
                .WIDTH_O(WIDTH_O)
            ) u_compressor_4to2(
                .operands_i(operands_i),
                .sum_o(sum_o),
                .carry_o(carry_o)
            );
        end
        else begin
            logic [N_A*WIDTH_I-1:0] operands_i_A;
            logic [N_B*WIDTH_I-1:0] operands_i_B;
            logic [WIDTH_O-1:0] sum_o_A, sum_o_B, carry_o_A, carry_o_B;

            assign operands_i_A = operands_i[0           +: N_A*WIDTH_I];
            assign operands_i_B = operands_i[N_A*WIDTH_I +: N_B*WIDTH_I];

            csa_tree #(.N(N_A), .WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O))
            ua_csa_tree(.operands_i(operands_i_A), .sum_o(sum_o_A), .carry_o(carry_o_A));

            csa_tree #(.N(N_B), .WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O))
            ub_csa_tree(.operands_i(operands_i_B), .sum_o(sum_o_B), .carry_o(carry_o_B));

            logic [4*WIDTH_O-1:0] operands_i_C;
            assign operands_i_C = {sum_o_A, carry_o_A, sum_o_B, carry_o_B};

            compressor_4to2 #(.WIDTH_I(WIDTH_O), .WIDTH_O(WIDTH_O))
            uc_compressor_4to2(.operands_i(operands_i_C), .sum_o(sum_o), .carry_o(carry_o));
        end
    endgenerate
endmodule

// recursive signed-max tree, flat operand vector
module comp_tree #(
    parameter N = 4,
    parameter WIDTH = 8
)(
    input logic signed [N*(WIDTH+1)-1:0] operands_i,
    output logic signed [WIDTH:0] result_o
);
    localparam int unsigned W   = WIDTH + 1;
    localparam int unsigned N_A = N/2;
    localparam int unsigned N_B = N - N_A;

    generate
        if (N==1) begin : g_leaf
            assign result_o = operands_i[0 +: W];
        end
        else if (N==2) begin : g_pair
            comparator #(.WIDTH(WIDTH)) u_comparator(
                .operand_a(operands_i[0 +: W]),
                .operand_b(operands_i[W +: W]),
                .result_o(result_o)
            );
        end
        else begin : g_split
            logic signed [N_A*W-1:0] operands_i_A;
            logic signed [N_B*W-1:0] operands_i_B;
            logic signed [WIDTH:0]   result_o_A, result_o_B;

            assign operands_i_A = operands_i[0     +: N_A*W];
            assign operands_i_B = operands_i[N_A*W +: N_B*W];

            comp_tree #(.N(N_A), .WIDTH(WIDTH)) ua_comp_tree(
                .operands_i(operands_i_A), .result_o(result_o_A));
            comp_tree #(.N(N_B), .WIDTH(WIDTH)) ub_comp_tree(
                .operands_i(operands_i_B), .result_o(result_o_B));

            comparator #(.WIDTH(WIDTH)) uc_comparator(
                .operand_a(result_o_A), .operand_b(result_o_B), .result_o(result_o));
        end
    endgenerate
endmodule

// barrel shifter
module barrel_shifter #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned SHIFT_WIDTH = 3,
    parameter bit MODE = 1'b0     // 0: left, 1: right
)(
    input logic [WIDTH-1:0] operand_i,
    input logic [SHIFT_WIDTH-1:0] shift_amount,
    output logic [WIDTH-1:0] result_o
);
    logic [WIDTH-1:0] t [SHIFT_WIDTH:0];
    assign t[SHIFT_WIDTH] = operand_i;
    generate
        genvar i;
        if(MODE==1'b0) begin
            for(i=SHIFT_WIDTH-1;i>=0;i--) begin
                assign t[i] = shift_amount[i] ? t[i+1]<<(2**i) : t[i+1];
            end
        end
        else begin
            for(i=SHIFT_WIDTH-1;i>=0;i--) begin
                assign t[i] = shift_amount[i] ? t[i+1]>>(2**i) : t[i+1];
            end
        end
    endgenerate
    assign result_o = t[0];
endmodule

// balanced-tree leading zero counter (MODE=1 style only).
// when empty: cnt_o = WIDTH-1, empty_o = 1 (matches upstream lzc behavior used here)
module lzc #(
    parameter int unsigned WIDTH = 2,
    parameter int unsigned CW = pdpu_pkg::maximum(pdpu_pkg::clog2(WIDTH),1)
)(
    input  logic [WIDTH-1:0] in_i,
    output logic [CW-1:0]    cnt_o,
    output logic             empty_o
);
    generate
        if (WIDTH == 1) begin : g1
            assign cnt_o[0] = ~in_i[0];
            assign empty_o  = ~in_i[0];
        end
        else if (WIDTH == 2) begin : g2
            assign cnt_o[0] = ~in_i[1];
            assign empty_o  = ~(|in_i);
        end
        else begin : gn
            localparam int unsigned HALF = 1 << (CW-1);
            localparam int unsigned WU   = WIDTH - HALF;
            localparam int unsigned CU   = pdpu_pkg::maximum(pdpu_pkg::clog2(WU),1);
            logic [CU-1:0] cu;
            logic [CW-2:0] cl;
            logic eu, el;
            lzc #(.WIDTH(WU)) u_hi(.in_i(in_i[WIDTH-1:HALF]), .cnt_o(cu), .empty_o(eu));
            lzc #(.WIDTH(HALF)) u_lo(.in_i(in_i[HALF-1:0]), .cnt_o(cl), .empty_o(el));
            assign empty_o = eu & el;
            assign cnt_o = eu ? (CW'(WU) + CW'(cl)) : CW'(cu);
        end
    endgenerate
endmodule

// mantissa normalization (left-align to DECIMAL_POINT)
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

    lzc #(.WIDTH(WIDTH)) u_lzc(
        .in_i(operand_i), .cnt_o(leading_zero_count), .empty_o(lzc_zeroes));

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
    ) u_barrel_shifter(
        .operand_i(operand_i), .shift_amount(leading_zero_count), .result_o(result_o));
endmodule

// posit decoder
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

    lzc #(.WIDTH(n-1)) u_lzc(
        .in_i(lzc_operand), .cnt_o(leading_zero_count), .empty_o(lzc_zeroes));

    logic [nd-1:0] runlength;
    logic [nd-1:0] regime_bits;
    logic signed [nd:0] regime_k;

    assign runlength = lzc_zeroes ? (n-1) : leading_zero_count;
    assign regime_bits = lzc_zeroes ? (n-1) : (leading_zero_count+1);
    assign regime_k = regS ? ({1'b0,runlength-1}) : ({1'b1,~runlength+1});

    logic [n-2:0] op_no_rg;
    barrel_shifter #(
        .WIDTH(n-1), .SHIFT_WIDTH(nd), .MODE(1'b0)
    ) u_barrel_shifter(
        .operand_i(operand_value), .shift_amount(regime_bits), .result_o(op_no_rg));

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

// posit encoder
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
    ) u_barrel_shifter(
        .operand_i(value_before_shift), .shift_amount(shift_amount), .result_o(value_after_shift));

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
    assign value_after_round = value_before_round + round_value;

    logic [n-1:0] normal_result;
    assign normal_result = sign_i ? {1'b1,~value_after_round+1} : {1'b0,value_after_round};

    assign result_o = input_not_zero ? normal_result : '0;
endmodule

module pdpu_top_pipelined #(
    parameter int unsigned N = 16,
    parameter int unsigned n_i = 8,
    parameter int unsigned es_i = 2,
    parameter int unsigned n_o = 16,
    parameter int unsigned es_o = 2,
    parameter int unsigned ALIGN_WIDTH = 14
)(
    input logic clk,
    input logic [N*n_i-1:0] operands_a,
    input logic [N*n_i-1:0] operands_b,
    input logic [n_o-1:0] acc,
    output logic [n_o-1:0] result_o
);
    localparam int unsigned EXP_WIDTH_I  = pdpu_pkg::clog2(n_i-1) + es_i;   // 5
    localparam int unsigned MANT_WIDTH_I = n_i-es_i-3;                      // 3
    localparam int unsigned EXP_WIDTH_O  = pdpu_pkg::clog2(n_o-1) + es_o;   // 6
    localparam int unsigned MANT_WIDTH_O = n_o-es_o-3;                      // 11
    localparam int unsigned EXP_WIDTH    = pdpu_pkg::maximum(EXP_WIDTH_I+1,EXP_WIDTH_O); // 6
    localparam int unsigned EW           = EXP_WIDTH+1;                     // 7
    localparam int unsigned MUL_WIDTH    = 2*(MANT_WIDTH_I+1);              // 8
    localparam int unsigned CARRY_WIDTH  = pdpu_pkg::clog2(N+1);            // 5
    localparam int unsigned SUM_WIDTH    = ALIGN_WIDTH + CARRY_WIDTH;       // 19
    localparam int unsigned SW           = SUM_WIDTH+1;                     // 20
    localparam int unsigned SHIFT_WIDTH  = pdpu_pkg::clog2(ALIGN_WIDTH+1);  // 4

    // ---------------- Stage 1 comb: decode ----------------
    logic [N-1:0] signs_a, signs_b;
    logic signed [N*(EXP_WIDTH_I+1)-1:0] rg_exp_a, rg_exp_b;
    logic [N*(MANT_WIDTH_I+1)-1:0] mants_norm_a, mants_norm_b;

    generate
        genvar i;
        for(i=0;i<N;i++) begin: posit_decoding
            posit_decoder #(.n(n_i), .es(es_i)) ua_dec(
                .operand_i(operands_a[(i)*n_i +: n_i]),
                .sign_o(signs_a[i]),
                .rg_exp_o(rg_exp_a[(i)*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]),
                .mant_norm_o(mants_norm_a[(i)*(MANT_WIDTH_I+1) +: (MANT_WIDTH_I+1)]));
            posit_decoder #(.n(n_i), .es(es_i)) ub_dec(
                .operand_i(operands_b[(i)*n_i +: n_i]),
                .sign_o(signs_b[i]),
                .rg_exp_o(rg_exp_b[(i)*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]),
                .mant_norm_o(mants_norm_b[(i)*(MANT_WIDTH_I+1) +: (MANT_WIDTH_I+1)]));
        end
    endgenerate

    logic sign_acc;
    logic signed [EXP_WIDTH_O:0] rg_exp_acc;
    logic [MANT_WIDTH_O:0] mant_norm_acc;

    posit_decoder #(.n(n_o), .es(es_o)) uc_dec(
        .operand_i(acc), .sign_o(sign_acc),
        .rg_exp_o(rg_exp_acc), .mant_norm_o(mant_norm_acc));

    logic [N:0] signs;
    assign signs = {sign_acc, signs_a ^ signs_b};

    logic signed [(N+1)*EW-1:0] rg_exp_items;
    generate
        genvar m;
        for(m=0;m<N;m++) begin
            assign rg_exp_items[(m)*EW +: EW] =
                $signed(rg_exp_a[(m)*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]) +
                $signed(rg_exp_b[(m)*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]);
        end
    endgenerate
    assign rg_exp_items[N*EW +: EW] = $signed(rg_exp_acc);

    // ---------------- pipe1 regs ----------------
    logic [N:0] p1_signs;
    logic signed [(N+1)*EW-1:0] p1_exps;
    logic [N*(MANT_WIDTH_I+1)-1:0] p1_ma, p1_mb;
    logic [MANT_WIDTH_O:0] p1_macc;

    always_ff @(posedge clk) begin
        p1_signs <= signs;
        p1_exps  <= rg_exp_items;
        p1_ma    <= mants_norm_a;
        p1_mb    <= mants_norm_b;
        p1_macc  <= mant_norm_acc;
    end

    // ---------------- Stage 2 comb: multiply, max exp, align, sign-XOR ----------------
    logic [N*MUL_WIDTH-1:0] prods;
    generate
        genvar j;
        for(j=0;j<N;j++) begin: mult
            assign prods[j*MUL_WIDTH +: MUL_WIDTH] =
                p1_ma[j*(MANT_WIDTH_I+1) +: (MANT_WIDTH_I+1)] *
                p1_mb[j*(MANT_WIDTH_I+1) +: (MANT_WIDTH_I+1)];
        end
    endgenerate

    logic signed [EXP_WIDTH:0] exp_max;
    comp_tree #(.N(N+1), .WIDTH(EXP_WIDTH)) u_comp_tree(
        .operands_i(p1_exps), .result_o(exp_max));

    logic [(N+1)*ALIGN_WIDTH-1:0] aligned_x;
    logic [SHIFT_WIDTH-1:0] amt [N+1];
    logic [ALIGN_WIDTH-1:0] prod14 [N+1];
    logic [EW-1:0] diff [N+1];

    generate
        genvar z;
        for(z=0;z<N+1;z++) begin: align
            if (z<N) begin: gprod
                assign prod14[z] = prods[z*MUL_WIDTH +: MUL_WIDTH] << (ALIGN_WIDTH-MUL_WIDTH);
            end
            else begin: gacc
                assign prod14[z] = p1_macc << (ALIGN_WIDTH-MANT_WIDTH_O-2);
            end
            assign diff[z] = $unsigned(exp_max - p1_exps[z*EW +: EW]);
            assign amt[z]  = (|diff[z][EW-1:SHIFT_WIDTH]) ? ALIGN_WIDTH : diff[z][SHIFT_WIDTH-1:0];
            assign aligned_x[z*ALIGN_WIDTH +: ALIGN_WIDTH] = prod14[z] >> amt[z];
        end
    endgenerate

    // popcount of signs (ones to add back for two's complement)
    logic [CARRY_WIDTH-1:0] pc;
    logic [2:0] g0,g1,g2,g3;
    assign g0 = p1_signs[0]+p1_signs[1]+p1_signs[2]+p1_signs[3];
    assign g1 = p1_signs[4]+p1_signs[5]+p1_signs[6]+p1_signs[7];
    assign g2 = p1_signs[8]+p1_signs[9]+p1_signs[10]+p1_signs[11];
    assign g3 = p1_signs[12]+p1_signs[13]+p1_signs[14]+p1_signs[15];
    assign pc = g0+g1+g2+g3+{2'b00,p1_signs[16]};

    // ---------------- pipe2 regs ----------------
    logic [(N+1)*ALIGN_WIDTH-1:0] p2_ax;
    logic [N:0] p2_signs;
    logic [CARRY_WIDTH-1:0] p2_pc;
    logic signed [EXP_WIDTH:0] p2_exp_max;

    always_ff @(posedge clk) begin
        p2_ax      <= aligned_x;
        p2_signs   <= p1_signs;
        p2_pc      <= pc;
        p2_exp_max <= exp_max;
    end

    // ---------------- Stage 3 comb: CSA tree + final add ----------------
    // two's complement via full-width XOR + popcount(signs) injected in tree
    logic [(N+2)*SW-1:0] csa_ops;
    generate
        genvar y;
        for(y=0;y<N+1;y++) begin: ext
            assign csa_ops[y*SW +: SW] =
                {{(SW-ALIGN_WIDTH){p2_signs[y]}},
                 p2_ax[y*ALIGN_WIDTH +: ALIGN_WIDTH] ^ {ALIGN_WIDTH{p2_signs[y]}}};
        end
    endgenerate
    assign csa_ops[(N+1)*SW +: SW] = {{(SW-CARRY_WIDTH){1'b0}}, p2_pc};

    logic [SUM_WIDTH:0] csa_sum, csa_carry;
    csa_tree #(.N(N+2), .WIDTH_I(SW), .WIDTH_O(SW)) u_csa_tree(
        .operands_i(csa_ops), .sum_o(csa_sum), .carry_o(csa_carry));

    logic [SUM_WIDTH:0] sum_result;
    assign sum_result = csa_sum + csa_carry;

    // ---------------- pipe3 regs ----------------
    logic [SUM_WIDTH:0] p3_sum;
    logic signed [EXP_WIDTH:0] p3_exp_max;

    always_ff @(posedge clk) begin
        p3_sum     <= sum_result;
        p3_exp_max <= p2_exp_max;
    end

    // ---------------- Stage 4 comb: abs, normalize, sticky ----------------
    logic final_sign;
    logic [SUM_WIDTH-1:0] sum_c;
    assign final_sign = p3_sum[SUM_WIDTH];
    assign sum_c = final_sign ? (~p3_sum+1) : p3_sum[SUM_WIDTH-1:0];

    logic signed [EXP_WIDTH:0] rg_exp_adjust;
    logic signed [EXP_WIDTH:0] final_rg_exp;
    logic [SUM_WIDTH-1:0] sum_norm;

    mantissa_norm #(
        .WIDTH(SUM_WIDTH), .EXP_WIDTH(EXP_WIDTH), .DECIMAL_POINT(CARRY_WIDTH+2)
    ) u_mantissa_norm(
        .operand_i(sum_c), .exp_adjust(rg_exp_adjust), .result_o(sum_norm));

    assign final_rg_exp = p3_exp_max + rg_exp_adjust;

    logic [MANT_WIDTH_O+2:0] final_mant;
    logic sticky_bit;
    assign sticky_bit = |sum_norm[SUM_WIDTH-MANT_WIDTH_O-3:0];
    assign final_mant = {sum_norm[SUM_WIDTH-1:SUM_WIDTH-MANT_WIDTH_O-2], sticky_bit};

    // ---------------- pipe4 regs ----------------
    logic p4_sign;
    logic signed [EXP_WIDTH:0] p4_exp;
    logic [MANT_WIDTH_O+2:0] p4_mant;

    always_ff @(posedge clk) begin
        p4_sign <= final_sign;
        p4_exp  <= final_rg_exp;
        p4_mant <= final_mant;
    end

    // ---------------- Stage 5 comb: encode ----------------
    logic [n_o-1:0] encoded;
    posit_encoder #(
        .n(n_o), .es(es_o), .EXP_WIDTH(EXP_WIDTH), .MANT_WIDTH(MANT_WIDTH_O+2)
    ) u_posit_encoder(
        .sign_i(p4_sign), .rg_exp_i(p4_exp), .mant_norm_i(p4_mant), .result_o(encoded));

    // ---------------- pipe5 regs (output) ----------------
    always_ff @(posedge clk) result_o <= encoded;

endmodule
