// v7: v6 with 2 levels of pre-compression in stage3 (17 rows -> 8 before pipe3).
// Stage4 tree shrinks to 8 rows. All rows carry-save exact, width 15.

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

module fulladder(
    input logic x,y,z,
    output logic sum,carry
);
    assign sum = (x ^ y ) ^ z;
    assign carry = ((x ^ y) & z) | (x & y);
endmodule

module counter_5to3(
    input logic x1,x2,x3,x4,cin,
    output logic sum,carry,cout
);
    assign sum = x1 ^ x2 ^ x3 ^ x4 ^ cin;
    assign cout = (x1 ^ x2) & x3 | ~(x1 ^ x2) & x1;
    assign carry = (x1 ^ x2 ^ x3 ^ x4) & cin | ~(x1 ^ x2 ^ x3 ^ x4) & x4;
endmodule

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

module comparator3 #(
    parameter int unsigned WIDTH = 8
)(
    input logic signed [WIDTH:0] a,
    input logic signed [WIDTH:0] b,
    input logic signed [WIDTH:0] c,
    output logic signed [WIDTH:0] result_o
);
    logic ab, ac, bc;
    assign ab = (a[WIDTH] != b[WIDTH]) ? ~a[WIDTH] : (a[WIDTH-1:0] > b[WIDTH-1:0]);
    assign ac = (a[WIDTH] != c[WIDTH]) ? ~a[WIDTH] : (a[WIDTH-1:0] > c[WIDTH-1:0]);
    assign bc = (b[WIDTH] != c[WIDTH]) ? ~b[WIDTH] : (b[WIDTH-1:0] > c[WIDTH-1:0]);
    assign result_o = ab ? (ac ? a : c) : (bc ? b : c);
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
            compressor_3to2 #(.WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O))
            u_compressor_3to2(.operands_i(operands_i), .sum_o(sum_o), .carry_o(carry_o));
        end
        else if(N==4) begin
            compressor_4to2 #(.WIDTH_I(WIDTH_I), .WIDTH_O(WIDTH_O))
            u_compressor_4to2(.operands_i(operands_i), .sum_o(sum_o), .carry_o(carry_o));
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

module comp_tree #(
    parameter N = 4,
    parameter WIDTH = 8
)(
    input logic signed [N*(WIDTH+1)-1:0] operands_i,
    output logic signed [WIDTH:0] result_o
);
    localparam int unsigned W   = WIDTH + 1;
    localparam int unsigned N_A = (N+2)/3;
    localparam int unsigned N_B = (N+1)/3;
    localparam int unsigned N_C = N - N_A - N_B;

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
        else if (N==3) begin : g_tri
            comparator3 #(.WIDTH(WIDTH)) u_comparator3(
                .a(operands_i[0 +: W]),
                .b(operands_i[W +: W]),
                .c(operands_i[2*W +: W]),
                .result_o(result_o)
            );
        end
        else begin : g_split
            logic signed [N_A*W-1:0] operands_i_A;
            logic signed [N_B*W-1:0] operands_i_B;
            logic signed [N_C*W-1:0] operands_i_C;
            logic signed [WIDTH:0]   result_o_A, result_o_B, result_o_C;

            assign operands_i_A = operands_i[0           +: N_A*W];
            assign operands_i_B = operands_i[N_A*W       +: N_B*W];
            assign operands_i_C = operands_i[(N_A+N_B)*W +: N_C*W];

            comp_tree #(.N(N_A), .WIDTH(WIDTH)) ua_comp_tree(
                .operands_i(operands_i_A), .result_o(result_o_A));
            comp_tree #(.N(N_B), .WIDTH(WIDTH)) ub_comp_tree(
                .operands_i(operands_i_B), .result_o(result_o_B));
            comp_tree #(.N(N_C), .WIDTH(WIDTH)) uc_comp_tree(
                .operands_i(operands_i_C), .result_o(result_o_C));

            comparator3 #(.WIDTH(WIDTH)) u_comparator3(
                .a(result_o_A), .b(result_o_B), .c(result_o_C), .result_o(result_o));
        end
    endgenerate
endmodule

// flat 3:2-layer CSA
module csa_flat #(
    parameter int unsigned N = 8,
    parameter int unsigned W = 19
)(
    input  logic [N*W-1:0] operands_i,
    output logic [W-1:0]   sum_o,
    output logic [W-1:0]   carry_o
);
    generate
        if (N==1) begin
            assign sum_o = operands_i[0 +: W];
            assign carry_o = '0;
        end
        else if (N==2) begin
            assign sum_o = operands_i[0 +: W];
            assign carry_o = operands_i[W +: W];
        end
        else begin
            localparam int unsigned NG = N/3;
            localparam int unsigned NR = N - 3*NG;
            localparam int unsigned NN = 2*NG + NR;
            logic [NN*W-1:0] nxt;
            genvar t;
            for (t=0;t<NG;t++) begin : g32
                logic [W-1:0] a,b,c,maj;
                assign a = operands_i[(3*t)*W +: W];
                assign b = operands_i[(3*t+1)*W +: W];
                assign c = operands_i[(3*t+2)*W +: W];
                assign maj = (a&b)|(a&c)|(b&c);
                assign nxt[(2*t)*W +: W]   = a ^ b ^ c;
                assign nxt[(2*t+1)*W +: W] = {maj[W-2:0], 1'b0};
            end
            for (t=0;t<NR;t++) begin : gpass
                assign nxt[(2*NG+t)*W +: W] = operands_i[(3*NG+t)*W +: W];
            end
            csa_flat #(.N(NN), .W(W)) u_next(.operands_i(nxt), .sum_o(sum_o), .carry_o(carry_o));
        end
    endgenerate
endmodule

// Sklansky parallel-prefix adder
module sklansky_add #(
    parameter int unsigned W = 19
)(
    input  logic [W-1:0] A,
    input  logic [W-1:0] B,
    output logic [W-1:0] S
);
    localparam int unsigned M = $clog2(W);
    localparam int unsigned NP = 1 << M;
    logic [NP-1:0] G [M+1];
    logic [NP-1:0] P [M+1];
    logic [W-1:0] pt;

    assign pt = A ^ B;
    genvar b;
    generate
        for (b=0;b<NP;b++) begin : init
            if (b<W) begin : gv
                assign G[0][b] = A[b] & B[b];
                assign P[0][b] = A[b] | B[b];
            end else begin : gz
                assign G[0][b] = 1'b0;
                assign P[0][b] = 1'b0;
            end
        end
    endgenerate

    genvar l,k,i;
    generate
        for (l=1;l<=M;l++) begin : lvl
            for (k=0;k<NP/(1<<l);k++) begin : grp
                for (i=0;i<(1<<l);i++) begin : bb
                    localparam int unsigned idx = k*(1<<l)+i;
                    if (i < (1<<(l-1))) begin : white
                        assign G[l][idx] = G[l-1][idx];
                        assign P[l][idx] = P[l-1][idx];
                    end else begin : black
                        localparam int unsigned src = k*(1<<l) + (1<<(l-1)) - 1;
                        assign G[l][idx] = G[l-1][idx] | (P[l-1][idx] & G[l-1][src]);
                        assign P[l][idx] = P[l-1][idx] & P[l-1][src];
                    end
                end
            end
        end
    endgenerate

    generate
        for (b=0;b<W;b++) begin : sum
            if (b==0) begin : s0
                assign S[0] = pt[0];
            end else begin : sn
                assign S[b] = pt[b] ^ G[M][b-1];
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
    localparam int unsigned EXP_WIDTH_I  = pdpu_pkg::clog2(n_i-1) + es_i;
    localparam int unsigned MANT_WIDTH_I = n_i-es_i-3;
    localparam int unsigned EXP_WIDTH_O  = pdpu_pkg::clog2(n_o-1) + es_o;
    localparam int unsigned MANT_WIDTH_O = n_o-es_o-3;
    localparam int unsigned EXP_WIDTH    = pdpu_pkg::maximum(EXP_WIDTH_I+1,EXP_WIDTH_O);
    localparam int unsigned EW           = EXP_WIDTH+1;
    localparam int unsigned MUL_WIDTH    = 2*(MANT_WIDTH_I+1);
    localparam int unsigned CARRY_WIDTH  = pdpu_pkg::clog2(N+1);
    localparam int unsigned SUM_WIDTH    = ALIGN_WIDTH + CARRY_WIDTH;
    localparam int unsigned SW           = SUM_WIDTH+1;
    localparam int unsigned SHIFT_WIDTH  = pdpu_pkg::clog2(ALIGN_WIDTH+1);
    localparam int unsigned PW           = ALIGN_WIDTH+2;   // 16-bit CSA rows

    // ---------------- Stage 1 comb: decode + exponent add ----------------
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

    // ---------------- Stage 2 comb: multiply || max-tree ----------------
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

    // ---------------- pipe2 regs ----------------
    logic [N*MUL_WIDTH-1:0] p2_prods;
    logic [MANT_WIDTH_O:0] p2_macc;
    logic [N:0] p2_signs;
    logic signed [(N+1)*EW-1:0] p2_exps;
    logic signed [EXP_WIDTH:0] p2_exp_max;

    always_ff @(posedge clk) begin
        p2_prods   <= prods;
        p2_macc    <= p1_macc;
        p2_signs   <= p1_signs;
        p2_exps    <= p1_exps;
        p2_exp_max <= exp_max;
    end

    // ---------------- Stage 3 comb: diff + align + sign XOR + popcount + precompress ----------------
    logic [(N+1)*ALIGN_WIDTH-1:0] aligned_x;
    logic [SHIFT_WIDTH-1:0] amt [N+1];
    logic [ALIGN_WIDTH-1:0] prod14 [N+1];
    logic [EW-1:0] diff [N+1];

    generate
        genvar z;
        for(z=0;z<N+1;z++) begin: align
            if (z<N) begin: gprod
                assign prod14[z] = p2_prods[z*MUL_WIDTH +: MUL_WIDTH] << (ALIGN_WIDTH-MUL_WIDTH);
            end
            else begin: gacc
                assign prod14[z] = p2_macc << (ALIGN_WIDTH-MANT_WIDTH_O-2);
            end
            assign diff[z] = $unsigned(p2_exp_max - p2_exps[z*EW +: EW]);
            assign amt[z]  = (|diff[z][EW-1:SHIFT_WIDTH]) ? ALIGN_WIDTH : diff[z][SHIFT_WIDTH-1:0];
            assign aligned_x[z*ALIGN_WIDTH +: ALIGN_WIDTH] =
                (prod14[z] >> amt[z]) ^ {ALIGN_WIDTH{p2_signs[z]}};
        end
    endgenerate

    logic [CARRY_WIDTH-1:0] pc;
    logic [2:0] g0,g1,g2,g3;
    assign g0 = p2_signs[0]+p2_signs[1]+p2_signs[2]+p2_signs[3];
    assign g1 = p2_signs[4]+p2_signs[5]+p2_signs[6]+p2_signs[7];
    assign g2 = p2_signs[8]+p2_signs[9]+p2_signs[10]+p2_signs[11];
    assign g3 = p2_signs[12]+p2_signs[13]+p2_signs[14]+p2_signs[15];
    assign pc = g0+g1+g2+g3+{2'b00,p2_signs[16]};

    // level 1: five 3:2 compressors on lanes 0..14 -> 10 rows; lanes 15,16 pass
    logic [12*PW-1:0] pre_rows;
    generate
        genvar t;
        for(t=0;t<5;t++) begin: precomp
            logic [SUM_WIDTH-1:0] s3, c3;
            compressor_3to2 #(.WIDTH_I(ALIGN_WIDTH), .WIDTH_O(SUM_WIDTH)) u_c32(
                .operands_i(aligned_x[3*t*ALIGN_WIDTH +: 3*ALIGN_WIDTH]),
                .sum_o(s3), .carry_o(c3));
            assign pre_rows[(2*t)*PW +: PW]   = s3[PW-1:0];
            assign pre_rows[(2*t+1)*PW +: PW] = c3[PW-1:0];
        end
    endgenerate
    assign pre_rows[10*PW +: PW] = {1'b0, aligned_x[15*ALIGN_WIDTH +: ALIGN_WIDTH]};
    assign pre_rows[11*PW +: PW] = {1'b0, aligned_x[16*ALIGN_WIDTH +: ALIGN_WIDTH]};

    // level 2: four 3:2 compressors on the 12 rows -> 8 rows
    logic [8*PW-1:0] pre2_rows;
    generate
        genvar t2;
        for(t2=0;t2<4;t2++) begin: precomp2
            logic [SUM_WIDTH-1:0] s3, c3;
            compressor_3to2 #(.WIDTH_I(PW), .WIDTH_O(SUM_WIDTH)) u_c32(
                .operands_i(pre_rows[3*t2*PW +: 3*PW]),
                .sum_o(s3), .carry_o(c3));
            assign pre2_rows[(2*t2)*PW +: PW]   = s3[PW-1:0];
            assign pre2_rows[(2*t2+1)*PW +: PW] = c3[PW-1:0];
        end
    endgenerate

    // ---------------- pipe3 regs ----------------
    logic [8*PW-1:0] p3_rows;
    logic [CARRY_WIDTH-1:0] p3_pc;
    logic signed [EXP_WIDTH:0] p3_exp_max;

    always_ff @(posedge clk) begin
        p3_rows    <= pre2_rows;
        p3_pc      <= pc;
        p3_exp_max <= p2_exp_max;
    end

    // ---------------- Stage 4 comb: CSA tree + Sklansky CPA + correction ----------------
    logic [9*PW-1:0] csa_ops;
    assign csa_ops[0 +: 8*PW] = p3_rows;
    assign csa_ops[8*PW +: PW] = {{(PW-CARRY_WIDTH){1'b0}}, p3_pc};

    logic [9*SUM_WIDTH-1:0] csa_ops19;
    generate
        genvar w;
        for(w=0;w<9;w++) begin: ext19
            assign csa_ops19[w*SUM_WIDTH +: SUM_WIDTH] =
                {{(SUM_WIDTH-PW){1'b0}}, csa_ops[w*PW +: PW]};
        end
    endgenerate

    logic [SUM_WIDTH-1:0] csa_sum, csa_carry;
    csa_flat #(.N(9), .W(SUM_WIDTH)) u_csa_tree(
        .operands_i(csa_ops19), .sum_o(csa_sum), .carry_o(csa_carry));

    logic [SUM_WIDTH-1:0] lp;
    sklansky_add #(.W(SUM_WIDTH)) u_cpa(.A(csa_sum), .B(csa_carry), .S(lp));

    logic [CARRY_WIDTH:0] hi;
    assign hi = {1'b0, lp[SUM_WIDTH-1:ALIGN_WIDTH]} - {1'b0, p3_pc};

    logic [SUM_WIDTH:0] sum_result;
    assign sum_result = {hi, lp[ALIGN_WIDTH-1:0]};

    // ---------------- pipe4 regs ----------------
    logic [SUM_WIDTH:0] p4_sum;
    logic signed [EXP_WIDTH:0] p4_exp_max;

    always_ff @(posedge clk) begin
        p4_sum     <= sum_result;
        p4_exp_max <= p3_exp_max;
    end

    // ---------------- Stage 5 comb: abs + normalize + sticky ----------------
    logic final_sign;
    logic [SUM_WIDTH-1:0] sum_c;
    assign final_sign = p4_sum[SUM_WIDTH];
    assign sum_c = final_sign ? (~p4_sum+1) : p4_sum[SUM_WIDTH-1:0];

    logic signed [EXP_WIDTH:0] rg_exp_adjust;
    logic signed [EXP_WIDTH:0] final_rg_exp;
    logic [SUM_WIDTH-1:0] sum_norm;

    mantissa_norm #(
        .WIDTH(SUM_WIDTH), .EXP_WIDTH(EXP_WIDTH), .DECIMAL_POINT(CARRY_WIDTH+2)
    ) u_mantissa_norm(
        .operand_i(sum_c), .exp_adjust(rg_exp_adjust), .result_o(sum_norm));

    assign final_rg_exp = p4_exp_max + rg_exp_adjust;

    logic [MANT_WIDTH_O+2:0] final_mant;
    logic sticky_bit;
    assign sticky_bit = |sum_norm[SUM_WIDTH-MANT_WIDTH_O-3:0];
    assign final_mant = {sum_norm[SUM_WIDTH-1:SUM_WIDTH-MANT_WIDTH_O-2], sticky_bit};

    // ---------------- pipe5 regs ----------------
    logic p5_sign;
    logic signed [EXP_WIDTH:0] p5_exp;
    logic [MANT_WIDTH_O+2:0] p5_mant;

    always_ff @(posedge clk) begin
        p5_sign <= final_sign;
        p5_exp  <= final_rg_exp;
        p5_mant <= final_mant;
    end

    // ---------------- output comb: encode ----------------
    posit_encoder #(
        .n(n_o), .es(es_o), .EXP_WIDTH(EXP_WIDTH), .MANT_WIDTH(MANT_WIDTH_O+2)
    ) u_posit_encoder(
        .sign_i(p5_sign), .rg_exp_i(p5_exp), .mant_norm_i(p5_mant), .result_o(result_o));

endmodule
