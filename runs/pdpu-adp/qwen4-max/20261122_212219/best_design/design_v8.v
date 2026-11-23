// v8 = v4 with ONE CSA level moved from stage 3 to stage 4 (18->12 registered)
`include "pdpu_lib.vh"

`define FFNR(__q, __d, __clk)        \
  always_ff @(posedge (__clk)) begin \
    __q <= (__d);                    \
  end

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
    localparam int unsigned EXP_WIDTH_I = pdpu_pkg::clog2(n_i-1) + es_i;   // 5
    localparam int unsigned MANT_WIDTH_I = n_i-es_i-3;                     // 3
    localparam int unsigned EXP_WIDTH_O = pdpu_pkg::clog2(n_o-1) + es_o;   // 6
    localparam int unsigned MANT_WIDTH_O = n_o-es_o-3;                     // 11
    localparam int unsigned EXP_WIDTH = pdpu_pkg::maximum(EXP_WIDTH_I+1,EXP_WIDTH_O); // 6
    localparam int unsigned EW = EXP_WIDTH+1;                              // 7
    localparam int unsigned EWI = EXP_WIDTH_I+1;                           // 6
    localparam int unsigned MW = MANT_WIDTH_I+1;                           // 4
    localparam int unsigned MUL_WIDTH = 2*MW;                              // 8
    localparam int unsigned SHIFT_WIDTH = pdpu_pkg::clog2(ALIGN_WIDTH+1);  // 4
    localparam int unsigned CARRY_WIDTH = pdpu_pkg::clog2(N+1);            // 5
    localparam int unsigned SUM_WIDTH = ALIGN_WIDTH + CARRY_WIDTH;         // 19
    localparam int unsigned SW1 = SUM_WIDTH+1;                             // 20

    // Stage 1: decode + multiply
    logic [N-1:0] signs_a, signs_b;
    logic signed [N*EWI-1:0] rg_exp_a, rg_exp_b;
    logic [N*MW-1:0] mants_norm_a, mants_norm_b;
    generate
        genvar i;
        for(i=0;i<N;i++) begin: posit_decoding
            posit_decoder #(.n(n_i), .es(es_i)) ua_posit_decoder (
                .operand_i(operands_a[(i)*n_i +: n_i]),
                .sign_o(signs_a[i]),
                .rg_exp_o(rg_exp_a[(i)*EWI +: EWI]),
                .mant_norm_o(mants_norm_a[(i)*MW +: MW])
            );
            posit_decoder #(.n(n_i), .es(es_i)) ub_posit_decoder (
                .operand_i(operands_b[(i)*n_i +: n_i]),
                .sign_o(signs_b[i]),
                .rg_exp_o(rg_exp_b[(i)*EWI +: EWI]),
                .mant_norm_o(mants_norm_b[(i)*MW +: MW])
            );
        end
    endgenerate

    logic sign_acc;
    logic signed [EXP_WIDTH_O:0] rg_exp_acc;
    logic [MANT_WIDTH_O:0] mant_norm_acc;
    posit_decoder #(.n(n_o), .es(es_o)) uc_posit_decoder (
        .operand_i(acc),
        .sign_o(sign_acc),
        .rg_exp_o(rg_exp_acc),
        .mant_norm_o(mant_norm_acc)
    );

    logic [N:0] signs;
    assign signs = {sign_acc, signs_a ^ signs_b};

    logic signed [N*EW-1:0] rg_exp_c;
    logic [N*MUL_WIDTH-1:0] products;
    generate
        genvar m;
        for(m=0;m<N;m++) begin
            assign rg_exp_c[(m)*EW +: EW] = $signed(rg_exp_a[(m)*EWI +: EWI]) + $signed(rg_exp_b[(m)*EWI +: EWI]);
            assign products[m*MUL_WIDTH +: MUL_WIDTH] = mants_norm_a[m*MW +: MW] * mants_norm_b[m*MW +: MW];
        end
    endgenerate

    // Pipeline 1
    logic [N:0] pipe1_signs;
    logic signed [N*EW-1:0] pipe1_rg_exp_c;
    logic [N*MUL_WIDTH-1:0] pipe1_products;
    logic signed [EXP_WIDTH_O:0] pipe1_rg_exp_acc;
    logic [MANT_WIDTH_O:0] pipe1_mant_norm_acc;
    `FFNR(pipe1_signs,signs,clk)
    `FFNR(pipe1_rg_exp_c,rg_exp_c,clk)
    `FFNR(pipe1_products,products,clk)
    `FFNR(pipe1_rg_exp_acc,rg_exp_acc,clk)
    `FFNR(pipe1_mant_norm_acc,mant_norm_acc,clk)

    // Stage 2: max tree
    logic signed [(N+1)*EW-1:0] rg_exp_items;
    generate
        genvar u;
        for(u=0;u<N;u++) begin
            assign rg_exp_items[(u)*EW +: EW] = pipe1_rg_exp_c[(u)*EW +: EW];
        end
    endgenerate
    assign rg_exp_items[N*EW +: EW] = $signed(pipe1_rg_exp_acc);

    logic signed [EW-1:0] mx_l1 [0:3];
    logic signed [EW-1:0] mx_l2;
    logic signed [EXP_WIDTH:0] rg_exp_max;
    generate
        genvar g4;
        for (g4=0; g4<4; g4++) begin : g_max4_l1
            max4 #(.W(EW)) u_max4 (
                .a(rg_exp_items[(4*g4+0)*EW +: EW]),
                .b(rg_exp_items[(4*g4+1)*EW +: EW]),
                .c(rg_exp_items[(4*g4+2)*EW +: EW]),
                .d(rg_exp_items[(4*g4+3)*EW +: EW]),
                .m(mx_l1[g4])
            );
        end
    endgenerate
    max4 #(.W(EW)) u_max4_l2 (
        .a(mx_l1[0]), .b(mx_l1[1]), .c(mx_l1[2]), .d(mx_l1[3]), .m(mx_l2)
    );
    max2 #(.W(EW)) u_max2_l3 (
        .a(mx_l2), .b(rg_exp_items[N*EW +: EW]), .m(rg_exp_max)
    );

    // Pipeline 2
    logic [N:0] pipe2_signs;
    logic signed [(N+1)*EW-1:0] pipe2_rg_exp_items;
    logic signed [EXP_WIDTH:0] pipe2_rg_exp_max;
    logic [N*MUL_WIDTH-1:0] pipe2_products;
    logic [MANT_WIDTH_O:0] pipe2_mant_norm_acc;
    `FFNR(pipe2_signs,pipe1_signs,clk)
    `FFNR(pipe2_rg_exp_items,rg_exp_items,clk)
    `FFNR(pipe2_rg_exp_max,rg_exp_max,clk)
    `FFNR(pipe2_products,pipe1_products,clk)
    `FFNR(pipe2_mant_norm_acc,pipe1_mant_norm_acc,clk)

    // Stage 3: diff + clamp + align + XOR + popcount + CSA 18->12
    logic [(N+1)*EW-1:0] rg_exp_diff;
    logic [(N+1)*SHIFT_WIDTH-1:0] shift_amount;
    generate
        genvar z;
        for(z=0;z<N+1;z++) begin
            assign rg_exp_diff[z*EW +: EW] = $unsigned(pipe2_rg_exp_max - pipe2_rg_exp_items[z*EW +: EW]);
            assign shift_amount[z*SHIFT_WIDTH +: SHIFT_WIDTH] =
                (|rg_exp_diff[z*EW + SHIFT_WIDTH +: (EW-SHIFT_WIDTH)]) ? ALIGN_WIDTH[SHIFT_WIDTH-1:0]
                                                                    : rg_exp_diff[z*EW +: SHIFT_WIDTH];
        end
    endgenerate

    logic [(N+1)*ALIGN_WIDTH-1:0] product;
    logic [(N+1)*ALIGN_WIDTH-1:0] product_shifted;
    generate
        genvar k;
        for(k=0;k<N;k++) begin
            assign product[k*ALIGN_WIDTH +: ALIGN_WIDTH] =
                pipe2_products[k*MUL_WIDTH +: MUL_WIDTH] << (ALIGN_WIDTH-MUL_WIDTH);
        end
    endgenerate
    assign product[N*ALIGN_WIDTH +: ALIGN_WIDTH] = pipe2_mant_norm_acc << (ALIGN_WIDTH-MANT_WIDTH_O-2);

    logic [(N+1)*ALIGN_WIDTH-1:0] comp14;
    generate
        genvar s;
        for(s=0;s<N+1;s++) begin
            barrel_shifter #(
                .WIDTH(ALIGN_WIDTH), .SHIFT_WIDTH(SHIFT_WIDTH), .MODE(1'b1)
            ) u_barrel_shifter (
                .operand_i(product[s*ALIGN_WIDTH +: ALIGN_WIDTH]),
                .shift_amount(shift_amount[s*SHIFT_WIDTH +: SHIFT_WIDTH]),
                .result_o(product_shifted[s*ALIGN_WIDTH +: ALIGN_WIDTH])
            );
            assign comp14[s*ALIGN_WIDTH +: ALIGN_WIDTH] =
                product_shifted[s*ALIGN_WIDTH +: ALIGN_WIDTH] ^ {ALIGN_WIDTH{pipe2_signs[s]}};
        end
    endgenerate

    logic [CARRY_WIDTH-1:0] sign_popcount;
    always_comb begin
        sign_popcount = '0;
        for (int t = 0; t < N+1; t++) sign_popcount = sign_popcount + pipe2_signs[t];
    end

    logic [17:0][SW1-1:0] ops;
    generate
        genvar y;
        for(y=0;y<N+1;y++) begin : g_ops
            assign ops[y] = {{(SW1-ALIGN_WIDTH){pipe2_signs[y]}}, comp14[y*ALIGN_WIDTH +: ALIGN_WIDTH]};
        end
    endgenerate
    assign ops[17] = {{(SW1-CARRY_WIDTH){1'b0}}, sign_popcount};

    logic [SW1-1:0] r1 [0:11];
    always_comb begin
        logic [SW1-1:0] sv, cv;
        for (int g = 0; g < 6; g++) begin
            sv = ops[3*g] ^ ops[3*g+1] ^ ops[3*g+2];
            cv = (ops[3*g]&ops[3*g+1]) | (ops[3*g]&ops[3*g+2]) | (ops[3*g+1]&ops[3*g+2]);
            r1[2*g]   = sv;
            r1[2*g+1] = {cv[SW1-2:0],1'b0};
        end
    end

    // Pipeline 3
    logic signed [EXP_WIDTH:0] pipe3_rg_exp_max;
    logic [11:0][SW1-1:0] pipe3_r1;
    `FFNR(pipe3_rg_exp_max,pipe2_rg_exp_max,clk)
    generate
        genvar pr;
        for (pr=0; pr<12; pr++) begin : g_r1_ff
            `FFNR(pipe3_r1[pr],r1[pr],clk)
        end
    endgenerate

    // Stage 4: CSA 12->2 + add + prefix negate + select
    logic [SW1-1:0] r2 [0:7];
    logic [SW1-1:0] r3 [0:5];
    logic [SW1-1:0] r4 [0:3];
    logic [SW1-1:0] r5 [0:2];
    logic [SW1-1:0] red_a, red_b;
    always_comb begin
        logic [SW1-1:0] sv, cv;
        // 12 -> 8
        for (int g = 0; g < 4; g++) begin
            sv = pipe3_r1[3*g] ^ pipe3_r1[3*g+1] ^ pipe3_r1[3*g+2];
            cv = (pipe3_r1[3*g]&pipe3_r1[3*g+1]) | (pipe3_r1[3*g]&pipe3_r1[3*g+2]) | (pipe3_r1[3*g+1]&pipe3_r1[3*g+2]);
            r2[2*g]   = sv;
            r2[2*g+1] = {cv[SW1-2:0],1'b0};
        end
        // 8 -> 6
        for (int g = 0; g < 2; g++) begin
            sv = r2[3*g] ^ r2[3*g+1] ^ r2[3*g+2];
            cv = (r2[3*g]&r2[3*g+1]) | (r2[3*g]&r2[3*g+2]) | (r2[3*g+1]&r2[3*g+2]);
            r3[2*g]   = sv;
            r3[2*g+1] = {cv[SW1-2:0],1'b0};
        end
        r3[4] = r2[6];
        r3[5] = r2[7];
        // 6 -> 4
        for (int g = 0; g < 2; g++) begin
            sv = r3[3*g] ^ r3[3*g+1] ^ r3[3*g+2];
            cv = (r3[3*g]&r3[3*g+1]) | (r3[3*g]&r3[3*g+2]) | (r3[3*g+1]&r3[3*g+2]);
            r4[2*g]   = sv;
            r4[2*g+1] = {cv[SW1-2:0],1'b0};
        end
        // 4 -> 3
        sv = r4[0] ^ r4[1] ^ r4[2];
        cv = (r4[0]&r4[1]) | (r4[0]&r4[2]) | (r4[1]&r4[2]);
        r5[0] = sv;
        r5[1] = {cv[SW1-2:0],1'b0};
        r5[2] = r4[3];
        // 3 -> 2
        red_a = r5[0] ^ r5[1] ^ r5[2];
        cv = (r5[0]&r5[1]) | (r5[0]&r5[2]) | (r5[1]&r5[2]);
        red_b = {cv[SW1-2:0],1'b0};
    end

    logic [SW1-1:0] sum_full;
    ks_adder #(.W(SW1)) u_add_pos (
        .a(red_a), .b(red_b), .s(sum_full)
    );

    logic final_sign_c;
    logic [SUM_WIDTH-1:0] sum_c_c;
    assign final_sign_c = sum_full[SUM_WIDTH];

    localparam int unsigned AL = pdpu_pkg::clog2(SW1);
    logic [SW1-1:0] porl [0:AL];
    assign porl[0] = sum_full;
    generate
        genvar l, b;
        for (l = 1; l <= AL; l++) begin : g_or_levels
            for (b = 0; b < SW1; b++) begin : g_or_bits
                if (b >= (1 << (l-1))) begin : g_has
                    assign porl[l][b] = porl[l-1][b] | porl[l-1][b-(1<<(l-1))];
                end else begin : g_no
                    assign porl[l][b] = porl[l-1][b];
                end
            end
        end
    endgenerate
    logic [SW1-1:0] neg_bits;
    generate
        genvar q2;
        for (q2 = 0; q2 < SW1; q2++) begin : g_neg
            if (q2 == 0) begin : g_lsb
                assign neg_bits[q2] = sum_full[q2];
            end else begin : g_rest
                assign neg_bits[q2] = sum_full[q2] ^ porl[AL][q2-1];
            end
        end
    endgenerate
    assign sum_c_c = final_sign_c ? neg_bits[SUM_WIDTH-1:0] : sum_full[SUM_WIDTH-1:0];

    // Pipeline 4
    logic pipe4_final_sign;
    logic [SUM_WIDTH-1:0] pipe4_sum_c;
    logic signed [EXP_WIDTH:0] pipe4_rg_exp_max;
    `FFNR(pipe4_final_sign,final_sign_c,clk)
    `FFNR(pipe4_sum_c,sum_c_c,clk)
    `FFNR(pipe4_rg_exp_max,pipe3_rg_exp_max,clk)

    // Stage 5: normalize + sticky + exponent adjust
    logic signed [EXP_WIDTH:0] rg_exp_adjust;
    logic signed [EXP_WIDTH:0] final_rg_exp;
    logic [SUM_WIDTH-1:0] sum_norm;
    mantissa_norm #(
        .WIDTH(SUM_WIDTH), .EXP_WIDTH(EXP_WIDTH), .DECIMAL_POINT(CARRY_WIDTH+2)
    ) u_mantissa_norm (
        .operand_i(pipe4_sum_c), .exp_adjust(rg_exp_adjust), .result_o(sum_norm)
    );
    assign final_rg_exp = pipe4_rg_exp_max + rg_exp_adjust;

    logic [MANT_WIDTH_O+2:0] final_mant;
    logic [SUM_WIDTH-MANT_WIDTH_O-3:0] sticky_bits;
    logic sticky_bit;
    assign sticky_bits = sum_norm[SUM_WIDTH-MANT_WIDTH_O-3:0];
    assign sticky_bit = |sticky_bits;
    assign final_mant = {sum_norm[SUM_WIDTH-1:SUM_WIDTH-MANT_WIDTH_O-2],sticky_bit};

    // Pipeline 5
    logic pipe5_final_sign;
    logic signed [EXP_WIDTH:0] pipe5_final_rg_exp;
    logic [MANT_WIDTH_O+2:0] pipe5_final_mant;
    `FFNR(pipe5_final_sign,pipe4_final_sign,clk)
    `FFNR(pipe5_final_rg_exp,final_rg_exp,clk)
    `FFNR(pipe5_final_mant,final_mant,clk)

    posit_encoder #(
        .n(n_o), .es(es_o), .EXP_WIDTH(EXP_WIDTH), .MANT_WIDTH(MANT_WIDTH_O+2)
    ) u_posit_encoder (
        .sign_i(pipe5_final_sign),
        .rg_exp_i(pipe5_final_rg_exp),
        .mant_norm_i(pipe5_final_mant),
        .result_o(result_o)
    );
endmodule
