// PDPU dot-16, 5-stage pipelined -- restructured datapath (v2).
// Bit-exact with the combinational pdpu_dot16 reference.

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

package cf_math_pkg;
    function automatic integer clog(input integer n);
        begin
            n = n-1;
            for(clog=0; n>0; clog=clog+1)
                n = n>>1;
        end
    endfunction
    function automatic integer unsigned idx_width (input integer unsigned num_idx);
        idx_width = (num_idx > 32'd1) ? $unsigned(clog(num_idx)) : 32'd1;
    endfunction
endpackage

// ---------------- barrel shifter ----------------
module barrel_shifter #(
    parameter int unsigned WIDTH = 8,
    parameter int unsigned SHIFT_WIDTH = 3,
    parameter bit MODE = 1'b0
)(
    input logic [WIDTH-1:0] operand_i,
    input logic [SHIFT_WIDTH-1:0] shift_amount,
    output logic [WIDTH-1:0] result_o
);
    logic [SHIFT_WIDTH-1:0][WIDTH-1:0] temp_results;
    assign temp_results[SHIFT_WIDTH-1] = operand_i;
    generate
        genvar i;
        if(MODE==1'b0) begin
            for(i=SHIFT_WIDTH-1;i>0;i--) begin
                assign temp_results[i-1] = shift_amount[i] ? temp_results[i]<<(2**i) : temp_results[i];
            end
            assign result_o = shift_amount[0] ? temp_results[0]<<1 : temp_results[0];
        end
        else begin
            for(i=SHIFT_WIDTH-1;i>0;i--) begin
                assign temp_results[i-1] = shift_amount[i] ? temp_results[i]>>(2**i) : temp_results[i];
            end
            assign result_o = shift_amount[0] ? temp_results[0]>>1 : temp_results[0];
        end
    endgenerate
endmodule

// ---------------- leading zero counter ----------------
module lzc #(
  parameter int unsigned WIDTH = 2,
  parameter bit          MODE  = 1'b0,
  parameter int unsigned CNT_WIDTH = cf_math_pkg::idx_width(WIDTH)
) (
  input  logic [WIDTH-1:0]     in_i,
  output logic [CNT_WIDTH-1:0] cnt_o,
  output logic                 empty_o
);
  if (WIDTH == 1) begin : gen_degenerate_lzc
    assign cnt_o[0] = !in_i[0];
    assign empty_o = !in_i[0];
  end else begin : gen_lzc
    localparam int unsigned NumLevels = cf_math_pkg::clog(WIDTH);
    logic [WIDTH*NumLevels-1:0] index_lut;
    logic [2**NumLevels-1:0] sel_nodes;
    logic [(2**NumLevels)*NumLevels-1:0] index_nodes;
    logic [WIDTH-1:0] in_tmp;

    always_comb begin : flip_vector
      for (int unsigned i = 0; i < WIDTH; i++) begin
        in_tmp[i] = (MODE) ? in_i[WIDTH-1-i] : in_i[i];
      end
    end

    for (genvar j = 0; $unsigned(j) < WIDTH; j++) begin : g_index_lut
      assign index_lut[(j)*NumLevels +: NumLevels] = ($unsigned(j));
    end

    for (genvar level = 0; $unsigned(level) < NumLevels; level++) begin : g_levels
      if ($unsigned(level) == NumLevels - 1) begin : g_last_level
        for (genvar k = 0; k < 2 ** level; k++) begin : g_level
          if ($unsigned(k) * 2 < WIDTH - 1) begin : g_reduce
            assign sel_nodes[2 ** level - 1 + k] = in_tmp[k * 2] | in_tmp[k * 2 + 1];
            assign index_nodes[(2 ** level - 1 + k)*NumLevels +: NumLevels] = (in_tmp[k * 2] == 1'b1)
              ? index_lut[(k * 2)*NumLevels +: NumLevels] :
                index_lut[(k * 2 + 1)*NumLevels +: NumLevels];
          end
          if ($unsigned(k) * 2 == WIDTH - 1) begin : g_base
            assign sel_nodes[2 ** level - 1 + k] = in_tmp[k * 2];
            assign index_nodes[(2 ** level - 1 + k)*NumLevels +: NumLevels] = index_lut[(k * 2)*NumLevels +: NumLevels];
          end
          if ($unsigned(k) * 2 > WIDTH - 1) begin : g_out_of_range
            assign sel_nodes[2 ** level - 1 + k] = 1'b0;
            assign index_nodes[(2 ** level - 1 + k)*NumLevels +: NumLevels] = '0;
          end
        end
      end else begin : g_not_last_level
        for (genvar l = 0; l < 2 ** level; l++) begin : g_level
          assign sel_nodes[2 ** level - 1 + l] =
              sel_nodes[2 ** (level + 1) - 1 + l * 2] | sel_nodes[2 ** (level + 1) - 1 + l * 2 + 1];
          assign index_nodes[(2 ** level - 1 + l)*NumLevels +: NumLevels] = (sel_nodes[2 ** (level + 1) - 1 + l * 2] == 1'b1)
            ? index_nodes[(2 ** (level + 1) - 1 + l * 2)*NumLevels +: NumLevels] :
              index_nodes[(2 ** (level + 1) - 1 + l * 2 + 1)*NumLevels +: NumLevels];
        end
      end
    end

    assign cnt_o = NumLevels > $unsigned(0) ? index_nodes[(0)*NumLevels +: NumLevels] : {(cf_math_pkg::clog(WIDTH)) {1'b0}};
    assign empty_o = NumLevels > $unsigned(0) ? ~sel_nodes[0] : ~(|in_i);
  end : gen_lzc
endmodule

// ---------------- posit decoder ----------------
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

    lzc #(.WIDTH(n-1), .MODE(1'b1)) u_lzc(
        .in_i(lzc_operand),
        .cnt_o(leading_zero_count),
        .empty_o(lzc_zeroes)
    );

    logic [nd-1:0] runlength;
    logic [nd-1:0] regime_bits;
    logic signed [nd:0] regime_k;

    assign runlength = lzc_zeroes ? (n-1) : leading_zero_count;
    assign regime_bits = lzc_zeroes ? (n-1) : (leading_zero_count+1);
    assign regime_k = regS ? ({1'b0,runlength-1}) : ({1'b1,~runlength+1});

    logic [n-2:0] op_no_rg;
    barrel_shifter #(.WIDTH(n-1), .SHIFT_WIDTH(nd), .MODE(1'b0)) u_barrel_shifter(
        .operand_i(operand_value),
        .shift_amount(regime_bits),
        .result_o(op_no_rg)
    );

    assign sign_o = sign;

    logic [es:0] exp;
    if(es==0) begin
        assign exp = 0;
    end else begin
        assign exp = op_no_rg[n-2:n-2-es+1];
    end
    assign rg_exp_o = regime_k << es | exp;

    logic implicit_bit;
    assign implicit_bit = |operand_i[n-2:0];
    assign mant_norm_o = {implicit_bit, op_no_rg[n-2-es:2]};
endmodule

// ---------------- posit encoder ----------------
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
    end else begin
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
    end else begin
        assign rg_exp_mant = {regime, exp[es-1:0], mant_norm_i[MANT_WIDTH-1:0]};
    end

    localparam int unsigned MAX_SHIFT_AMOUNT = MANT_WIDTH + es + 1;
    localparam int unsigned SHIFT_WIDTH = pdpu_pkg::clog2(MAX_SHIFT_AMOUNT+1);
    logic [SHIFT_WIDTH-1:0] shift_amount;

    assign shift_amount = (regime_bits>=n) ? MAX_SHIFT_AMOUNT : (regime_bits+(MANT_WIDTH+es-n+1));

    logic [TEMP_WIDTH+MAX_SHIFT_AMOUNT-1:0] value_before_shift, value_after_shift;
    assign value_before_shift = rg_exp_mant << MAX_SHIFT_AMOUNT;
    barrel_shifter #(
        .WIDTH(TEMP_WIDTH+MAX_SHIFT_AMOUNT),
        .SHIFT_WIDTH(SHIFT_WIDTH),
        .MODE(1'b1)
    ) u_barrel_shifter(
        .operand_i(value_before_shift),
        .shift_amount(shift_amount),
        .result_o(value_after_shift)
    );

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

// ---------------- parallel prefix adder (Sklansky) ----------------
module padd #(parameter int W = 20)(
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    output logic [W-1:0] s
);
    localparam int L = $clog2(W);
    logic [W-1:0] gi, pi, pt;
    assign gi = a & b;
    assign pi = a | b;
    assign pt = a ^ b;

    logic [(L+1)*W-1:0] G, P;
    assign G[W-1:0] = gi;
    assign P[W-1:0] = pi;
    generate
        for (genvar l = 1; l <= L; l++) begin : lv
            for (genvar k = 0; k < W; k++) begin : bt
                localparam int BLK  = 1 << l;
                localparam int HALF = 1 << (l-1);
                if ((k % BLK) < HALF) begin : g_pass
                    assign G[l*W+k] = G[(l-1)*W+k];
                    assign P[l*W+k] = P[(l-1)*W+k];
                end else begin : g_comb
                    localparam int SRC = (k/BLK)*BLK + HALF - 1;
                    assign G[l*W+k] = G[(l-1)*W+k] | (P[(l-1)*W+k] & G[(l-1)*W+SRC]);
                    assign P[l*W+k] = P[(l-1)*W+k] & P[(l-1)*W+SRC];
                end
            end
        end
    endgenerate
    assign s = pt ^ {G[L*W+W-2:0], 1'b0};
endmodule

// ---------------- unsigned compare: gt ----------------
module ugt #(parameter int W = 7)(
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    output logic         gt
);
    localparam int L = $clog2(W);
    logic [(L+1)*W-1:0] g, e;
    generate
        for (genvar i = 0; i < W; i++) begin : g0
            assign g[i] = a[i] & ~b[i];
            assign e[i] = ~(a[i] ^ b[i]);
        end
        for (genvar l = 0; l < L; l++) begin : gl
            localparam int NW = (W + (1<<l) - 1) >> l;
            localparam int NN = (NW + 1) >> 1;
            for (genvar j = 0; j < NN; j++) begin : gj
                if (2*j+1 < NW) begin : g_pair
                    assign g[(l+1)*W + j] = g[l*W + 2*j+1] | (e[l*W + 2*j+1] & g[l*W + 2*j]);
                    assign e[(l+1)*W + j] = e[l*W + 2*j+1] & e[l*W + 2*j];
                end else begin : g_pass
                    assign g[(l+1)*W + j] = g[l*W + 2*j];
                    assign e[(l+1)*W + j] = e[l*W + 2*j];
                end
            end
            for (genvar j = NN; j < W; j++) begin : g_zero
                assign g[(l+1)*W + j] = 1'b0;
                assign e[(l+1)*W + j] = 1'b1;
            end
        end
    endgenerate
    assign gt = g[L*W];
endmodule

// ---------------- max of 2 ----------------
module max2 #(parameter int W = 7)(
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    output logic [W-1:0] y
);
    logic gt;
    ugt #(.W(W)) u (.a(a), .b(b), .gt(gt));
    assign y = gt ? a : b;
endmodule

// ---------------- max of 4 (all-pairs, depth ~7) ----------------
module max4 #(parameter int W = 7)(
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    input  logic [W-1:0] c,
    input  logic [W-1:0] d,
    output logic [W-1:0] y
);
    logic gab, gac, gad, gbc, gbd, gcd;
    ugt #(.W(W)) u1 (.a(a), .b(b), .gt(gab));
    ugt #(.W(W)) u2 (.a(a), .b(c), .gt(gac));
    ugt #(.W(W)) u3 (.a(a), .b(d), .gt(gad));
    ugt #(.W(W)) u4 (.a(b), .b(c), .gt(gbc));
    ugt #(.W(W)) u5 (.a(b), .b(d), .gt(gbd));
    ugt #(.W(W)) u6 (.a(c), .b(d), .gt(gcd));
    logic aw, bw, cw;
    assign aw = gab & gac & gad;
    assign bw = ~gab & gbc & gbd;
    assign cw = ~gac & ~gbc & gcd;
    assign y = aw ? a : (bw ? b : (cw ? c : d));
endmodule

// ---------------- max of 17 (4+4+4+4+1 -> 5 -> max4 + max2 -> max2) ----------------
module max17 #(parameter int W = 7)(
    input  logic [17*W-1:0] in_i,
    output logic [W-1:0]    max_o
);
    logic [W-1:0] w0, w1, w2, w3, w4, m0, m1;
    max4 #(.W(W)) g0 (.a(in_i[0*W +: W]), .b(in_i[1*W +: W]), .c(in_i[2*W +: W]), .d(in_i[3*W +: W]), .y(w0));
    max4 #(.W(W)) g1 (.a(in_i[4*W +: W]), .b(in_i[5*W +: W]), .c(in_i[6*W +: W]), .d(in_i[7*W +: W]), .y(w1));
    max4 #(.W(W)) g2 (.a(in_i[8*W +: W]), .b(in_i[9*W +: W]), .c(in_i[10*W +: W]), .d(in_i[11*W +: W]), .y(w2));
    max4 #(.W(W)) g3 (.a(in_i[12*W +: W]), .b(in_i[13*W +: W]), .c(in_i[14*W +: W]), .d(in_i[15*W +: W]), .y(w3));
    assign w4 = in_i[16*W +: W];
    max4 #(.W(W)) h0 (.a(w0), .b(w1), .c(w2), .d(w3), .y(m0));
    max2 #(.W(W)) h1 (.a(m0), .b(w4), .y(m1));
    assign max_o = m1;
endmodule

// ---------------- 3:2 CSA reduction tree ----------------
module csa32 #(parameter int N = 8, parameter int W = 20)(
    input  logic [N*W-1:0] ops,
    output logic [W-1:0]   sum_o,
    output logic [W-1:0]   carry_o
);
    generate
        if (N == 1) begin : g1
            assign sum_o = ops[0 +: W];
            assign carry_o = {W{1'b0}};
        end else if (N == 2) begin : g2
            assign sum_o = ops[0 +: W];
            assign carry_o = ops[W +: W];
        end else begin : g3
            localparam int NG = N / 3;
            localparam int NR = N % 3;
            localparam int NO = 2*NG + NR;
            logic [NO*W-1:0] nxt;
            for (genvar g = 0; g < NG; g++) begin : gg
                logic [W-1:0] x, y, z, s, c;
                assign x = ops[(3*g+0)*W +: W];
                assign y = ops[(3*g+1)*W +: W];
                assign z = ops[(3*g+2)*W +: W];
                assign s = x ^ y ^ z;
                assign c = (x & y) | (x & z) | (y & z);
                assign nxt[(2*g+0)*W +: W] = s;
                assign nxt[(2*g+1)*W +: W] = {c[W-2:0], 1'b0};
            end
            for (genvar r = 0; r < NR; r++) begin : gr
                assign nxt[(2*NG+r)*W +: W] = ops[(3*NG+r)*W +: W];
            end
            csa32 #(.N(NO), .W(W)) u_nxt (
                .ops(nxt),
                .sum_o(sum_o),
                .carry_o(carry_o)
            );
        end
    endgenerate
endmodule

// ---------------- top ----------------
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
    localparam int unsigned MANT_WIDTH_I = n_i - es_i - 3;                  // 3
    localparam int unsigned EXP_WIDTH_O = pdpu_pkg::clog2(n_o-1) + es_o;    // 6
    localparam int unsigned MANT_WIDTH_O = n_o - es_o - 3;                  // 11
    localparam int unsigned EXP_WIDTH = pdpu_pkg::maximum(EXP_WIDTH_I+1, EXP_WIDTH_O); // 6
    localparam int unsigned CARRY_WIDTH = pdpu_pkg::clog2(N+1);             // 5
    localparam int unsigned SUM_WIDTH = ALIGN_WIDTH + CARRY_WIDTH;          // 19
    localparam int unsigned NW = N + 1;                                     // 17
    localparam int unsigned EW = EXP_WIDTH + 1;                             // 7
    localparam int unsigned MW = MANT_WIDTH_I + 1;                          // 4
    localparam int unsigned MUL_W = 2*MW;                                   // 8
    localparam int unsigned AWW = SUM_WIDTH + 1;                            // 20
    localparam int unsigned NOP = NW + 2;                                   // 19 CSA operands

    // ================= stage 1: decode + exp add + multiply =================
    logic [N-1:0] s_a, s_b;
    logic [N*6-1:0] e_a, e_b;
    logic [N*MW-1:0] m_a, m_b;
    logic s_acc;
    logic [EW-1:0] e_acc;
    logic [MANT_WIDTH_O:0] m_acc;

    generate
        for (genvar i = 0; i < N; i++) begin : dec
            posit_decoder #(.n(n_i), .es(es_i)) ua (
                .operand_i(operands_a[i*n_i +: n_i]),
                .sign_o(s_a[i]),
                .rg_exp_o(e_a[i*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]),
                .mant_norm_o(m_a[i*MW +: MW])
            );
            posit_decoder #(.n(n_i), .es(es_i)) ub (
                .operand_i(operands_b[i*n_i +: n_i]),
                .sign_o(s_b[i]),
                .rg_exp_o(e_b[i*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]),
                .mant_norm_o(m_b[i*MW +: MW])
            );
        end
    endgenerate

    posit_decoder #(.n(n_o), .es(es_o)) uacc (
        .operand_i(acc),
        .sign_o(s_acc),
        .rg_exp_o(e_acc),
        .mant_norm_o(m_acc)
    );

    logic [NW-1:0] signs_in;
    logic [N*EW-1:0] ec_in;
    logic [N*MUL_W-1:0] prod_in;
    assign signs_in = {s_acc, s_a ^ s_b};
    generate
        for (genvar i = 0; i < N; i++) begin : gs1
            assign ec_in[i*EW +: EW] = $signed(e_a[i*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)])
                                     + $signed(e_b[i*(EXP_WIDTH_I+1) +: (EXP_WIDTH_I+1)]);
            assign prod_in[i*MUL_W +: MUL_W] = m_a[i*MW +: MW] * m_b[i*MW +: MW];
        end
    endgenerate

    // pipe1
    logic [NW-1:0] p1_signs;
    logic [NW*EW-1:0] p1_items;
    logic [N*MUL_W-1:0] p1_prod;
    logic [MANT_WIDTH_O:0] p1_macc;

    always_ff @(posedge clk) begin
        p1_signs <= signs_in;
        p1_items <= {e_acc, ec_in};
        p1_prod  <= prod_in;
        p1_macc  <= m_acc;
    end

    // ================= stage 2: exponent max + shift amounts =================
    logic [NW*EW-1:0] exp_biased;
    logic [EW-1:0] exp_max_u, exp_max;
    generate
        for (genvar i = 0; i < NW; i++) begin : bias
            assign exp_biased[i*EW +: EW] = {~p1_items[i*EW + EW-1], p1_items[i*EW +: EW-1]};
        end
    endgenerate
    max17 #(.W(EW)) u_max (.in_i(exp_biased), .max_o(exp_max_u));
    assign exp_max = {~exp_max_u[EW-1], exp_max_u[EW-2:0]};

    logic [NW*4-1:0] sh_in;
    generate
        for (genvar i = 0; i < NW; i++) begin : shf
            logic [EW-1:0] diff;
            assign diff = exp_max - p1_items[i*EW +: EW];
            assign sh_in[i*4 +: 4] = (|diff[EW-1:4]) ? 4'd14 : diff[3:0];
        end
    endgenerate

    // pipe2
    logic [NW-1:0] p2_signs;
    logic [NW*4-1:0] p2_sh;
    logic [N*MUL_W-1:0] p2_prod;
    logic [EW-1:0] p2_max;
    logic [MANT_WIDTH_O:0] p2_macc;

    always_ff @(posedge clk) begin
        p2_signs <= p1_signs;
        p2_sh    <= sh_in;
        p2_prod  <= p1_prod;
        p2_max   <= exp_max;
        p2_macc  <= p1_macc;
    end

    // ================= stage 3: align + signed sum =================
    logic [NW*AWW-1:0] csa_ops;
    logic [4:0] pc;
    always_comb begin
        pc = 5'd0;
        for (int i = 0; i < NW; i++) pc = pc + {4'b0, p2_signs[i]};
    end

    generate
        for (genvar i = 0; i < NW; i++) begin : al
            logic [ALIGN_WIDTH-1:0] raw, aligned, masked;
            if (i < N) begin : g_lane
                assign raw = {p2_prod[i*MUL_W +: MUL_W], {(ALIGN_WIDTH-MUL_W){1'b0}}};
            end else begin : g_acc
                assign raw = {{(ALIGN_WIDTH-MANT_WIDTH_O-2){1'b0}}, p2_macc, 1'b0};
            end
            assign aligned = raw >> p2_sh[i*4 +: 4];
            assign masked = aligned ^ {ALIGN_WIDTH{p2_signs[i]}};
            assign csa_ops[i*AWW +: AWW] = {{(AWW-ALIGN_WIDTH){1'b0}}, masked};
        end
    endgenerate
    assign csa_ops[NW*AWW +: AWW]   = {{(AWW-5){1'b0}}, pc};
    assign csa_ops[(NW+1)*AWW +: AWW] = {6'd0 - {1'b0, pc}, {ALIGN_WIDTH{1'b0}}};

    logic [AWW-1:0] csa_sum, csa_carry, sum_result;
    csa32 #(.N(NOP), .W(AWW)) u_csa (
        .ops(csa_ops),
        .sum_o(csa_sum),
        .carry_o(csa_carry)
    );
    padd #(.W(AWW)) u_fadd (.a(csa_sum), .b(csa_carry), .s(sum_result));

    // pipe3
    logic [AWW-1:0] p3_sum;
    logic [EW-1:0] p3_max;
    always_ff @(posedge clk) begin
        p3_sum <= sum_result;
        p3_max <= p2_max;
    end

    // ================= stage 4: abs + normalize =================
    logic final_sign;
    logic [SUM_WIDTH-1:0] sum_c;
    assign final_sign = p3_sum[AWW-1];
    assign sum_c = final_sign ? ((~p3_sum[SUM_WIDTH-1:0]) + 1'b1) : p3_sum[SUM_WIDTH-1:0];

    localparam int unsigned LZW = pdpu_pkg::clog2(SUM_WIDTH);   // 5
    logic [LZW-1:0] lz;
    logic lz_empty;
    lzc #(.WIDTH(SUM_WIDTH), .MODE(1'b1)) u_lzc19 (
        .in_i(sum_c),
        .cnt_o(lz),
        .empty_o(lz_empty)
    );

    logic [SUM_WIDTH-1:0] sum_norm;
    assign sum_norm = sum_c << lz;

    logic signed [EW-1:0] exp_adjust, final_rg_exp;
    always_comb begin
        if (lz_empty) exp_adjust = '0;
        else exp_adjust = 7'sd6 - $signed({2'b0, lz});
    end
    assign final_rg_exp = $signed(p3_max) + exp_adjust;

    logic [MANT_WIDTH_O+2:0] final_mant;
    logic sticky_bit;
    assign sticky_bit = |sum_norm[SUM_WIDTH-MANT_WIDTH_O-3:0];
    assign final_mant = {sum_norm[SUM_WIDTH-1:SUM_WIDTH-MANT_WIDTH_O-2], sticky_bit};

    // pipe4
    logic p4_sign;
    logic signed [EW-1:0] p4_rg_exp;
    logic [MANT_WIDTH_O+2:0] p4_mant;
    always_ff @(posedge clk) begin
        p4_sign   <= final_sign;
        p4_rg_exp <= final_rg_exp;
        p4_mant   <= final_mant;
    end

    // ================= stage 5: posit encode =================
    posit_encoder #(
        .n(n_o),
        .es(es_o),
        .EXP_WIDTH(EXP_WIDTH),
        .MANT_WIDTH(MANT_WIDTH_O+2)
    ) u_posit_encoder(
        .sign_i(p4_sign),
        .rg_exp_i(p4_rg_exp),
        .mant_norm_i(p4_mant),
        .result_o(result_o)
    );
endmodule
