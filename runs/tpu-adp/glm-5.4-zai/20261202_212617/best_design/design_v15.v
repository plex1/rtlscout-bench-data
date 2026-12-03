// Weight-stationary systolic matmul tile (TPU MXU).
//
// Radix-4 Booth MAC: the stationary weight is recoded into 4 digits
// d_i in {-2,-1,0,1,2} (sum d_i*4^i = w).  Each digit contributes ONE
// partial product (a, 2a, or its complement), so the per-PE Wallace tree
// sums only 4 partial products + the accumulator pair + a sparse correction
// vector (the +1 needed for complemented digits) -> 4 tree levels instead
// of 5, and 5 compressors instead of 8.
//
// The Booth control signals (select-a, select-2a, negate) are decoded ONCE
// per column at the top of the array and shift down with the weights, so no
// per-PE decode logic is needed.

module csa #(parameter W = 19) (
    input  [W-1:0] a,
    input  [W-1:0] b,
    input  [W-1:0] c,
    output [W-1:0] s,
    output [W-1:0] co      // carry vector, already shifted left by one
);
    wire [W-1:0] axb = a ^ b;
    wire [W-1:0] maj = (a & b) | (axb & c);
    assign s  = axb ^ c;
    assign co = maj << 1;
endmodule


// Booth digit decode: 3 weight bits -> {negate, sel_2a, sel_a}
module booth_dec (
    input  wire b2,   // w[2i+1]
    input  wire b1,   // w[2i]
    input  wire b0,   // w[2i-1]
    output wire ng,
    output wire s2,
    output wire sa
);
    assign ng = b2 & ~(b1 & b0);
    wire dbl = (b2 & ~b1 & ~b0) | (~b2 & b1 & b0);
    wire nz  = (b2 | b1 | b0) & ~(b2 & b1 & b0);
    assign s2 = nz & dbl;
    assign sa = nz & ~dbl;
endmodule


module tpu_pe #(parameter DW = 8, parameter W = 19) (
    input                 clk,
    input                 rst,
    input                 ld,
    input                 en,
    input [11:0]          ctrl_north,   // {ng[3:0], s2[3:0], sa[3:0]}
    input [DW-1:0]        a_west,
    input [W-1:0]         pn_s,
    input [W-2:0]         pn_c,
    output [11:0]         ctrl_south,
    output reg [W-1:0]    ps,
    output reg [W-2:0]    pc
);
    reg [11:0] ctrl;
    assign ctrl_south = ctrl;

    wire [3:0] sa = ctrl[3:0];
    wire [3:0] s2 = ctrl[7:4];
    wire [3:0] ng = ctrl[11:8];

    // 9-bit sign-extended activation and its double
    wire [8:0] av = {a_west[DW-1], a_west};
    wire [8:0] a2 = {av[7:0], 1'b0};

    // four Booth partial products (19 bits, sign extended, shifted by 2*i).
    // Each digit selects a, 2a or 0 and optionally complements; all four
    // digits share the two candidate vectors, so the selection is just
    // AND-OR-invert per bit.
    wire [W-1:0] pp [0:3];
    genvar i;
    generate
        for (i = 0; i < 4; i = i + 1) begin : g_pp
            wire [8:0] sel = ({9{sa[i]}} & av) | ({9{s2[i]}} & a2);
            wire [8:0] p9  = ng[i] ? ~sel : sel;
            assign pp[i] = ({{(W-9){p9[8]}}, p9}) << (2*i);
        end
    endgenerate

    // correction vector: +4^i for every negated digit
    wire [W-1:0] corr = {{(W-7){1'b0}}, ng[3], 1'b0, ng[2], 1'b0, ng[1], 1'b0, ng[0]};

    wire [W-1:0] b = {pn_c, 1'b0};

    // 7-operand tree (4 levels)
    wire [W-1:0] t1,u1c,t2,u2c,t3,u3c,t4,u4c,t5,u5c;
    csa #(W) u1 (.a(pp[0]), .b(pp[1]),  .c(pp[2]), .s(t1), .co(u1c));
    csa #(W) u2 (.a(pp[3]), .b(pn_s),   .c(b),     .s(t2), .co(u2c));
    csa #(W) u3 (.a(t1),    .b(u1c),    .c(t2),    .s(t3), .co(u3c));
    assign t4 = u2c ^ corr;                 // half adder (corr is sparse)
    assign u4c = (u2c & corr) << 1;
    csa #(W) u4 (.a(t3),    .b(u3c),    .c(t4),    .s(t5), .co(u5c));

    wire [W-1:0] s_n = t5 ^ u5c ^ u4c;
    wire [W-1:0] c_n = (t5 & u5c) | ((t5 ^ u5c) & u4c);

    always @(posedge clk) begin
        if (rst) begin
            ctrl <= 12'd0;
            ps   <= {W{1'b0}};
            pc   <= {(W-1){1'b0}};
        end else begin
            if (ld) ctrl <= ctrl_north;
            if (en) begin
                ps <= s_n;
                pc <= c_n[W-2:0];
            end
        end
    end
endmodule


module tpu #(parameter N = 8, parameter DW = 8, parameter ACCW = 32) (
    input                   clk,
    input                   rst,
    input                   w_valid,
    input [N*DW-1:0]        w_data,
    input                   a_valid,
    input [N*DW-1:0]        a_data,
    output                  c_valid,
    output [N*ACCW-1:0]     c_data
);
    localparam LAT = 2*N - 1;
    localparam W   = 2*DW + 3;   // 19

    wire ld = w_valid;
    wire en = ~w_valid;

    //----------------------------------------------------------------------
    // Activation distribution: row i is one shift chain of length i+N-1;
    // PE(i,j) taps position i+j-1, so it sees A[t-i-j][i] at cycle t.
    //----------------------------------------------------------------------
    wire [DW-1:0] aw [0:N-1][0:N-1];

    genvar i, j;
    generate
        for (i = 0; i < N; i = i + 1) begin : g_row
            localparam L = i + N - 1;
            wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
            reg [DW-1:0] sr [0:L-1];
            integer p;
            always @(posedge clk) begin
                if (rst) begin
                    for (p = 0; p < L; p = p + 1) sr[p] <= {DW{1'b0}};
                end else if (en) begin
                    sr[0] <= din;
                    for (p = 1; p < L; p = p + 1) sr[p] <= sr[p-1];
                end
            end
            assign aw[i][0] = (i == 0) ? din : sr[i-1];
            for (j = 1; j < N; j = j + 1) begin : g_tap
                assign aw[i][j] = sr[i+j-1];
            end
        end
    endgenerate

    //----------------------------------------------------------------------
    // Weight load chain: Booth controls are decoded once per column and
    // shift down the column with the weights.
    //----------------------------------------------------------------------
    wire [11:0] cv [0:N][0:N-1];
    generate
        for (j = 0; j < N; j = j + 1) begin : g_wtop
            wire [DW-1:0] w = w_data[j*DW +: DW];
            wire ng0, s20, sa0, ng1, s21, sa1, ng2, s22, sa2, ng3, s23, sa3;
            booth_dec d0 (.b2(w[1]), .b1(w[0]), .b0(1'b0), .ng(ng0), .s2(s20), .sa(sa0));
            booth_dec d1 (.b2(w[3]), .b1(w[2]), .b0(w[1]), .ng(ng1), .s2(s21), .sa(sa1));
            booth_dec d2 (.b2(w[5]), .b1(w[4]), .b0(w[3]), .ng(ng2), .s2(s22), .sa(sa2));
            booth_dec d3 (.b2(w[7]), .b1(w[6]), .b0(w[5]), .ng(ng3), .s2(s23), .sa(sa3));
            assign cv[0][j] = {ng3, ng2, ng1, ng0, s23, s22, s21, s20, sa3, sa2, sa1, sa0};
        end
    endgenerate

    //----------------------------------------------------------------------
    // Partial-sum chain (carry-save)
    //----------------------------------------------------------------------
    wire [W-1:0] ps_v [0:N][0:N-1];
    wire [W-2:0] pc_v [0:N][0:N-1];
    generate
        for (j = 0; j < N; j = j + 1) begin : g_ptop
            assign ps_v[0][j] = {W{1'b0}};
            assign pc_v[0][j] = {(W-1){1'b0}};
        end
        for (i = 0; i < N; i = i + 1) begin : g_prow
            for (j = 0; j < N; j = j + 1) begin : g_pcol
                tpu_pe #(.DW(DW), .W(W)) u_pe (
                    .clk(clk), .rst(rst), .ld(ld), .en(en),
                    .ctrl_north(cv[i][j]), .a_west(aw[i][j]),
                    .pn_s(ps_v[i][j]), .pn_c(pc_v[i][j]),
                    .ctrl_south(cv[i+1][j]),
                    .ps(ps_v[i+1][j]), .pc(pc_v[i+1][j]));
            end
        end
    endgenerate

    //----------------------------------------------------------------------
    // Final carry-propagate adder (one per column) + output de-skew
    //----------------------------------------------------------------------
    generate
        for (j = 0; j < N; j = j + 1) begin : g_dsk
            localparam D = N - 1 - j;
            wire [W-1:0] cb = ps_v[N][j] + {pc_v[N][j], 1'b0};
            if (D == 0) begin : g_d0
                assign c_data[j*ACCW +: ACCW] = {{(ACCW-W){cb[W-1]}}, cb};
            end else begin : g_dn
                reg [W-1:0] dr [0:D-1];
                integer p;
                always @(posedge clk) begin
                    if (rst) begin
                        for (p = 0; p < D; p = p + 1) dr[p] <= {W{1'b0}};
                    end else if (en) begin
                        dr[0] <= cb;
                        for (p = 1; p < D; p = p + 1) dr[p] <= dr[p-1];
                    end
                end
                assign c_data[j*ACCW +: ACCW] =
                    {{(ACCW-W){dr[D-1][W-1]}}, dr[D-1]};
            end
        end
    endgenerate

    //----------------------------------------------------------------------
    // Valid pipeline
    //----------------------------------------------------------------------
    reg [LAT-1:0] vpipe;
    always @(posedge clk) begin
        if (rst) vpipe <= {LAT{1'b0}};
        else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
    end
    assign c_valid = vpipe[LAT-1];

endmodule
