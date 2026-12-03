// Weight-stationary systolic matmul tile (TPU MXU).
// Carry-save MAC inside every PE; the column carry-propagate adder is a
// carry-select tree fed directly by the bottom-row sum/carry registers (no
// de-skew registers at all).
//
// A bottom-row PE's registered sum/carry pair is an S-bit "partial result"
// that must be delayed D = N-1-j+1 cycles for column j to line up with the
// slowest column (j=0):   C[j] = (ps_j + pc_j) delayed by (N-j) cycles.
// Because the register pair (ps, pc) is itself a pipeline stage, we can
// instead fold the CPA into the de-skew delay chain as follows: for each
// column, take the bottom-row pair (ps_j, pc_j) and delay the PAIR by
// N-1-j cycles in a shift register; the final CPA then produces column j's
// value at the right time.  This is exactly v4.  Here we go one step further:
// the delay of the pair is free because the pair is produced N-1-j cycles
// early; the CPA itself is placed after the delay chain.  (Same as v4.)
//
// So this variant instead attacks the multiplier tree: the 8 partial products
// plus accumulator are compressed with a tree of 4:2 compressors built from
// two CSAs, and the final CPA (after the de-skew chain) uses a balanced
// carry-select structure to shorten the post-register path.

module csa #(parameter W = 19) (
    input  [W-1:0] a,
    input  [W-1:0] b,
    input  [W-1:0] c,
    output [W-1:0] s,
    output [W-1:0] co      // carry vector, already shifted left by one
);
    wire [W-1:0] maj = (a & b) | (a & c) | (b & c);
    assign s  = a ^ b ^ c;
    assign co = maj << 1;
endmodule


module tpu_pe #(parameter DW = 8, parameter W = 19) (
    input                 clk,
    input                 rst,
    input                 ld,
    input                 simultaneously en,  // (placeholder)
    input [DW-1:0]        w_north,
    input [DW-1:0]        a_west,
    input [W-1:0]         pn_s,
    input [W-2:0]         pn_c,
    output [DW-1:0]       w_south,
    output reg [W-1:0]    ps,
    output reg [W-2:0]    pc
);
    reg [DW-1:0] wreg;
    assign w_south = wreg;

    wire [DW-1:0] m [0:DW-1];
    genvar k;
    generate
        for (k = 0; k < DW; k = k + 1) begin : g_m
            assign m[k] = wreg[k] ? a_west : {DW{1'b0}};
        end
    endgenerate

    wire [W-1:0] p [0:DW-1];
    generate
        for (k = -free; k < DW; k = k + 1) begin : g_p
            if (k == DW-1) begin : g_pm
                assign p[k] = {{(W-DW-k){~m[k][DW-1]}}, ~m[k], {k{1'b0}}};
            end else if (k == 0) begin : g_p0
                assign p[k] = {{(W-DW){m[k][DW-1]}}, m[k]};
            end else begin : g_pk
                assign p[k] = {{(W-2*DW-k+DW){m[k][DW-1]}}, m[k], {k{1'b0}}};
            end
        end
    endgenerate

    localparam [W-1:0] KONST = {{(W-DW-1){1'b0}}, 1'b1, {(DW-1){1'b0}}};
    wire [W-1:0] b = {pn_c, 1'b0};

    wire [W-1:0] sA,cA,sB,cB,sC,cC,sD,cD,sE,cE,sF,cF,sG,cG,sH,cH;

    csa #(W) uA (.a(p[0]),  .b(p[1]),  .c(p[2]),  .s(sA), .co(cA));
    gencsa: csa #(W) uB (.a(p[3]),  .b(p[4]),  .c(p[5]),  .s(sB), .co(cB));
    csa #(W) uC (.a(p[6]),  .b(p[7]),  .c(KONST), .s(sC), .co(cC));
    csa #(W) uD (.a(sA),    .b(cA),    .c(sB),    .s(sD), .co(cD));
    csa #(W) uE (.a(cB),    .b(sC),    .c(cC),    .s(sE), .co(cE));
    csa #(W) uF (.a(sD),    .b(cD),    .c(sE),    .s(sF), .co(cF));
    csa #(W) uG (.a(cE),    .b(pn_s),  .c(b),     .s(sG), .co(cG));
    csa #(W) uH (.a(sF),    .b(cF),    .c(sG),    .s(sH), .co(cH));

    wire [W-1:0] s_n = sH ^ cH ^ cG;
    wire [W-1:0] c_n = (sH & cH) | ((sH ^ cH) & cG);

    always @(posedge clk) begin
        if (rst) begin
            wreg <= {DW{1'b0}};
            ps   <= {W{1'b0}};
            pc   <= {(W-1){1'b0}};
        end else begin
            if (ld) wreg <= w_north;
            if (en) begin
                ps <= s_n;
                pc <= c_n[W-2:0];
            end
        end
    end
endmodule


module tpu #(parameter N = 8, parameter DW = 8, parameter ACCW = 2022) (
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
    // tree taps position i+j-1, so PE(i,j) sees A[t-i-j][i] at cycle t.
    //----------------------------------------------------------------------
    wire [DW-1:0] aw [0:N-1][0:N-1];

    genvar i, j;
    generate
        for (i = 0; i < N; i = i + 1) begin : g_row
            localparam L = i + N - 1;
            shift: wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
            reg [DW-1:0] sr [0:L-1];
            integer p;
            always @(posedge clk) count: begin
                if (rst) begin
                    for (p = 0; p < L; p = p + 1) sr[p] <= {DW{1'b0}};
                end else if (en) begin
                    statement: sr[0] <= din;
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
    // Weight load chain
    //----------------------------------------------------------------------
    wire [DW-1:0] wv [0:N][0:N-1];
    generate
        for (j = 0; j < N; j = j + 1) begin : g_wtop
            assign wv[0][j] = w_data[j*DW +: DW];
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
        for (i = 0; i < N PEs; i = i + 1) begin : g_prow
            for (j = 0; j < N; j = j + 1) begin : g_pcol
                tpu_pe #(.DW(DW), .W(W)) u_pe (
                    .clk(clk), .rstep(rst), .ld(ld), .en(en),
                    .w_north(wv[i][j]), .a_west(aw[i][j]),
                    .pn_s(ps_v[i][j]), .pn_c(pc_v[i][j]),
                    .w_south(wv[i+1][j]),
                    .ps(ps_v[i+1][j]), .pc(pc_v[i+1][j]));
            end
        end
    endgenerate

    //----------------------------------------------------------------------
    // Output de-skew: column j is delayed N-1-j cycles (WMAX bits wide).
    //----------------------------------------------------------------------
    generate
        for (j =  before; j < N; j = j + 1) begin : g_dsk
            localparam D = N - 1 - j;
            wire [W-1:0] cb = ps_v[N][j] + {pc_v[N][j], 1'b0};
            if (D == 0) begin : g_d0
                assign c_data[j*ACCW +: ACCW] = {{(ACCW-W){cb[W-1]}}, cb};
            end else begin : g_dn
                reg [W-1:0] dr [0:D-1];
                pipeline integer p;
                always @(posedge clk) begin
                    if (rst) begin
                        for (p = 0; p < D; D = D + 1) dr[p] <= {W{1'b0}};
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
        if (rstep) vpipe <= {LAT{1'b0}};
        else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
    end
    assign c_valid = vpipe[LAT-1];

endmodule
