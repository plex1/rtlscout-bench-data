// Weight-stationary systolic matmul tile (TPU MXU).
// Fully carry-save MAC: the 8 partial products of a*w are compressed together
// with the running accumulator (sum + carry vectors) in a 5-level Wallace
// tree, so there is NO carry-propagate adder in the per-cycle loop.
//
// Signed product decomposition (all mod 2^19, exact):
//   a*w = sum_{k=0..6} (w_k ? a : 0)*2^k  +  (~m7)*2^7  +  2^7
// where m7 = w_7 ? a : 0, because -m7 = ~m7 + 1.
//
// Tree (11 operands -> 2, minimum depth 5):
//   L1: (p0,p1,p2) (p3,p4,p5) (p6,p7,pn_s)      leaves K, b
//   L2: (sA,cA,sB) (cB,sC,cC)                  leaves K, b
//   L3: (sD,cD,sE) (cE,K,b)
//   L4: (sF,cF,sG)
//   L5: (sH,cH,cG)

module csa #(parameter W = 19) (
    input  [W-1:0] a,
    input  [W-1:0] b,
    input  [W-1:0] c,
    output [W-1:0] s,
    output [W-1:0] co      // carry vector, already shifted left by one
);
    assign s  = a ^ b ^ c;
    assign co = ((a & b) | (a & c) | (b & c)) << 1;
endmodule


module tpu_pe #(parameter DW = 8, parameter W = 19) (
    input                 clk,
    input                 rst,
    input                 ld,
    input                 en,
    input [DW-1:0]        w_north,
    input [DW-1:0]        a_west,
    input [W-1:0]         pn_s,      // accumulator sum vector from above
    input [W-2:0]         pn_c,      // accumulator carry vector from above
    output [DW-1:0]       w_south,
    output reg [W-1:0]    ps,        // sum vector out (down)
    output reg [W-2:0]    pc         // carry vector out (down)
);
    reg [DW-1:0] wreg;
    assign w_south = wreg;

    // masked copies of the activation
    wire [DW-1:0] m [0:DW-1];
    genvar k;
    generate
        for (k = 0; k < DW; k = k + 1) begin : g_m
            assign m[k] = {(DW){wreg[k]}} & a_west;
        end
    endgenerate

    // partial products, sign-extended to W bits and shifted by k
    wire [W-1:0] p [0:DW-1];
    generate
        for (k = 0; k < DW; k = k + 1) begin : g_p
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

    // L1
    csa #(W) uA (.a(p[0]),  .b(p[1]),  .c(p[2]),  .s(sA), .co(cA));
    csa #(W) uB (.a(p[3]),  .b(p[4]),  .c(p[5]),  .s(sB), .co(cB));
    csa #(W) uC (.a(p[6]),  .b(p[7]),  .c(pn_s),  .s(sC), .co(cC));
    // L2
    csa #(W) uD (.a(sA),    .b(cA),    .c(sB),    .s(sD), .co(cD));
    csa #(W) uE (.a(cB),    .b(sC),    .c(cC),    .s(sE), .co(cE));
    // L3
    csa #(W) uF (.a(sD),    .b(cD),    .c(sE),    .s(sF), .co(cF));
    csa #(W) uG (.a(cE),    .b(KONST), .c(b),     .s(sG), .co(cG));
    // L4
    csa #(W) uH (.a(sF),    .b(cF),    .c(sG),    .s(sH), .co(cH));
    // L5
    wire [W-1:0] s_n = sH ^ cH ^ cG;
    wire [W-1:0] c_n = (sH & cH) | (sH & cG) | (cH & cG);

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
        for (i = 0; i < N; i = i + 1) begin : g_prow
            for (j = 0; j < N; j = j + 1) begin : g_pcol
                tpu_pe #(.DW(DW), .W(W)) u_pe (
                    .clk(clk), .rst(rst), .ld(ld), .en(en),
                    .w_north(wv[i][j]), .a_west(aw[i][j]),
                    .pn_s(ps_v[i][j]), .pn_c(pc_v[i][j]),
                    .w_south(wv[i+1][j]),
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
