// Weight-stationary systolic matmul tile (TPU MXU).
// Fully carry-save MAC (as in v4) plus per-row accumulator widths: row i
// accumulates i+1 products, so its sum/carry vectors only need
// 2*DW + 1 + clog2(i+1) bits (sum bound) with the carry-save pair kept
// consistent bit-for-bit from row to row.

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


module tpu_pe #(parameter DW = 8, parameter WI = 19, parameter WO = 19) (
    input                    clk,
    input                    rst,
    input                    ld,
    input                    en,
    input [DW-1:0]           w_north,
    input [DW-1:0]           a_west,
    input [WI-1:0]           pn_s,
    input [WI-2:0]           pn_c,
    output [DW-1:0]          w_south,
    output reg [WO-1:0]      ps,
    output reg [WO-2:0]      pc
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

    // partial products extended to the wider of input/output width
    localparam WW = (WI > WO) ? WI : WO;
    wire [WW-1:0] p [0:DW-1];
    generate
        for (k = 0; k < DW; k = k + 1) begin : g_p
            if (k == DW-1) begin : g_pm
                assign p[k] = {{(WW-DW-k){~m[k][DW-1]}}, ~m[k], {k{1'b0}}};
            end else if (k == 0) begin : g_p0
                assign p[k] = {{(WW-DW){m[k][DW-1]}}, m[k]};
            end else begin : g_pk
                assign p[k] = {{(WW-2*DW-k+DW){m[k][DW-1]}}, m[k], {k{1'b0}}};
            end
        end
    endgenerate

    localparam [WW-1:0] KONST = {{(WW-DW-1){1'b0}}, 1'b1, {(DW-1){1'b0}}};
    wire [WW-1:0] b = {{(WW-WI){pn_c[WI-2]}}, pn_c, 1'b0};
    wire [WW-1:0] a_s = {{(WW-WI){pn_s[WI-1]}}, pn_s};

    wire [WW-1:0] sA,cA,sB,cB,sC,cC,sD,cD,sE,cE,sF,cF,sG,cG,sH,cH;

    csa #(WW) uA (.a(p[0]),  .b(p[1]),  .c(p[2]),  .s(sA), .co(cA));
    csa #(WW) uB (.a(p[3]),  .b(p[4]),  .c(p[5]),  .s(sB), .co(cB));
    csa #(WW) uC (.a(p[6]),  .b(p[7]),  .c(KONST), .s(sC), .co(cC));
    csa #(WW) uD (.a(sA),    .b(cA),    .c(sB),    .s(sD), .co(cD));
    csa #(WW) uE (.a(cB),    .b(sC),    .c(cC),    .s(sE), .co(cE));
    csa #(WW) uF (.a(sD),    .b(cD),    .c(sE),    .s(sF), .co(cF));
    csa #(WW) uG (.a(cE),    .b(a_s),   .c(b),     .s(sG), .co(cG));
    csa #(WW) uH (.a(sF),    .b(cF),    .c(sG),    .s(sH), .co(cH));

    wire [WW-1:0] s_n = sH ^ cH ^ cG;
    wire [WW-1:0] c_n = (sH & cH) | ((sH ^ cH) & cG);

    always @(posedge clk) begin
        if (rst) begin
            wreg <= {DW{1'b0}};
            ps   <= {WO{1'b0}};
            pc   <= {(WO-1){1'b0}};
        end else begin
            if (ld) wreg <= w_north;
            if (en) begin
                ps <= s_n[WO-1:0];
                pc <= c_n[WO-2:0];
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
    // exact width needed to hold the redundant pair after row i
    // row i accumulates i+1 products; value bound |v| <= (i+1)*2^14
    localparam W = 2*DW + 3;   // 19 for the bottom row

    wire ld = w_valid;
    wire en = ~w_valid;

    //----------------------------------------------------------------------
    // Activation distribution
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
    // Partial-sum chain (carry-save), width grows with row index
    //----------------------------------------------------------------------
    // width after row i (i = 0..N-1): 16 + clog2(i+1) + 2 slack bits
    function [31:0] widthis(input integer r);
        widthis = (r == 0) ? 2*DW + 2 : 2*DW + 2 + $clog2(r+1);
    endfunction
    // WI(i) = width after row i-1 (or minimal for i=0), WI is used as the
    // accumulator input width of row i.

    wire [W-1:0] ps_v [0:N][0:N-1];
    wire [W-2:0] pc_v [0:N][0:N-1];
    generate
        for (j = 0; j < N; j = j + 1) begin : g_ptop
            assign ps_v[0][j] = {W{1'b0}};
            assign pc_v[0][j] = {(W-1){1'b0}};
        end
        for (i = 0; i < N; i = i + 1) begin : g_prow
            localparam WI = 2*DW + 2 + ((i == 0) ? 0 : $clog2(i+1));
            localparam WO = 2*DW + 2 + $clog2(i+1);
            for (j = 0; j < N; j = j + 1) begin : g_pcol
                tpu_pe #(.DW(DW), .WI(WI), .WO(WO)) u_pe (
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
