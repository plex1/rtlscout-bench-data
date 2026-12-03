// Optimized weight-stationary systolic matmul tile (TPU MXU).
//
// Key optimizations vs. the reference:
//   * Accumulator widths are sized to the actual numeric range (sum of i+1
//     8x8 signed products needs only 16 + clog2(i+1) bits), not 32 bits.
//   * The per-row input skew registers and the per-PE horizontal activation
//     registers are merged into one shift chain per row (removes 8 dead regs).
//   * Row 0 needs no adder (psum_north is constant zero).

module tpu_pe #(parameter DW = 8, parameter WIN = 16, parameter WOUT = 16) (
    input                   clk,
    input                   rst,
    input                   ld,
    input                   en,
    input [DW-1:0]          w_north,
    input [DW-1:0]          a_west,
    input signed [511:0]    psum_north,   // only [WIN-1:0] used (sign-extended)
    output [DW-1:0]         w_south,
    output signed [WOUT-1:0] psum_south
);
    reg [DW-1:0] w;
    assign w_south = w;

    wire signed [WIN-1:0] pn = psum_north[WIN-1:0];
    wire signed [2*DW-1:0] prod = $signed(a_west) * $signed(w);

    reg signed [WOUT-1:0] ps;
    assign psum_south = ps;

    always @(posedge clk) begin
        if (rst) begin
            w  <= {DW{1'b0}};
            ps <= {WOUT{1'b0}};
        end else begin
            if (ld) w <= w_north;
            if (en) ps <= pn + prod;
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
    localparam LAT  = 2*N - 1;
    localparam WMAX = 2*DW + $clog2(N);

    wire ld = w_valid;
    wire en = ~w_valid;

    //########################################################################
    // Activation distribution: row i is a single shift chain of length i+N-1.
    // PE(i,j) taps position i+j-1 (or the live input for i=j=0), so PE(i,j)
    // sees A[t-i-j][i] at cycle t.
    //########################################################################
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

    //########################################################################
    // Weight load chain (top-down shift register, one per column)
    //########################################################################
    wire [DW-1:0] wv [0:N][0:N-1];
    generate
        for (j = 0; j < N; j = j + 1) begin : g_wtop
            assign wv[0][j] = w_data[j*DW +: DW];
        end
    endgenerate

    //########################################################################
    // Partial-sum chain. Row i accumulates i+1 products, so it needs only
    // 2*DW + clog2(i+1) bits.
    //########################################################################
    wire signed [WMAX-1:0] pv [0:N][0:N-1];
    generate
        for (j = 0; j < N; j = j + 1) begin : g_ptop
            assign pv[0][j] = {WMAX{1'b0}};
        end
        for (i = 0; i < N; i = i + 1) begin : g_prow
            localparam WO = 2*DW + $clog2(i+1);
            localparam WI = 2*DW + ((i == 0) ? 0 : $clog2(i));
            for (j = 0; j < N; j = j + 1) begin : g_pcol
                tpu_pe #(.DW(DW), .WIN(WI), .WOUT(WO)) u_pe (
                    .clk(clk), .rst(rst), .ld(ld), .en(en),
                    .w_north(wv[i][j]), .a_west(aw[i][j]),
                    .psum_north(pv[i][j]),
                    .w_south(wv[i+1][j]),
                    .psum_south(pv[i+1][j]));
            end
        end
    endgenerate

    //########################################################################
    // Output de-skew: column j is delayed N-1-j cycles (WMAX bits wide).
    //########################################################################
    generate
        for (j = 0; j < N; j = j + 1) begin : g_dsk
            localparam D = N - 1 - j;
            wire signed [WMAX-1:0] cb = pv[N][j];
            if (D == 0) begin : g_d0
                assign c_data[j*ACCW +: ACCW] = {{(ACCW-WMAX){cb[WMAX-1]}}, cb};
            end else begin : g_dn
                reg signed [WMAX-1:0] dr [0:D-1];
                integer p;
                always @(posedge clk) begin
                    if (rst) begin
                        for (p = 0; p < D; p = p + 1) dr[p] <= {WMAX{1'b0}};
                    end else if (en) begin
                        dr[0] <= cb;
                        for (p = 1; p < D; p = p + 1) dr[p] <= dr[p-1];
                    end
                end
                assign c_data[j*ACCW +: ACCW] =
                    {{(ACCW-WMAX){dr[D-1][WMAX-1]}}, dr[D-1]};
            end
        end
    endgenerate

    //########################################################################
    // Valid pipeline
    //########################################################################
    reg [LAT-1:0] vpipe;
    always @(posedge clk) begin
        if (rst) vpipe <= {LAT{1'b0}};
        else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
    end
    assign c_valid = vpipe[LAT-1];

endmodule
