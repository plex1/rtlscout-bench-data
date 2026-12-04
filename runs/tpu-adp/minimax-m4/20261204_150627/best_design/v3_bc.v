// V3: broadcast architecture.
// Each PE holds G weights of one column (rows p*G .. p*G+G-1) and computes
//   psum = psum_from_above + sum_{r<G} A[m][p*G+r] * B[p*G+r][j]
// All 8 columns see the same activation group at the same time (broadcast),
// so no east-flow chain and no output de-skew registers are needed: the extra
// latency is spent on the (narrow) activation delay lines.
//   chain stages S = 8/G, extra activation delay E = 15 - S
module tpu #(parameter G = 4) (
  input clk,
  input rst,
  input w_valid,
  input [63:0] w_data,
  input a_valid,
  input [63:0] a_data,
  output c_valid,
  output [255:0] c_data
);
  localparam N  = 8;
  localparam S  = N / G;
  localparam E  = 15 - S;
  localparam GW = G * 8;
  localparam PWMAX = 19;

  wire en = ~w_valid;

  // ---------------- weight storage: stage i holds row i of B ----------------
  reg [511:0] wr;
  integer kw;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (kw = 1; kw < 8; kw = kw + 1) wr[kw*64 +: 64] <= wr[(kw-1)*64 +: 64];
  end

  wire [63:0] ain = a_valid ? a_data : 64'd0;

  wire [PWMAX-1:0] ps [0:S-1][0:N-1];

  genvar p, j, r;
  generate
    for (p = 0; p < S; p = p + 1) begin : g_grp
      localparam L  = p + E;
      localparam PW = 16 + $clog2(G*(p+1));

      reg [GW-1:0] ac [0:L-1];
      integer ka;
      always @(posedge clk) if (en) begin
        ac[0] <= ain[p*GW +: GW];
        for (ka = 1; ka < L; ka = ka + 1) ac[ka] <= ac[ka-1];
      end
      wire [GW-1:0] atap = ac[L-1];

      for (j = 0; j < N; j = j + 1) begin : g_col
        wire [15:0] pr [0:G-1];
        for (r = 0; r < G; r = r + 1) begin : g_pr
          assign pr[r] = $signed(atap[r*8 +: 8]) *
                         $signed(wr[((p*G+r)*64 + j*8) +: 8]);
        end

        wire [PW-1:0] prev;
        if (p == 0) begin : g_z
          assign prev = {PW{1'b0}};
        end else begin : g_pv
          assign prev = ps[p-1][j][PW-1:0];
        end

        reg [PW-1:0] acc;
        integer q;
        always @* begin
          acc = prev;
          for (q = 0; q < G; q = q + 1)
            acc = acc + {{(PW-16){pr[q][15]}}, pr[q]};
        end

        reg [PW-1:0] psr;
        always @(posedge clk) if (en) psr <= acc;
        assign ps[p][j] = {{(PWMAX-PW){psr[PW-1]}}, psr};
      end
    end

    for (j = 0; j < N; j = j + 1) begin : g_out
      assign c_data[j*32 +: 32] = {{13{ps[S-1][j][18]}}, ps[S-1][j]};
    end
  endgenerate

  reg [14:0] vp;
  always @(posedge clk) begin
    if (rst) vp <= 15'd0;
    else if (en) vp <= {vp[13:0], a_valid};
  end
  assign c_valid = vp[14];

endmodule
