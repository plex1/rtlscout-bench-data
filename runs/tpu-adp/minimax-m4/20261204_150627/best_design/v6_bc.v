// V6: broadcast architecture, flat vectors.
// Each PE holds G weights of one column (rows p*G .. p*G+G-1) and computes
//   ps_p = ps_{p-1} + sum_{r<G} A[m][p*G+r] * B[p*G+r][j]
// All 8 columns see the same activation group at the same time (broadcast), so
// no east-flow chain and no output de-skew registers are needed: the latency is
// spent on the activation delay lines.  Because the psum chain adds one register
// stage per group, group p needs its activation delayed by L_p = 13+S-p cycles
// (S = 8/G groups) so that all products of one A row line up.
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
  localparam GW = G * 8;

  wire en = ~w_valid;

  // ---------------- weight storage: stage i holds row i of B ----------------
  reg [511:0] wr;
  integer kw;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (kw = 1; kw < 8; kw = kw + 1) wr[kw*64 +: 64] <= wr[(kw-1)*64 +: 64];
  end

  wire [63:0] ain = a_valid ? a_data : 64'd0;

  wire [S*N*19-1:0] ps;   // partial sum leaving group p, column j

  genvar p, j, r;
  generate
    for (p = 0; p < S; p = p + 1) begin : g_grp
      localparam PW = 16 + $clog2(G*(p+1));
      localparam LP = 13 + S - p;

      reg [GW*LP-1:0] ac;
      integer ka;
      always @(posedge clk) if (en) begin
        ac[0 +: GW] <= ain[p*GW +: GW];
        for (ka = 1; ka < LP; ka = ka + 1)
          ac[ka*GW +: GW] <= ac[(ka-1)*GW +: GW];
      end
      wire [GW-1:0] atap = ac[(LP-1)*GW +: GW];

      for (j = 0; j < N; j = j + 1) begin : g_col
        wire [15:0] pr [0:G-1];
        for (r = 0; r < G; r = r + 1) begin : g_pr
          assign pr[r] = $signed(atap[r*8 +: 8]) *
                         $signed(wr[((p*G+r)*64 + j*8) +: 8]);
        end

        // ---- balanced adder tree over the G products ----
        wire [18:0] tsum;
        if (G == 8) begin : g_t8
          wire [16:0] s0 = {pr[0][15],pr[0]} + {pr[1][15],pr[1]};
          wire [16:0] s1 = {pr[2][15],pr[2]} + {pr[3][15],pr[3]};
          wire [16:0] s2 = {pr[4][15],pr[4]} + {pr[5][15],pr[5]};
          wire [16:0] s3 = {pr[6][15],pr[6]} + {pr[7][15],pr[7]};
          wire [17:0] b0 = {s0[16],s0} + {s1[16],s1};
          wire [17:0] b1 = {s2[16],s2} + {s3[16],s3};
          wire [18:0] c0 = {b0[17],b0} + {b1[17],b1};
          assign tsum = c0;
        end else if (G == 4) begin : g_t4
          wire [16:0] s0 = {pr[0][15],pr[0]} + {pr[1][15],pr[1]};
          wire [16:0] s1 = {pr[2][15],pr[2]} + {pr[3][15],pr[3]};
          wire [17:0] c0 = {s0[16],s0} + {s1[16],s1};
          assign tsum = {c0[17],c0};
        end else begin : g_t2
          wire [16:0] s0 = {pr[0][15],pr[0]} + {pr[1][15],pr[1]};
          assign tsum = {{2{s0[16]}},s0};
        end

        // ---- accumulate with the partial sum from the group above ----
        wire [PW-1:0] acc;
        if (p == 0) begin : g_z
          assign acc = tsum[PW-1:0];
        end else begin : g_pv
          assign acc = ps[((p-1)*N+j)*19 +: PW] + tsum[PW-1:0];
        end

        reg [PW-1:0] psr;
        always @(posedge clk) if (en) psr <= acc;
        assign ps[(p*N+j)*19 +: 19] = {{(19-PW){psr[PW-1]}}, psr};
      end
    end

    for (j = 0; j < N; j = j + 1) begin : g_out
      assign c_data[j*32 +: 32] =
          {{13{ps[((S-1)*N+j)*19+18]}}, ps[((S-1)*N+j)*19 +: 19]};
    end
  endgenerate

  reg [14:0] vp;
  always @(posedge clk) begin
    if (rst) vp <= 15'd0;
    else if (en) vp <= {vp[13:0], a_valid};
  end
  assign c_valid = vp[14];

endmodule
