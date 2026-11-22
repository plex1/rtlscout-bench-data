// Cycle-accurate tpu rewrite.
// - Booth multiples (+/-w, +/-2w) precomputed at weight-load time.
// - One-hot Booth selects decoded once per row and carried in the skew
//   pipeline; per-PE product = AND-OR mux + balanced add tree. No
//   per-cycle negation, no correction terms.
// - Exact-width partial sums and 19-bit output de-skew.
module tpu
  #(parameter N = 8, DW = 8, ACCW = 32)
   (
    input               clk,
    input               rst,
    input               w_valid,
    input [N*DW-1:0]    w_data,
    input               a_valid,
    input [N*DW-1:0]    a_data,
    output              c_valid,
    output [N*ACCW-1:0] c_data
    );

   localparam LAT = 2*N - 1;
   localparam NB  = DW/2;      // 4 Booth groups
   localparam W   = DW + 2;    // 10-bit multiples
   localparam TW  = 19;
   wire en = ~w_valid;

   function integer accw(input integer r);
      integer maxmag;
      begin
         maxmag = (r+1) * (1 << (2*DW-2));
         accw = 2*DW;
         while ((1 << (accw-1)) - 1 < maxmag) accw = accw + 1;
      end
   endfunction

   // ------------------------------------------------------------------
   // Weight multiples: per-column shift chains, computed at load.
   // ------------------------------------------------------------------
   reg signed [W-1:0] p1 [0:N-1][0:N-1];
   reg signed [W-1:0] p2 [0:N-1][0:N-1];
   reg signed [W-1:0] n1 [0:N-1][0:N-1];
   reg signed [W-1:0] n2 [0:N-1][0:N-1];
   integer wi, wj;
   wire signed [W-1:0] ld_p1 [0:N-1];
   wire signed [W-1:0] ld_p2 [0:N-1];
   genvar k;
   generate
      for (k = 0; k < N; k = k + 1) begin : g_ld
         assign ld_p1[k] = {{(W-DW){w_data[k*DW+DW-1]}}, w_data[k*DW +: DW]};
         assign ld_p2[k] = ld_p1[k] <<< 1;
      end
   endgenerate
   always @(posedge clk) begin
      if (rst) begin
         for (wi = 0; wi < N; wi = wi + 1)
           for (wj = 0; wj < N; wj = wj + 1) begin
              p1[wi][wj] <= {W{1'b0}};
              p2[wi][wj] <= {W{1'b0}};
              n1[wi][wj] <= {W{1'b0}};
              n2[wi][wj] <= {W{1'b0}};
           end
      end
      else if (w_valid) begin
         for (wj = 0; wj < N; wj = wj + 1) begin
            p1[0][wj] <= ld_p1[wj];
            p2[0][wj] <= ld_p2[wj];
            n1[0][wj] <= -ld_p1[wj];
            n2[0][wj] <= -ld_p2[wj];
            for (wi = 1; wi < N; wi = wi + 1) begin
               p1[wi][wj] <= p1[wi-1][wj];
               p2[wi][wj] <= p2[wi-1][wj];
               n1[wi][wj] <= n1[wi-1][wj];
               n2[wi][wj] <= n2[wi-1][wj];
            end
         end
      end
   end

   // ------------------------------------------------------------------
   // Booth select decode (one-hot), combinational per row input.
   // ctl[4*g +: 4] = {sp1, sp2, sn1, sn2} for group g.
   // ------------------------------------------------------------------
   wire [DW-1:0] din [0:N-1];
   wire [4*NB-1:0] dec [0:N-1];
   genvar i, j, g;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_dec
         assign din[i] = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         for (g = 0; g < NB; g = g + 1) begin : g_grp
            wire a2 = din[i][2*g+1];
            wire a1 = din[i][2*g];
            wire a0 = (g == 0) ? 1'b0 : din[i][2*g-1];
            wire x  = a1 ^ a0;
            assign dec[i][4*g+0] = ~a2 & x;        // sp1
            assign dec[i][4*g+1] = ~a2 & a1 & a0;  // sp2
            assign dec[i][4*g+2] = a2 & x;         // sn1
            assign dec[i][4*g+3] = a2 & ~a1 & ~a0; // sn2
         end
      end
   endgenerate

   // skew pipeline carries the one-hot controls
   reg [4*NB-1:0] ctl [0:N-1][1:2*N-2];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         integer t;
         always @(posedge clk) begin
            if (rst) begin
               for (t = 1; t <= 2*N-2; t = t + 1) ctl[i][t] <= {4*NB{1'b0}};
            end
            else if (en) begin
               ctl[i][1] <= dec[i];
               for (t = 2; t <= 2*N-2; t = t + 1) ctl[i][t] <= ctl[i][t-1];
            end
         end
      end
   endgenerate

   // ------------------------------------------------------------------
   // Products + vertical accumulation.
   // ------------------------------------------------------------------
   wire [4*NB-1:0] cvec [0:N-1][0:N-1];
   wire signed [TW-1:0] pv [0:N-1][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam AW = accw(i);
         reg signed [AW-1:0] pr [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_col
            assign cvec[i][j] = (i+j == 0) ? dec[0] : ctl[i][i+j];

            wire signed [W-1:0] ppw [0:NB-1];
            for (g = 0; g < NB; g = g + 1) begin : g_mux
               wire [W-1:0] t1 = {W{cvec[i][j][4*g+0]}} & p1[i][j];
               wire [W-1:0] t2 = {W{cvec[i][j][4*g+1]}} & p2[i][j];
               wire [W-1:0] t3 = {W{cvec[i][j][4*g+2]}} & n1[i][j];
               wire [W-1:0] t4 = {W{cvec[i][j][4*g+3]}} & n2[i][j];
               assign ppw[g] = (t1 | t2) | (t3 | t4);
            end

            wire signed [9:0]  pp0 = ppw[0];
            wire signed [11:0] pp1 = ppw[1] <<< 2;
            wire signed [13:0] pp2 = ppw[2] <<< 4;
            wire signed [15:0] pp3 = ppw[3] <<< 6;
            wire signed [11:0] s01 = pp0 + pp1;
            wire signed [15:0] s23 = pp2 + pp3;
            wire signed [15:0] prodv = s01 + s23;

            assign pv[i][j] = pr[j];
            always @(posedge clk) begin
               if (rst) pr[j] <= {AW{1'b0}};
               else if (en) begin
                  if (i == 0) pr[j] <= prodv;
                  else        pr[j] <= pv[i-1][j] + prodv;
               end
            end
         end
      end
   endgenerate

   // ------------------------------------------------------------------
   // Output de-skew (19-bit values).
   // ------------------------------------------------------------------
   reg signed [TW-1:0] dr [0:N-1][1:N-1];
   integer dj, dt;
   always @(posedge clk) begin
      if (rst) begin
         for (dj = 0; dj < N; dj = dj + 1)
           for (dt = 1; dt <= N-1; dt = dt + 1)
             dr[dj][dt] <= {TW{1'b0}};
      end
      else if (en) begin
         for (dj = 0; dj < N; dj = dj + 1) begin
            dr[dj][1] <= pv[N-1][dj];
            for (dt = 2; dt <= N-1; dt = dt + 1)
              dr[dj][dt] <= dr[dj][dt-1];
         end
      end
   end
   wire signed [TW-1:0] csel [0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         assign csel[j] = (j == N-1) ? pv[N-1][j] : dr[j][N-1-j];
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-TW){csel[j][TW-1]}}, csel[j]};
      end
   endgenerate

   // valid pipeline
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
