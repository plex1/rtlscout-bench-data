// Cycle-accurate rewrite of the logikbench tpu (8x8 weight-stationary MXU).
// Radix-4 Booth products with load-time precomputed weight multiples;
// sign-magnitude Booth terms (correction bit folded into term LSB).
// Explicit per-term bit widths to avoid any truncation of shifted terms.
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
   localparam NB  = DW/2;
   localparam W   = DW + 2;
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

   // weight storage + precomputed Booth multiples (load-time only)
   reg signed [DW-1:0] w  [0:N-1][0:N-1];
   reg signed [W-1:0]  m1 [0:N-1][0:N-1];
   reg signed [W-1:0]  m2 [0:N-1][0:N-1];
   integer wi, wj;
   always @(posedge clk) begin
      if (rst) begin
         for (wi = 0; wi < N; wi = wi + 1)
           for (wj = 0; wj < N; wj = wj + 1) begin
              w[wi][wj]  <= {DW{1'b0}};
              m1[wi][wj] <= {W{1'b0}};
              m2[wi][wj] <= {W{1'b0}};
           end
      end
      else if (w_valid) begin
         for (wj = 0; wj < N; wj = wj + 1) begin
            w[0][wj]  <= w_data[wj*DW +: DW];
            m1[0][wj] <= {{(W-DW){w_data[wj*DW+DW-1]}}, w_data[wj*DW +: DW]};
            m2[0][wj] <= {{(W-DW-1){w_data[wj*DW+DW-1]}},
                          w_data[wj*DW +: DW], 1'b0};
            for (wi = 1; wi < N; wi = wi + 1) begin
               w[wi][wj]  <= w[wi-1][wj];
               m1[wi][wj] <= m1[wi-1][wj];
               m2[wi][wj] <= m2[wi-1][wj];
            end
         end
      end
   end

   // activation skew
   wire [DW-1:0] din [0:N-1];
   reg  [DW-1:0] ask [0:N-1][1:2*N-2];
   genvar i, j, g;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         assign din[i] = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         integer t;
         always @(posedge clk) begin
            if (rst) begin
               for (t = 1; t <= 2*N-2; t = t + 1) ask[i][t] <= {DW{1'b0}};
            end
            else if (en) begin
               ask[i][1] <= din[i];
               for (t = 2; t <= 2*N-2; t = t + 1) ask[i][t] <= ask[i][t-1];
            end
         end
      end
   endgenerate

   // Booth products + vertical accumulation
   wire [DW-1:0] aop [0:N-1][0:N-1];
   wire [DW:0]   ae  [0:N-1][0:N-1];
   wire signed [TW-1:0] pv [0:N-1][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam AW = accw(i);
         reg signed [AW-1:0] pr [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_col
            assign aop[i][j] = (i+j == 0) ? din[0] : ask[i][i+j];
            assign ae[i][j]  = {aop[i][j], 1'b0};

            wire [W:0]    core [0:NB-1];
            wire [16:0]   t0, t1, t2, t3;
            for (g = 0; g < NB; g = g + 1) begin : g_booth
               wire [2:0] sel = ae[i][j][2*g+2 -: 3];
               wire two = ~(sel[1] ^ sel[0]);
               wire nz  = (|sel) & (~(&sel));
               wire signed [W-1:0] mag = two ? m2[i][j] : m1[i][j];
               wire signed [W-1:0] ppw = nz ? mag : {W{1'b0}};
               wire [W-1:0] x = ppw ^ {W{sel[2]}};
               assign core[g] = {x, sel[2] & nz};
            end
            assign t0 = {6'b0, core[0]};
            assign t1 = {4'b0, core[1], 2'b0};
            assign t2 = {2'b0, core[2], 4'b0};
            assign t3 = {core[3], 6'b0};

            wire [17:0] s01 = t0 + t1;
            wire [17:0] s23 = t2 + t3;
            wire [18:0] sT  = s01 + s23;   // product + 16 (mod 2^19)

            assign pv[i][j] = pr[j];
            always @(posedge clk) begin
               if (rst) pr[j] <= {AW{1'b0}};
               else if (en) begin
                  if (i == 0) pr[j] <= sT - 19'd16;
                  else        pr[j] <= pv[i-1][j] + sT - 19'd16;
               end
            end
         end
      end
   endgenerate

   // output de-skew (19-bit values)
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
