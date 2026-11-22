// Cycle-accurate rewrite of the logikbench tpu (8x8 weight-stationary MXU).
// - products formed directly from skewed activation taps + stationary weights
//   (removes the per-PE a_east pipeline registers)
// - accumulator registers narrowed to the exact signed range of the partial
//   sums (sum of i+1 8x8 products), sign-extended between rows / at output
// - output de-skew registers narrowed to 19 bits (full 8-term sum range)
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
   wire en = ~w_valid;

   // exact signed bit width for a sum of (r+1) products of DWxDW signed vals
   function integer accw(input integer r);
      integer maxmag;
      begin
         maxmag = (r+1) * (1 << (2*DW-2)); // (r+1)*2^14
         accw = 2*DW;
         while ((1 << (accw-1)) - 1 < maxmag) accw = accw + 1;
      end
   endfunction

   // ------------------------------------------------------------------
   // Weight storage: per-column vertical shift chains (load only).
   // ------------------------------------------------------------------
   reg [DW-1:0] w [0:N-1][0:N-1];
   integer wi, wj;
   always @(posedge clk) begin
      if (rst) begin
         for (wi = 0; wi < N; wi = wi + 1)
           for (wj = 0; wj < N; wj = wj + 1)
             w[wi][wj] <= {DW{1'b0}};
      end
      else if (w_valid) begin
         for (wj = 0; wj < N; wj = wj + 1) begin
            w[0][wj] <= w_data[wj*DW +: DW];
            for (wi = 1; wi < N; wi = wi + 1)
              w[wi][wj] <= w[wi-1][wj];
         end
      end
   end

   // ------------------------------------------------------------------
   // Activation skew: ask[i][t] = row-i activation delayed t compute cycles.
   // ------------------------------------------------------------------
   wire [DW-1:0] din [0:N-1];
   reg  [DW-1:0] ask [0:N-1][1:2*N-2];
   genvar i, j;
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

   // ------------------------------------------------------------------
   // Products + vertical accumulation (all rows registered, as original).
   // PE(i,j) sees activation delayed i+j compute cycles.
   // ------------------------------------------------------------------
   wire [DW-1:0]        aop  [0:N-1][0:N-1];
   wire signed [2*DW-1:0] prod [0:N-1][0:N-1];
   wire signed [18:0]   pv   [0:N-1][0:N-1]; // sign-extended row outputs
   generate
      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam W = accw(i);
         reg signed [W-1:0] pr [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_col
            assign aop[i][j]  = (i+j == 0) ? din[0] : ask[i][i+j];
            assign prod[i][j] = $signed(aop[i][j]) * $signed(w[i][j]);
            assign pv[i][j]   = pr[j];
            always @(posedge clk) begin
               if (rst) pr[j] <= {W{1'b0}};
               else if (en) begin
                  if (i == 0) pr[j] <= prod[0][j];
                  else        pr[j] <= pv[i-1][j] + prod[i][j];
               end
            end
         end
      end
   endgenerate

   // ------------------------------------------------------------------
   // Output de-skew: column j delayed N-1-j compute cycles (19-bit values).
   // ------------------------------------------------------------------
   reg signed [18:0] dr [0:N-1][1:N-1];
   integer dj, dt;
   always @(posedge clk) begin
      if (rst) begin
         for (dj = 0; dj < N; dj = dj + 1)
           for (dt = 1; dt <= N-1; dt = dt + 1)
             dr[dj][dt] <= 19'b0;
      end
      else if (en) begin
         for (dj = 0; dj < N; dj = dj + 1) begin
            dr[dj][1] <= pv[N-1][dj];
            for (dt = 2; dt <= N-1; dt = dt + 1)
              dr[dj][dt] <= dr[dj][dt-1];
         end
      end
   end
   wire signed [18:0] csel [0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         assign csel[j] = (j == N-1) ? pv[N-1][j] : dr[j][N-1-j];
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-19){csel[j][18]}}, csel[j]};
      end
   endgenerate

   // ------------------------------------------------------------------
   // Valid pipeline: a_valid delayed LAT compute cycles.
   // ------------------------------------------------------------------
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
