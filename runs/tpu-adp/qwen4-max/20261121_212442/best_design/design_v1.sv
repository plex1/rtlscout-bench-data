// Cycle-accurate rewrite of the logikbench tpu (8x8 weight-stationary MXU).
// Same per-cycle behavior, but the partial-sum chain is restructured:
// products are formed directly from skewed activation taps and stationary
// weights, and the vertical accumulation uses full-width registers with a
// purely combinational top row (saves 8x32 flops vs the PE mesh).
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

   // ------------------------------------------------------------------
   // Weight storage: per-column vertical shift chains (load only).
   // After 8 load cycles w[i][j] = B[i][j].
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
   // Zero injected when a_valid is low.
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
   // Products: PE(i,j) sees activation delayed i+j cycles.
   // ------------------------------------------------------------------
   wire [DW-1:0]       aop  [0:N-1][0:N-1];
   wire [2*DW-1:0]     prod [0:N-1][0:N-1];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_prod_row
         for (j = 0; j < N; j = j + 1) begin : g_prod_col
            assign aop[i][j]  = (i == 0) ? ask[0][j+1] : ask[i][i+j];
            assign prod[i][j] = $signed(aop[i][j]) * $signed(w[i][j]);
         end
      end
   endgenerate

   // ------------------------------------------------------------------
   // Vertical accumulation. Row 0 is combinational (psum_north = 0);
   // rows 1..N-1 are registered.
   // ------------------------------------------------------------------
   wire [ACCW-1:0] p  [0:N-1][0:N-1];
   reg  [ACCW-1:0] pr [1:N-1][0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_acc_col
         assign p[0][j] = {{(ACCW-2*DW){prod[0][j][2*DW-1]}}, prod[0][j]};
      end
      for (i = 1; i < N; i = i + 1) begin : g_acc_row
         for (j = 0; j < N; j = j + 1) begin : g_acc_col2
            assign p[i][j] = pr[i][j];
         end
      end
   endgenerate
   integer ai, aj;
   always @(posedge clk) begin
      if (rst) begin
         for (ai = 1; ai < N; ai = ai + 1)
           for (aj = 0; aj < N; aj = aj + 1)
             pr[ai][aj] <= {ACCW{1'b0}};
      end
      else if (en) begin
         for (ai = 1; ai < N; ai = ai + 1)
           for (aj = 0; aj < N; aj = aj + 1)
             pr[ai][aj] <= p[ai-1][aj] +
                           {{(ACCW-2*DW){prod[ai][aj][2*DW-1]}}, prod[ai][aj]};
      end
   end

   // ------------------------------------------------------------------
   // Output de-skew: column j delayed N-1-j compute cycles.
   // ------------------------------------------------------------------
   reg [ACCW-1:0] dr [0:N-1][1:N-1];
   integer dj, dt;
   always @(posedge clk) begin
      if (rst) begin
         for (dj = 0; dj < N; dj = dj + 1)
           for (dt = 1; dt <= N-1; dt = dt + 1)
             dr[dj][dt] <= {ACCW{1'b0}};
      end
      else if (en) begin
         for (dj = 0; dj < N; dj = dj + 1) begin
            dr[dj][1] <= p[N-1][dj];
            for (dt = 2; dt <= N-1; dt = dt + 1)
              dr[dj][dt] <= dr[dj][dt-1];
         end
      end
   end
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         assign c_data[j*ACCW +: ACCW] =
                (j == N-1) ? p[N-1][j] : dr[j][N-1-j];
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
