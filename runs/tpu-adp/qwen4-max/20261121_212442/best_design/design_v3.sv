// Cycle-accurate rewrite of the logikbench tpu (8x8 weight-stationary MXU).
// - products via radix-4 Booth recoding of the ACTIVATION, with the Booth
//   multiples of the STATIONARY WEIGHT (+/-w, +/-2w) precomputed once per
//   weight load. Per-cycle multiplier logic is just mux + small additions.
// - activation taps taken directly from a skew network (no a_east pipeline)
// - accumulator registers narrowed to exact partial-sum ranges
// - output de-skew registers narrowed to 19 bits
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
   localparam NB  = DW/2;       // Booth groups (even width: sign folded in)
   localparam W   = DW + 2;     // multiple width (10 bits covers +/-2w)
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
   // Weight storage + precomputed Booth multiples (load-time only).
   // ------------------------------------------------------------------
   reg signed [DW-1:0] w  [0:N-1][0:N-1];
   reg signed [W-1:0]  m1 [0:N-1][0:N-1]; // +w
   reg signed [W-1:0]  m2 [0:N-1][0:N-1]; // +2w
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

   // ------------------------------------------------------------------
   // Activation skew: ask[i][t] = row-i activation delayed t compute cycles.
   // ------------------------------------------------------------------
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

   // ------------------------------------------------------------------
   // Booth products + vertical accumulation.
   // ------------------------------------------------------------------
   wire [DW-1:0] aop [0:N-1][0:N-1];
   wire [DW:0]   ae  [0:N-1][0:N-1]; // {a, 1'b0}
   wire signed [18:0] pv [0:N-1][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam AW = accw(i);
         reg signed [AW-1:0] pr [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_col
            assign aop[i][j] = (i+j == 0) ? din[0] : ask[i][i+j];
            assign ae[i][j]  = {aop[i][j], 1'b0};

            // Booth partial products: group g uses bits (2g+1,2g,2g-1)
            wire signed [W+2*(NB-1)-1:0] pp [0:NB-1];
            for (g = 0; g < NB; g = g + 1) begin : g_booth
               wire [2:0] sel = ae[i][j][2*g+2 -: 3];
               wire two = ~(sel[1] ^ sel[0]);
               wire signed [W-1:0] mag = two ? m2[i][j] : m1[i][j];
               wire nz = (|sel) & (~(&sel));
               wire signed [W-1:0] ppw = nz ? (sel[2] ? -mag : mag)
                                            : {W{1'b0}};
               assign pp[g] = ppw <<< (2*g);
            end

            // balanced addition tree of the partial products
            wire signed [18:0] s01 = pp[0] + pp[1];
            wire signed [18:0] s23 = pp[2] + pp[3];
            wire signed [18:0] prodv = s01 + s23;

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
