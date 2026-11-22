// v3 with one's-complement negation + folded correction, signed terms.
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
   wire en = ~w_valid;

   function integer accw(input integer r);
      integer maxmag;
      begin
         maxmag = (r+1) * (1 << (2*DW-2));
         accw = 2*DW;
         while ((1 << (accw-1)) - 1 < maxmag) accw = accw + 1;
      end
   endfunction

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

   wire [DW-1:0] aop [0:N-1][0:N-1];
   wire [DW:0]   ae  [0:N-1][0:N-1];
   wire signed [18:0] pv [0:N-1][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam AW = accw(i);
         reg signed [AW-1:0] pr [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_col
            assign aop[i][j] = (i+j == 0) ? din[0] : ask[i][i+j];
            assign ae[i][j]  = {aop[i][j], 1'b0};

            wire signed [18:0] pp [0:NB-1];
            wire [NB-1:0] neg;
            for (g = 0; g < NB; g = g + 1) begin : g_booth
               wire [2:0] sel = ae[i][j][2*g+2 -: 3];
               wire two = ~(sel[1] ^ sel[0]);
               wire nz  = (|sel) & (~(&sel));
               wire signed [W-1:0] mag = two ? m2[i][j] : m1[i][j];
               wire signed [W-1:0] ppw = nz ? (mag ^ {W{sel[2]}}) : {W{1'b0}};
               assign neg[g] = sel[2] & nz;
               assign pp[g] = ppw <<< (2*g);
            end
            wire signed [18:0] corr = {12'b0, neg[3], 1'b0, neg[2], 1'b0,
                                       neg[1], 1'b0, neg[0]};

            wire signed [18:0] s01 = pp[0] + pp[1];
            wire signed [18:0] s23 = pp[2] + pp[3];
            wire signed [18:0] prodv = s01 + s23 + corr;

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

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
