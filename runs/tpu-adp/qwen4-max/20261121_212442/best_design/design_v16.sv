// Carry-save systolic accumulation, compact 12-bit one-hot controls:
// per group {sp1, sn1, two, nz}; mag = onehot(x, x&two) select of w/2w,
// sign = nz ? (sn1 ? -mag : mag) : 0.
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

   reg signed [W-1:0] p1 [0:N-1][0:N-1];
   reg signed [W-1:0] n1 [0:N-1][0:N-1];
   integer wi, wj;
   wire signed [W-1:0] ld_p1 [0:N-1];
   genvar k;
   generate
      for (k = 0; k < N; k = k + 1) begin : g_ld
         assign ld_p1[k] = {{(W-DW){w_data[k*DW+DW-1]}}, w_data[k*DW +: DW]};
      end
   endgenerate
   always @(posedge clk) begin
      if (rst) begin
         for (wi = 0; wi < N; wi = wi + 1)
           for (wj = 0; wj < N; wj = wj + 1) begin
              p1[wi][wj] <= {W{1'b0}};
              n1[wi][wj] <= {W{1'b0}};
           end
      end
      else if (w_valid) begin
         for (wj = 0; wj < N; wj = wj + 1) begin
            p1[0][wj] <= ld_p1[wj];
            n1[0][wj] <= -ld_p1[wj];
            for (wi = 1; wi < N; wi = wi + 1) begin
               p1[wi][wj] <= p1[wi-1][wj];
               n1[wi][wj] <= n1[wi-1][wj];
            end
         end
      end
   end

   wire [DW-1:0] din [0:N-1];
   wire [3*NB-1:0] dec [0:N-1];
   genvar i, j, g;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_dec
         assign din[i] = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         for (g = 0; g < NB; g = g + 1) begin : g_grp
            wire a2 = din[i][2*g+1];
            wire a1 = din[i][2*g];
            wire a0 = (g == 0) ? 1'b0 : din[i][2*g-1];
            wire x  = a1 ^ a0;
            wire nz = (|{a2,a1,a0}) & (~(&{a2,a1,a0}));
            assign dec[i][3*g+0] = x;
            assign dec[i][3*g+1] = a2 & nz;
            assign dec[i][3*g+2] = nz & ~(x);
         end
      end
   endgenerate
   // dec bits per group: [0]=x (onehot select base), [1]=sn1 (neg & x),
   // [2]=two (nz & ~x). onehot1 = x & ~two? see below.

   reg [3*NB-1:0] ctl [0:N-1][1:2*N-2];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         integer t;
         always @(posedge clk) begin
            if (rst) begin
               for (t = 1; t <= 2*N-2; t = t + 1) ctl[i][t] <= {3*NB{1'b0}};
            end
            else if (en) begin
               ctl[i][1] <= dec[i];
               for (t = 2; t <= 2*N-2; t = t + 1) ctl[i][t] <= ctl[i][t-1];
            end
         end
      end
   endgenerate

   wire [3*NB-1:0] cvec [0:N-1][0:N-1];
   wire [TW-1:0] pvS [0:N-1][0:N-1];
   wire [TW-1:0] pvC [0:N-1][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_row
         reg [TW-1:0] prS [0:N-1];
         reg [TW-1:0] prC [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_col
            assign cvec[i][j] = (i+j == 0) ? dec[0] : ctl[i][i+j];

            wire [TW-1:0] op [0:NB-1];
            for (g = 0; g < NB; g = g + 1) begin : g_mux
               wire x   = cvec[i][j][3*g+0];
               wire sn1 = cvec[i][j][3*g+1];
               wire two = cvec[i][j][3*g+2];
               wire s1  = x & ~two;          // select +/-w
               wire s2  = two;               // select +/-2w (x=0 when two)
               wire [W-1:0] t1 = {W{s1}} & p1[i][j];
               wire [W-1:0] t2 = {W{s2}} & {p1[i][j][W-2:0], 1'b0};
               wire [W-1:0] t3 = {W{s1}} & n1[i][j];
               wire [W-1:0] t4 = {W{s2}} & {n1[i][j][W-2:0], 1'b0};
               wire [W-1:0] pmag = t1 | t2;
               wire [W-1:0] nmag = t3 | t4;
               wire [W-1:0] ppw = sn1 ? nmag : pmag;
               assign op[g] = {{(TW-W){ppw[W-1]}}, ppw} << (2*g);
            end

            wire [TW-1:0] s1 = op[0] ^ op[1] ^ op[2];
            wire [TW-1:0] c1 = (op[0] & op[1]) | (op[0] & op[2]) | (op[1] & op[2]);
            wire [TW-1:0] c1s = {c1[TW-2:0], 1'b0};
            wire [TW-1:0] s2 = s1 ^ c1s ^ op[3];
            wire [TW-1:0] c2 = (s1 & c1s) | (s1 & op[3]) | (c1s & op[3]);
            wire [TW-1:0] c2s = {c2[TW-2:0], 1'b0};

            wire [TW-1:0] Sin = (i == 0) ? {TW{1'b0}} : pvS[i-1][j];
            wire [TW-1:0] Cin = (i == 0) ? {TW{1'b0}} : pvC[i-1][j];
            wire [TW-1:0] s3 = s2 ^ c2s ^ Sin;
            wire [TW-1:0] c3 = (s2 & c2s) | (s2 & Sin) | (c2s & Sin);
            wire [TW-1:0] c3s = {c3[TW-2:0], 1'b0};
            wire [TW-1:0] s4 = s3 ^ c3s ^ Cin;
            wire [TW-1:0] c4 = (s3 & c3s) | (s3 & Cin) | (c3s & Cin);
            wire [TW-1:0] c4s = {c4[TW-2:0], 1'b0};

            assign pvS[i][j] = prS[j];
            assign pvC[i][j] = prC[j];
            always @(posedge clk) begin
               if (rst) begin
                  prS[j] <= {TW{1'b0}};
                  prC[j] <= {TW{1'b0}};
               end
               else if (en) begin
                  prS[j] <= s4;
                  prC[j] <= c4s;
               end
            end
         end
      end
   endgenerate

   wire signed [TW-1:0] res [0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_res
         assign res[j] = pvS[N-1][j] + pvC[N-1][j];
      end
   endgenerate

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
            dr[dj][1] <= res[dj];
            for (dt = 2; dt <= N-1; dt = dt + 1)
              dr[dj][dt] <= dr[dj][dt-1];
         end
      end
   end
   wire signed [TW-1:0] csel [0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         assign csel[j] = (j == N-1) ? res[j] : dr[j][N-1-j];
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-TW){csel[j][TW-1]}}, csel[j]};
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
