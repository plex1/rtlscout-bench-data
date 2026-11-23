// v12: v10 + per-row minimum operand widths for the mux and CSA tree.
// Row i only needs W_i bits (max |row-i psum| < 2^(W_i-1)); multiples,
// XOR/mux, hot-ones and CSA all done at W_i bits (mod-2^W_i exact).
module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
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

   localparam LAT  = 2*N - 1;
   localparam PMAX = $clog2((1 << (2*DW-2)) * N + 1) + 1; // 19
   localparam DB   = 16;
   localparam MB   = 40;

   wire ld = w_valid;
   wire en = ~w_valid;

   wire [DB-1:0]   a_h    [0:N-1][0:N];
   wire [PMAX-1:0] psum_v [0:N][0:N-1];
   wire [MB-1:0]   w_v    [0:N][0:N-1];

   function [DB-1:0] bdec;
      input [DW-1:0] av;
      reg [2:0] b [0:3];
      reg [DB-1:0] d;
      integer k;
      begin
         b[0] = {av[1], av[0], 1'b0};
         b[1] = {av[3], av[2], av[1]};
         b[2] = {av[5], av[4], av[3]};
         b[3] = {av[7], av[6], av[5]};
         for (k = 0; k < 4; k = k + 1) begin
            d[4*k+0] = ~b[k][2] & (b[k][1] ^ b[k][0]);
            d[4*k+1] = ~b[k][2] &  b[k][1] &  b[k][0];
            d[4*k+2] =  b[k][2] & (b[k][1] ^ b[k][0]);
            d[4*k+3] =  b[k][2] & ~b[k][1] & ~b[k][0];
         end
         bdec = d;
      end
   endfunction

   function [MB-1:0] wmul;
      input [DW-1:0] w;
      reg [9:0] w1, w2;
      begin
         w1 = {{2{w[7]}}, w};
         w2 = {w[7], w, 1'b0};
         wmul = {~w2, ~w1, w2, w1};
      end
   endfunction

   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign w_v[0][j] = wmul(w_data[j*DW +: DW]);
      end

      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         wire [DB-1:0] dec = bdec(din);
         if (i == 0) begin : g_s0
            assign a_h[i][0] = dec;
         end else begin : g_sn
            reg [DB-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  sr[0] <= dec;
                  for (k = 1; k < i; k = k + 1) sr[k] <= sr[k-1];
               end
            end
            assign a_h[i][0] = sr[i-1];
         end
      end

      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam W  = $clog2((1 << (2*DW-2)) * (i+1) + 1) + 1;
         localparam WU = (i == 0) ? 1 : $clog2((1 << (2*DW-2)) * i + 1) + 1;
         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [MB-1:0] wq;
            reg [DB-1:0] aq;
            reg [W-1:0]  pq;

            wire [DB-1:0] dec = a_h[i][j];
            wire [W-1:0] w1  = wq[W-1:0];
            wire [W-1:0] w2  = {wq[W-2:0], 1'b0};   // low W bits of (w<<1)
            wire [W-1:0] nw1 = ~w1;
            wire [W-1:0] nw2 = ~w2;

            wire [W-1:0] g0 = ({W{dec[0]}} & w1) | ({W{dec[1]}} & w2)
                            | ({W{dec[2]}} & nw1) | ({W{dec[3]}} & nw2);
            wire [W-1:0] g1 = ({W{dec[4]}} & w1) | ({W{dec[5]}} & w2)
                            | ({W{dec[6]}} & nw1) | ({W{dec[7]}} & nw2);
            wire [W-1:0] g2 = ({W{dec[8]}} & w1) | ({W{dec[9]}} & w2)
                            | ({W{dec[10]}} & nw1) | ({W{dec[11]}} & nw2);
            wire [W-1:0] g3 = ({W{dec[12]}} & w1) | ({W{dec[13]}} & w2)
                            | ({W{dec[14]}} & nw1) | ({W{dec[15]}} & nw2);

            wire [W-1:0] t0 = g0;
            wire [W-1:0] t1 = (W >= 3)  ? (g1 << 2) : g1;
            wire [W-1:0] t2 = (W >= 5)  ? (g2 << 4) : g2;
            wire [W-1:0] t3 = (W >= 7)  ? (g3 << 6) : g3;
            wire ng0 = dec[2] | dec[3];
            wire ng1 = dec[6] | dec[7];
            wire ng2 = dec[10] | dec[11];
            wire ng3 = dec[14] | dec[15];
            wire [W-1:0] hots = W'(ng0)
                              | ((W >= 3) ? (W'(ng1) << 2) : {W{1'b0}})
                              | ((W >= 5) ? (W'(ng2) << 4) : {W{1'b0}})
                              | ((W >= 7) ? (W'(ng3) << 6) : {W{1'b0}});
            wire [W-1:0] tp = (i == 0) ? {W{1'b0}}
                                       : {{(W-WU){psum_v[i][j][WU-1]}}, psum_v[i][j][WU-1:0]};
            wire [W-1:0] tph = tp + hots;   // early add

            wire [W-1:0] s1 = t0 ^ t1 ^ t2;
            wire [W-1:0] c1 = ((t0 & t1) | (t0 & t2) | (t1 & t2)) << 1;
            wire [W-1:0] s2 = s1 ^ c1 ^ t3;
            wire [W-1:0] c2 = ((s1 & c1) | (s1 & t3) | (c1 & t3)) << 1;
            wire [W-1:0] s3 = s2 ^ c2 ^ tph;
            wire [W-1:0] c3 = ((s2 & c2) | (s2 & tph) | (c2 & tph)) << 1;

            wire [W-1:0] s = s3 + c3;

            always @(posedge clk) begin
               if (ld) wq <= w_v[i][j];
               if (en) begin
                  aq <= dec;
                  pq <= s;
               end
            end

            assign w_v[i+1][j] = wq;
            assign a_h[i][j+1] = aq;
            assign psum_v[i+1][j] = PMAX'($signed(pq));
         end
      end

      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [PMAX-1:0] cin = psum_v[N][j];
         if (D == 0) begin : g_d0
            assign c_data[j*ACCW +: ACCW] =
                   {{(ACCW-PMAX){cin[PMAX-1]}}, cin};
         end else begin : g_dn
            reg [PMAX-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1) dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] =
                   {{(ACCW-PMAX){dr[D-1][PMAX-1]}}, dr[D-1]};
         end
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk or posedge rst) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
