// v13: carry-save psums (no CPA in array) + per-row minimal CSA widths +
// 4:2 compressor for the four mux-fed Booth terms (balanced mux->reg path),
// weight multiples precomputed at load input, one-hot Booth decode before
// input skew. Single CPA per column after de-skew.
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

   wire [DB-1:0]   a_h  [0:N-1][0:N];
   wire [PMAX-1:0] ps_v [0:N][0:N-1];
   wire [PMAX-1:0] pc_v [0:N][0:N-1];
   wire [MB-1:0]   w_v  [0:N][0:N-1];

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
         assign ps_v[0][j] = {PMAX{1'b0}};
         assign pc_v[0][j] = {PMAX{1'b0}};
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
         localparam W = PMAX;
         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [MB-1:0] wq;
            reg [DB-1:0] aq;
            reg [W-1:0]  pqs, pqc;

            wire [DB-1:0] dec = a_h[i][j];
            wire [W-1:0] w1  = wq[W-1:0];
            wire [W-1:0] w2  = {wq[W-2:0], 1'b0};
            wire [W-1:0] nw1 = ~w1;
            wire [W-1:0] nw2 = ~w2;

            wire [9:0] g0 = ({10{dec[0]}} & wq[9:0])   | ({10{dec[1]}} & wq[19:10])
                          | ({10{dec[2]}} & wq[29:20]) | ({10{dec[3]}} & wq[39:30]);
            // upper groups: shift FIRST (at full multiple width), then cut
            wire [9:0] m1 = ({10{dec[4]}} & wq[9:0])   | ({10{dec[5]}} & wq[19:10])
                          | ({10{dec[6]}} & wq[29:20]) | ({10{dec[7]}} & wq[39:30]);
            wire [9:0] m2 = ({10{dec[8]}} & wq[9:0])   | ({10{dec[9]}} & wq[19:10])
                          | ({10{dec[10]}} & wq[29:20])| ({10{dec[11]}} & wq[39:30]);
            wire [9:0] m3 = ({10{dec[12]}} & wq[9:0])  | ({10{dec[13]}} & wq[19:10])
                          | ({10{dec[14]}} & wq[29:20])| ({10{dec[15]}} & wq[39:30]);

            wire [W-1:0] t0 = W'($signed(g0));
            wire [W-1:0] t1 = W'($signed(m1)) << 2;
            wire [W-1:0] t2 = W'($signed(m2)) << 4;
            wire [W-1:0] t3 = W'($signed(m3)) << 6;
            wire ng0 = dec[2] | dec[3];
            wire ng1 = dec[6] | dec[7];
            wire ng2 = dec[10] | dec[11];
            wire ng3 = dec[14] | dec[15];
            wire [W-1:0] hots = W'(ng0) | (W'(ng1) << 2)
                              | (W'(ng2) << 4) | (W'(ng3) << 6);

            wire [W-1:0] S, C;
            if (i == 0) begin : g_r0
               // 4:2 on mux terms, then + hots
               wire [W-1:0] x3 = t0 ^ t1 ^ t2;
               wire [W-1:0] sm = x3 ^ t3;
               wire [W-1:0] co = (t0 & t1) | (t2 & (t0 | t1));
               wire [W-1:0] ci = {co[W-2:0], 1'b0};
               wire [W-1:0] cy = (x3 & t3) | (ci & (x3 | t3));
               wire [W-1:0] sA = sm ^ ci;
               wire [W-1:0] cA = cy << 1;
               assign S = sA ^ cA ^ hots;
               assign C = ((sA & cA) | (sA & hots) | (cA & hots)) << 1;
            end else begin : g_rn
               wire [W-1:0] tps = ps_v[i][j][W-1:0];
               wire [W-1:0] tpc = pc_v[i][j][W-1:0];
               // early CSA of register-fed operands
               wire [W-1:0] e1 = tps ^ tpc ^ hots;
               wire [W-1:0] e2 = ((tps & tpc) | (tps & hots) | (tpc & hots)) << 1;
               // 4:2 compressor on the four mux-fed terms
               wire [W-1:0] x3 = t0 ^ t1 ^ t2;
               wire [W-1:0] sm = x3 ^ t3;
               wire [W-1:0] co = (t0 & t1) | (t2 & (t0 | t1));
               wire [W-1:0] ci = {co[W-2:0], 1'b0};
               wire [W-1:0] cy = (x3 & t3) | (ci & (x3 | t3));
               wire [W-1:0] sA = sm ^ ci;
               wire [W-1:0] cA = cy << 1;
               // final CSA of 4 operands -> 2
               wire [W-1:0] sB = sA ^ cA ^ e1;
               wire [W-1:0] cB = ((sA & cA) | (sA & e1) | (cA & e1)) << 1;
               assign S = sB ^ cB ^ e2;
               assign C = ((sB & cB) | (sB & e2) | (cB & e2)) << 1;
            end

            always @(posedge clk) begin
               if (ld) wq <= w_v[i][j];
               if (en) begin
                  aq <= dec;
                  pqs <= S;
                  pqc <= C;
               end
            end

            assign w_v[i+1][j] = wq;
            assign a_h[i][j+1] = aq;
            assign ps_v[i+1][j] = PMAX'($signed(pqs));
            assign pc_v[i+1][j] = PMAX'($signed(pqc));
         end
      end

      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [PMAX-1:0] qs, qc;
         if (D == 0) begin : g_d0
            assign qs = ps_v[N][j];
            assign qc = pc_v[N][j];
         end else begin : g_dn
            reg [PMAX-1:0] drs [0:D-1];
            reg [PMAX-1:0] drc [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  drs[0] <= ps_v[N][j];
                  drc[0] <= pc_v[N][j];
                  for (k = 1; k < D; k = k + 1) begin
                     drs[k] <= drs[k-1];
                     drc[k] <= drc[k-1];
                  end
               end
            end
            assign qs = drs[D-1];
            assign qc = drc[D-1];
         end
         wire [PMAX-1:0] q = qs + qc;
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-PMAX){q[PMAX-1]}}, q};
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk or posedge rst) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
