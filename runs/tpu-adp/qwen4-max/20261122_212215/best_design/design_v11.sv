// v11: carry-save partial sums. PEs keep (sum,carry) redundant registers;
// NO carry-propagate adder inside the array. All rows use full PMAX width
// (exact mod-2^19 arithmetic; true values fit signed 19 bits). One CPA per
// column at the output after de-skew. Weight multiples precomputed at load
// input; activations pre-decoded to one-hot Booth selects before skew.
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
   localparam W    = $clog2((1 << (2*DW-2)) * N + 1) + 1; // 19
   localparam DB   = 16;
   localparam MB   = 40;

   wire ld = w_valid;
   wire en = ~w_valid;

   wire [DB-1:0] a_h [0:N-1][0:N];
   wire [W-1:0]  ps_v [0:N][0:N-1];   // carry-save "sum" parts
   wire [W-1:0]  pc_v [0:N][0:N-1];   // carry-save "carry" parts
   wire [MB-1:0] w_v  [0:N][0:N-1];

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
         assign ps_v[0][j] = {W{1'b0}};
         assign pc_v[0][j] = {W{1'b0}};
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
         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [MB-1:0] wq;
            reg [DB-1:0] aq;
            reg [W-1:0]  pqs, pqc;

            wire [DB-1:0] dec = a_h[i][j];
            wire [9:0] w1  = wq[9:0];
            wire [9:0] w2  = wq[19:10];
            wire [9:0] nw1 = wq[29:20];
            wire [9:0] nw2 = wq[39:30];

            wire [9:0] g0 = ({10{dec[0]}} & w1) | ({10{dec[1]}} & w2)
                          | ({10{dec[2]}} & nw1) | ({10{dec[3]}} & nw2);
            wire [9:0] g1 = ({10{dec[4]}} & w1) | ({10{dec[5]}} & w2)
                          | ({10{dec[6]}} & nw1) | ({10{dec[7]}} & nw2);
            wire [9:0] g2 = ({10{dec[8]}} & w1) | ({10{dec[9]}} & w2)
                          | ({10{dec[10]}} & nw1) | ({10{dec[11]}} & nw2);
            wire [9:0] g3 = ({10{dec[12]}} & w1) | ({10{dec[13]}} & w2)
                          | ({10{dec[14]}} & nw1) | ({10{dec[15]}} & nw2);

            wire [W-1:0] t0 = W'($signed(g0));
            wire [W-1:0] t1 = W'($signed(g1)) << 2;
            wire [W-1:0] t2 = W'($signed(g2)) << 4;
            wire [W-1:0] t3 = W'($signed(g3)) << 6;
            wire ng0 = dec[2] | dec[3];
            wire ng1 = dec[6] | dec[7];
            wire ng2 = dec[10] | dec[11];
            wire ng3 = dec[14] | dec[15];
            wire [W-1:0] hots = W'(ng0) | (W'(ng1) << 2)
                              | (W'(ng2) << 4) | (W'(ng3) << 6);

            wire [W-1:0] S, C;
            if (i == 0) begin : g_r0
               wire [W-1:0] s1 = t0 ^ t1 ^ t2;
               wire [W-1:0] c1 = ((t0 & t1) | (t0 & t2) | (t1 & t2)) << 1;
               wire [W-1:0] s2 = s1 ^ c1 ^ t3;
               wire [W-1:0] c2 = ((s1 & c1) | (s1 & t3) | (c1 & t3)) << 1;
               assign S = s2 ^ c2 ^ hots;
               assign C = ((s2 & c2) | (s2 & hots) | (c2 & hots)) << 1;
            end else begin : g_rn
               wire [W-1:0] tps = ps_v[i][j];
               wire [W-1:0] tpc = pc_v[i][j];
               // early compression of register-fed operands
               wire [W-1:0] e1 = tps ^ tpc ^ hots;
               wire [W-1:0] e2 = ((tps & tpc) | (tps & hots) | (tpc & hots)) << 1;
               // mux-fed operands
               wire [W-1:0] s1 = t0 ^ t1 ^ t2;
               wire [W-1:0] c1 = ((t0 & t1) | (t0 & t2) | (t1 & t2)) << 1;
               wire [W-1:0] f1 = e1 ^ e2 ^ t3;
               wire [W-1:0] f2 = ((e1 & e2) | (e1 & t3) | (e2 & t3)) << 1;
               wire [W-1:0] g1s = s1 ^ c1 ^ f1;
               wire [W-1:0] g1c = ((s1 & c1) | (s1 & f1) | (c1 & f1)) << 1;
               assign S = g1s ^ g1c ^ f2;
               assign C = ((g1s & g1c) | (g1s & f2) | (g1c & f2)) << 1;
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
            assign ps_v[i+1][j] = pqs;
            assign pc_v[i+1][j] = pqc;
         end
      end

      // de-skew carries the redundant pair; single CPA per column at output
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [W-1:0] qs, qc;
         if (D == 0) begin : g_d0
            assign qs = ps_v[N][j];
            assign qc = pc_v[N][j];
         end else begin : g_dn
            reg [W-1:0] drs [0:D-1];
            reg [W-1:0] drc [0:D-1];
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
         wire [W-1:0] q = qs + qc;
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-W){q[W-1]}}, q};
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk or posedge rst) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
