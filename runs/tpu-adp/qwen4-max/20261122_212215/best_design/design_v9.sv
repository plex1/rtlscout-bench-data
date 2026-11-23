// v9: v8 + XOR-folded Booth mux: bit = (s1|sn1)&(w1^sn1) | (s2|sn2)&(w2^sn2)
// (one-hot selects), removing the explicit negate/invert chain from the
// weight path. Plus early tp+hots pre-add and 4:2 compressor on the four
// shifted partial terms.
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

   wire ld = w_valid;
   wire en = ~w_valid;

   wire [DB-1:0]   a_h    [0:N-1][0:N];
   wire [PMAX-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0]   w_v    [0:N][0:N-1];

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
            d[4*k+0] = ~b[k][2] & (b[k][1] ^ b[k][0]);  // +1
            d[4*k+1] = ~b[k][2] &  b[k][1] &  b[k][0];  // +2
            d[4*k+2] =  b[k][2] & (b[k][1] ^ b[k][0]);  // -1
            d[4*k+3] =  b[k][2] & ~b[k][1] & ~b[k][0];  // -2
         end
         bdec = d;
      end
   endfunction

   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign w_v[0][j] = w_data[j*DW +: DW];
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
            reg [DW-1:0] wq;
            reg [DB-1:0] aq;
            reg [W-1:0]  pq;

            wire [DB-1:0] dec = a_h[i][j];
            wire [9:0] w1  = {{2{wq[7]}}, wq};
            wire [9:0] w2  = {wq[7], wq, 1'b0};

            // XOR-folded one-hot mux per group
            wire [9:0] g0, g1, g2, g3;
            wire [3:0] e1 = {dec[12]|dec[14], dec[8]|dec[10], dec[4]|dec[6], dec[0]|dec[2]};
            wire [3:0] e2 = {dec[13]|dec[15], dec[9]|dec[11], dec[5]|dec[7], dec[1]|dec[3]};
            wire [3:0] n1 = {dec[14], dec[10], dec[6], dec[2]};
            wire [3:0] n2 = {dec[15], dec[11], dec[7], dec[3]};
            genvar k;
            for (k = 0; k < 10; k = k + 1) begin : g_mux
               assign g0[k] = (e1[0] & (w1[k] ^ n1[0])) | (e2[0] & (w2[k] ^ n2[0]));
               assign g1[k] = (e1[1] & (w1[k] ^ n1[1])) | (e2[1] & (w2[k] ^ n2[1]));
               assign g2[k] = (e1[2] & (w1[k] ^ n1[2])) | (e2[2] & (w2[k] ^ n2[2]));
               assign g3[k] = (e1[3] & (w1[k] ^ n1[3])) | (e2[3] & (w2[k] ^ n2[3]));
            end

            wire [W-1:0] t0 = W'($signed(g0));
            wire [W-1:0] t1 = W'($signed(g1)) << 2;
            wire [W-1:0] t2 = W'($signed(g2)) << 4;
            wire [W-1:0] t3 = W'($signed(g3)) << 6;
            wire [3:0] ng = {n1[3]|n2[3], n1[2]|n2[2], n1[1]|n2[1], n1[0]|n2[0]};
            wire [W-1:0] hots = W'(ng[0]) | (W'(ng[1]) << 2)
                              | (W'(ng[2]) << 4) | (W'(ng[3]) << 6);
            wire [W-1:0] tp = (i == 0) ? {W{1'b0}}
                                       : {{(W-WU){psum_v[i][j][WU-1]}}, psum_v[i][j][WU-1:0]};
            // early add (both operands available before the mux settles)
            wire [W-1:0] tph = tp + hots;

            // 4:2 compressor on t0..t3 (per bit, cout independent of cin)
            wire [W-1:0] x3  = t0 ^ t1 ^ t2;
            wire [W-1:0] sm  = x3 ^ t3;
            wire [W-1:0] co  = (t0 & t1) | (t2 & (t0 | t1)); // maj(t0,t1,t2)
            wire [W-1:0] cin = {co[W-2:0], 1'b0};
            wire [W-1:0] cy  = (x3 & t3) | (cin & (x3 | t3));
            wire [W-1:0] S   = sm ^ cin;
            wire [W-1:0] C   = cy << 1;

            // final CSA with early tph, then single CPA
            wire [W-1:0] s3 = S ^ C ^ tph;
            wire [W-1:0] c3 = ((S & C) | (S & tph) | (C & tph)) << 1;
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
