// tpu v8: exact original skew/de-skew structure, radix-4 Booth multiplier +
// 3:2 compressor tree + Sklansky parallel-prefix CPA, tapered accumulators.
module fast_add #(parameter W = 19)
  (input  logic [W-1:0] a,
   input  logic [W-1:0] b,
   output logic [W-1:0] s);

   localparam int L = $clog2(W);
   wire [W-1:0] p0 = a ^ b;
   wire [W-1:0] G [0:L];
   wire [W-1:0] P [0:L];
   assign G[0] = a & b;
   assign P[0] = p0;

   genvar l, i;
   generate
      for (l = 0; l < L; l = l + 1) begin : g_lv
         for (i = 0; i < W; i = i + 1) begin : g_bt
            if ((i >> l) & 1) begin : g_blk
               localparam int J = ((i >> (l+1)) << (l+1)) + (1 << l) - 1;
               assign G[l+1][i] = G[l][i] | (P[l][i] & G[l][J]);
               assign P[l+1][i] = P[l][i] & P[l][J];
            end else begin : g_wht
               assign G[l+1][i] = G[l][i];
               assign P[l+1][i] = P[l][i];
            end
         end
      end
   endgenerate

   assign s = p0 ^ {G[L][W-2:0], 1'b0};

endmodule


module tpu_mac
  #(parameter DW = 8, WIN = 1, WOUT = 16)
   (input  logic [DW-1:0]  a,
    input  logic [DW-1:0]  w,
    input  logic [WIN-1:0] psum,
    output logic [WOUT-1:0] res);

   localparam int W = WOUT;
   wire [W-1:0] wext = {{(W-DW){w[DW-1]}}, w};
   wire [W-1:0] pext;
   generate
      if (W == WIN) begin : g_same
         assign pext = psum;
      end else begin : g_ext
         assign pext = {{(W-WIN){psum[WIN-1]}}, psum};
      end
   endgenerate

   wire [3:0] neg, sel1, sel2;
   genvar k;
   generate
      for (k = 0; k < 4; k = k + 1) begin : g_booth
         wire b2 = a[2*k+1];
         wire b1 = a[2*k];
         wire b0;
         if (k == 0) begin : g_b0
            assign b0 = 1'b0;
         end else begin : g_bn
            assign b0 = a[2*k-1];
         end
         assign neg[k]  = b2;
         assign sel1[k] = b1 ^ b0;
         assign sel2[k] = (b1 ~^ b0) & (b1 ^ b2);
      end
   endgenerate

   wire [W-1:0] pp [0:3];
   generate
      for (k = 0; k < 4; k = k + 1) begin : g_pp
         wire [W-1:0] base = sel2[k] ? (wext << 1) : (sel1[k] ? wext : {W{1'b0}});
         assign pp[k] = (base ^ {W{neg[k]}}) << (2*k);
      end
   endgenerate
   wire [W-1:0] corr = {{(W-7){1'b0}}, neg[3], 1'b0, neg[2], 1'b0, neg[1], 1'b0, neg[0]};

   wire [W-1:0] s0 = pp[0] ^ pp[1] ^ pp[2];
   wire [W-1:0] c0 = ((pp[0] & pp[1]) | (pp[0] & pp[2]) | (pp[1] & pp[2])) << 1;
   wire [W-1:0] s1 = pp[3] ^ corr ^ pext;
   wire [W-1:0] c1 = ((pp[3] & corr) | (pp[3] & pext) | (corr & pext)) << 1;

   wire [W-1:0] s2 = s0 ^ c0 ^ s1;
   wire [W-1:0] c2 = ((s0 & c0) | (s0 & s1) | (c0 & s1)) << 1;

   wire [W-1:0] s3 = s2 ^ c2 ^ c1;
   wire [W-1:0] c3 = ((s2 & c2) | (s2 & c1) | (c2 & c1)) << 1;

   fast_add #(.W(W)) u_add (.a(s3), .b(c3), .s(res));

endmodule


module tpu
  #(parameter N = 8, DW = 8, ACCW = 32)
   (
    input  logic              clk,
    input  logic              rst,
    input  logic              w_valid,
    input  logic [N*DW-1:0]   w_data,
    input  logic              a_valid,
    input  logic [N*DW-1:0]   a_data,
    output logic              c_valid,
    output logic [N*ACCW-1:0] c_data
    );

   localparam int LAT = 2*N - 1;
   wire ld = w_valid;
   wire en = ~w_valid;

   // ---------------- input skew ----------------
   wire [DW-1:0] a_left [0:N-1];
   genvar i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_s0
            assign a_left[i] = din;
         end else begin : g_sn
            reg [DW-1:0] sr [0:i-1];
            always @(posedge clk) begin
               if (rst) begin
                  for (int m = 0; m < i; m++) sr[m] <= {DW{1'b0}};
               end else if (en) begin
                  sr[0] <= din;
                  for (int m = 1; m < i; m++) sr[m] <= sr[m-1];
               end
            end
            assign a_left[i] = sr[i-1];
         end
      end
   endgenerate

   // ---------------- PE mesh ----------------
   wire [DW-1:0] a_h    [0:N-1][0:N];
   wire [DW-1:0] w_sh   [0:N-1][0:N-1];
   wire [18:0]   psum_w [0:N][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i];
      end
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign psum_w[0][j] = 19'd0;
      end

      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam int WIN  = (i == 0) ? 1  : (15 + $clog2(i + 1));
         localparam int WOUT = 15 + $clog2(i + 2);
         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [DW-1:0] wq;
            wire [DW-1:0] w_north;
            if (i == 0) begin : g_wtop
               assign w_north = w_data[j*DW +: DW];
            end else begin : g_wsrc
               assign w_north = w_sh[i-1][j];
            end
            always @(posedge clk) begin
               if (rst)      wq <= {DW{1'b0}};
               else if (ld)  wq <= w_north;
            end
            assign w_sh[i][j] = wq;

            if (j < N-1) begin : g_ae
               reg [DW-1:0] aq;
               always @(posedge clk) begin
                  if (rst)      aq <= {DW{1'b0}};
                  else if (en)  aq <= a_h[i][j];
               end
               assign a_h[i][j+1] = aq;
            end

            wire [WOUT-1:0] mac_out;
            tpu_mac #(.DW(DW), .WIN(WIN), .WOUT(WOUT)) u_mac
              (.a(a_h[i][j]), .w(wq), .psum(psum_w[i][j][WIN-1:0]), .res(mac_out));

            reg [WOUT-1:0] pq;
            always @(posedge clk) begin
               if (rst)      pq <= {WOUT{1'b0}};
               else if (en)  pq <= mac_out;
            end
            if (WOUT == 19) begin : g_w19
               assign psum_w[i+1][j] = pq;
            end else begin : g_wn
               assign psum_w[i+1][j] = {{(19-WOUT){pq[WOUT-1]}}, pq};
            end
         end
      end
   endgenerate

   // ---------------- output de-skew ----------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam int D = N - 1 - j;
         if (D == 0) begin : g_d0
            assign c_data[j*ACCW +: ACCW] = {{(ACCW-19){psum_w[N][j][18]}}, psum_w[N][j]};
         end else begin : g_dn
            reg [18:0] dr [0:D-1];
            always @(posedge clk) begin
               if (rst) begin
                  for (int m = 0; m < D; m++) dr[m] <= 19'd0;
               end else if (en) begin
                  dr[0] <= psum_w[N][j];
                  for (int m = 1; m < D; m++) dr[m] <= dr[m-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] = {{(ACCW-19){dr[D-1][18]}}, dr[D-1]};
         end
      end
   endgenerate

   // ---------------- valid pipeline ----------------
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)      vpipe <= {LAT{1'b0}};
      else if (en)  vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
