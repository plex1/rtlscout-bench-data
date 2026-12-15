// tpu v9: exact original skew/de-skew structure; radix-4 Booth multiplier with
// carry-save accumulation down each column (2 CSA vectors per row, uniform
// 19-bit) and a single carry-propagate adder at the bottom of each column.
module tpu_csa
  #(parameter DW = 8, W = 19)
   (input  logic [DW-1:0] a,
    input  logic [DW-1:0] w,
    input  logic [W-1:0]  sin,
    input  logic [W-1:0]  cin,
    output logic [W-1:0]  sout,
    output logic [W-1:0]  cout);

   wire [W-1:0] wext = {{(W-DW){w[DW-1]}}, w};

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

   // 7 rows (4 pp + corr + sin + cin) -> 2 rows, 4 levels of 3:2 compressors
   wire [W-1:0] s0 = pp[0] ^ pp[1] ^ pp[2];
   wire [W-1:0] c0 = ((pp[0] & pp[1]) | (pp[0] & pp[2]) | (pp[1] & pp[2])) << 1;
   wire [W-1:0] s1 = pp[3] ^ corr ^ sin;
   wire [W-1:0] c1 = ((pp[3] & corr) | (pp[3] & sin) | (corr & sin)) << 1;

   wire [W-1:0] s2 = s0 ^ c0 ^ s1;
   wire [W-1:0] c2 = ((s0 & c0) | (s0 & s1) | (c0 & s1)) << 1;

   wire [W-1:0] s3 = s2 ^ c2 ^ c1;
   wire [W-1:0] c3 = ((s2 & c2) | (s2 & c1) | (c2 & c1)) << 1;

   assign sout = s3 ^ c3 ^ cin;
   assign cout = ((s3 & c3) | (s3 & cin) | (c3 & cin)) << 1;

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
   localparam int W   = 19;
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
   wire [DW-1:0] a_h   [0:N-1][0:N];
   wire [DW-1:0] w_sh  [0:N-1][0:N-1];
   wire [W-1:0]  sum_w [0:N][0:N-1];
   wire [W-1:0]  car_w [0:N][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i];
      end
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign sum_w[0][j] = {W{1'b0}};
         assign car_w[0][j] = {W{1'b0}};
      end

      for (i = 0; i < N; i = i + 1) begin : g_row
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

            wire [W-1:0] s_out, c_out;
            tpu_csa #(.DW(DW), .W(W)) u_csa
              (.a(a_h[i][j]), .w(wq),
               .sin(sum_w[i][j]), .cin(car_w[i][j]),
               .sout(s_out), .cout(c_out));

            reg [W-1:0] sq, cq;
            always @(posedge clk) begin
               if (rst) begin
                  sq <= {W{1'b0}};
                  cq <= {W{1'b0}};
               end else if (en) begin
                  sq <= s_out;
                  cq <= c_out;
               end
            end
            assign sum_w[i+1][j] = sq;
            assign car_w[i+1][j] = cq;
         end
      end
   endgenerate

   // ---------------- bottom CPA + output de-skew ----------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam int D = N - 1 - j;
         wire [W-1:0] cpa = sum_w[N][j] + car_w[N][j];
         if (D == 0) begin : g_d0
            assign c_data[j*ACCW +: ACCW] = {{(ACCW-W){cpa[W-1]}}, cpa};
         end else begin : g_dn
            reg [W-1:0] dr [0:D-1];
            always @(posedge clk) begin
               if (rst) begin
                  for (int m = 0; m < D; m++) dr[m] <= {W{1'b0}};
               end else if (en) begin
                  dr[0] <= cpa;
                  for (int m = 1; m < D; m++) dr[m] <= dr[m-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] = {{(ACCW-W){dr[D-1][W-1]}}, dr[D-1]};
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
