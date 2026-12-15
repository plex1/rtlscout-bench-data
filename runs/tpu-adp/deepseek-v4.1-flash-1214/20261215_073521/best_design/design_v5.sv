// tpu v5: systolic MXU with carry-save accumulation (uniform 19-bit CSA).
// Each PE compresses 9 signed partial products + incoming carry-save pair
// (2 vectors) into 2 vectors with a 3:2 reduction tree.  A single
// carry-propagate adder at the bottom of each column converts to binary.
// Removes both the multiplier CPA and the accumulator CPA from the critical
// path.  CSA vectors are kept at a uniform width so modular congruence holds
// along the whole column.

module tpu_csa_mac
  #(parameter DW = 8, W = 19)
   (input  logic [DW-1:0]  a,
    input  logic [DW-1:0]  w,
    input  logic [W-1:0]   sin,
    input  logic [W-1:0]   cin,
    output logic [W-1:0]   sout,
    output logic [W-1:0]   cout);

   wire [W-1:0] wext = {{(W-DW){w[DW-1]}}, w};

   // signed partial products of a * w (a is signed, DW=8)
   wire [W-1:0] pp0 = a[0] ? (wext << 0)  : {W{1'b0}};
   wire [W-1:0] pp1 = a[1] ? (wext << 1)  : {W{1'b0}};
   wire [W-1:0] pp2 = a[2] ? (wext << 2)  : {W{1'b0}};
   wire [W-1:0] pp3 = a[3] ? (wext << 3)  : {W{1'b0}};
   wire [W-1:0] pp4 = a[4] ? (wext << 4)  : {W{1'b0}};
   wire [W-1:0] pp5 = a[5] ? (wext << 5)  : {W{1'b0}};
   wire [W-1:0] pp6 = a[6] ? (wext << 6)  : {W{1'b0}};
   wire [W-1:0] pp7 = a[7] ? ~(wext << 7) : {W{1'b0}};
   wire [W-1:0] pp8 = {{(W-1){1'b0}}, a[7]};

   // 3:2 compressor tree: 11 rows -> 2 rows (depth 4)
   wire [W-1:0] s0, c0, s1, c1, s2, c2;
   assign s0 = pp0 ^ pp1 ^ pp2;
   assign c0 = ((pp0 & pp1) | (pp0 & pp2) | (pp1 & pp2)) << 1;
   assign s1 = pp3 ^ pp4 ^ pp5;
   assign c1 = ((pp3 & pp4) | (pp3 & pp5) | (pp4 & pp5)) << 1;
   assign s2 = pp6 ^ pp7 ^ pp8;
   assign c2 = ((pp6 & pp7) | (pp6 & pp8) | (pp7 & pp8)) << 1;

   wire [W-1:0] s3, c3, s4, c4;
   assign s3 = s0 ^ c0 ^ s1;
   assign c3 = ((s0 & c0) | (s0 & s1) | (c0 & s1)) << 1;
   assign s4 = c1 ^ s2 ^ c2;
   assign c4 = ((c1 & s2) | (c1 & c2) | (s2 & c2)) << 1;

   wire [W-1:0] s5, c5, s6, c6;
   assign s5 = s3 ^ c3 ^ s4;
   assign c5 = ((s3 & c3) | (s3 & s4) | (c3 & s4)) << 1;
   assign s6 = c4 ^ sin ^ cin;
   assign c6 = ((c4 & sin) | (c4 & cin) | (sin & cin)) << 1;

   wire [W-1:0] s7, c7;
   assign s7 = s5 ^ c5 ^ s6;
   assign c7 = ((s5 & c5) | (s5 & s6) | (c5 & s6)) << 1;

   assign sout = s7 ^ c7 ^ c6;
   assign cout = ((s7 & c7) | (s7 & c6) | (c7 & c6)) << 1;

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
            tpu_csa_mac #(.DW(DW), .W(W)) u_mac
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
