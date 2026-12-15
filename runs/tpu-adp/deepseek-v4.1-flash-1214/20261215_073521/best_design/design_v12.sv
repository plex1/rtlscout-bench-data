// tpu v12: exact original skew/de-skew structure.
//  - radix-4 Booth recode of the STATIONARY weight, done once at load time and
//    registered; the 12-bit code travels down the weight shift chain.
//  - the negated multiplicand (-a, -2a) is precomputed once per row (shared by
//    all 8 PEs of that row), so no Booth correction row is needed.
//  - 6 rows (4 partial products + 2 incoming carry-save vectors) are reduced to
//    2 rows with a depth-3 3:2 compressor tree.
//  - carry-save accumulation down each column; single CPA at the column bottom;
//    the carry vector's bit 0 is structurally zero and is not stored.

module tpu_pe_csa
  #(parameter W = 19)
   (input  logic [9:0]   a10,
    input  logic [9:0]   na10,
    input  logic [9:0]   a10x2,
    input  logic [9:0]   na10x2,
    input  logic [11:0]  rec,
    input  logic [W-1:0] sin,
    input  logic [W-1:0] cin,
    output logic [W-1:0] sout,
    output logic [W-1:0] cout);

   wire [3:0] neg  = rec[11:8];
   wire [3:0] s1   = rec[7:4];
   wire [3:0] s2   = rec[3:0];

   wire [W-1:0] pp [0:3];
   genvar k;
   generate
      for (k = 0; k < 4; k = k + 1) begin : g_pp
         wire [9:0] v1 = neg[k] ? na10   : a10;
         wire [9:0] v2 = neg[k] ? na10x2 : a10x2;
         wire [9:0] dd = (s1[k] ? v1 : 10'd0) | (s2[k] ? v2 : 10'd0);
         assign pp[k] = {{(W-10){dd[9]}}, dd} << (2*k);
      end
   endgenerate

   // 6 rows -> 2 rows in 3 levels of 3:2 compressors
   wire [W-1:0] s0 = pp[0] ^ pp[1] ^ pp[2];
   wire [W-1:0] c0 = ((pp[0] & pp[1]) | (pp[0] & pp[2]) | (pp[1] & pp[2])) << 1;
   wire [W-1:0] s1v = pp[3] ^ sin ^ cin;
   wire [W-1:0] c1v = ((pp[3] & sin) | (pp[3] & cin) | (sin & cin)) << 1;

   wire [W-1:0] s2v = s0 ^ c0 ^ s1v;
   wire [W-1:0] c2v = ((s0 & c0) | (s0 & s1v) | (c0 & s1v)) << 1;

   assign sout = s2v ^ c2v ^ c1v;
   assign cout = ((s2v & c2v) | (s2v & c1v) | (c2v & c1v)) << 1;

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

   // ---------------- Booth recode of weight rows (once, at load) ----------------
   wire [11:0] wrec_top [0:N-1];
   generate
      for (j = 0; j < N; j = j + 1) begin : g_rec_top
         wire [DW-1:0] d = w_data[j*DW +: DW];
         wire [3:0] neg, s1, s2;
         genvar k;
         for (k = 0; k < 4; k = k + 1) begin : g_k
            wire b2 = d[2*k+1];
            wire b1 = d[2*k];
            wire b0;
            if (k == 0) begin : g_b0
               assign b0 = 1'b0;
            end else begin : g_bn
               assign b0 = d[2*k-1];
            end
            assign neg[k] = b2;
            assign s1[k]  = b1 ^ b0;
            assign s2[k]  = (b1 ~^ b0) & (b1 ^ b2);
         end
         assign wrec_top[j] = {neg, s1, s2};
      end
   endgenerate

   // ---------------- PE mesh ----------------
   wire [DW-1:0] a_h   [0:N-1][0:N];
   wire [11:0]   w_sh  [0:N-1][0:N-1];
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
         // precomputed multiplicands for this row (shared by all 8 columns)
         wire [9:0] a10, na10, a10x2, na10x2;
         wire [DW-1:0] a_in = a_h[i][0];
         assign a10    = {{2{a_in[7]}}, a_in};
         assign na10   = -a10;
         assign a10x2  = {a10[8:0], 1'b0};
         assign na10x2 = {na10[8:0], 1'b0};

         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [11:0] wq;
            wire [11:0] w_north;
            if (i == 0) begin : g_wtop
               assign w_north = wrec_top[j];
            end else begin : g_wsrc
               assign w_north = w_sh[i-1][j];
            end
            always @(posedge clk) begin
               if (rst)      wq <= 12'd0;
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
            tpu_pe_csa #(.W(W)) u_csa
              (.a10(a10), .na10(na10), .a10x2(a10x2), .na10x2(na10x2),
               .rec(wq), .sin(sum_w[i][j]), .cin(car_w[i][j]),
               .sout(s_out), .cout(c_out));

            reg [W-1:0] sq;
            reg [W-2:0] cq;   // carry bit 0 is structurally zero
            always @(posedge clk) begin
               if (rst) begin
                  sq <= {W{1'b0}};
                  cq <= {(W-1){1'b0}};
               end else if (en) begin
                  sq <= s_out;
                  cq <= c_out[W-1:1];
               end
            end
            assign sum_w[i+1][j] = sq;
            assign car_w[i+1][j] = {cq, 1'b0};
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
