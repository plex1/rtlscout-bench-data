// tpu v4: systolic MXU with explicit partial-product CSA tree merged into the
// accumulate (single final carry-propagate adder), tapered accumulator widths.
module tpu_mac
  #(parameter DW = 8, WIN = 1, WOUT = 16)
   (input  logic [DW-1:0]   a,
    input  logic [DW-1:0]   w,
    input  logic [WIN-1:0]  psum,
    output logic [WOUT-1:0] res);

   // sign-extend weight to accumulator width
   wire [WOUT-1:0] wext = {{(WOUT-DW){w[DW-1]}}, w};
   // sign-extend incoming partial sum
   wire [WOUT-1:0] pext;
   generate
      if (WOUT == WIN) begin : g_same
         assign pext = psum;
      end else begin : g_ext
         assign pext = {{(WOUT-WIN){psum[WIN-1]}}, psum};
      end
   endgenerate

   // partial products of the signed multiply (two's complement shift-add)
   wire [WOUT-1:0] pp0 = a[0] ? wext            : {WOUT{1'b0}};
   wire [WOUT-1:0] pp1 = a[1] ? (wext << 1)     : {WOUT{1'b0}};
   wire [WOUT-1:0] pp2 = a[2] ? (wext << 2)     : {WOUT{1'b0}};
   wire [WOUT-1:0] pp3 = a[3] ? (wext << 3)     : {WOUT{1'b0}};
   wire [WOUT-1:0] pp4 = a[4] ? (wext << 4)     : {WOUT{1'b0}};
   wire [WOUT-1:0] pp5 = a[5] ? (wext << 5)     : {WOUT{1'b0}};
   wire [WOUT-1:0] pp6 = a[6] ? (wext << 6)     : {WOUT{1'b0}};
   wire [WOUT-1:0] pp7 = a[7] ? ~(wext << 7)    : {WOUT{1'b0}};
   wire [WOUT-1:0] pp8 = pext;
   wire [WOUT-1:0] pp9 = {{(WOUT-1){1'b0}}, a[7]};

   // 3:2 compressor tree: 10 rows -> 2 rows
   // level 1: 10 -> 7
   wire [WOUT-1:0] s1a = pp0 ^ pp1 ^ pp2;
   wire [WOUT-1:0] c1a = ((pp0 & pp1) | (pp0 & pp2) | (pp1 & pp2)) << 1;
   wire [WOUT-1:0] s1b = pp3 ^ pp4 ^ pp5;
   wire [WOUT-1:0] c1b = ((pp3 & pp4) | (pp3 & pp5) | (pp4 & pp5)) << 1;
   wire [WOUT-1:0] s1c = pp6 ^ pp7 ^ pp8;
   wire [WOUT-1:0] c1c = ((pp6 & pp7) | (pp6 & pp8) | (pp7 & pp8)) << 1;
   // level 2: 7 -> 5
   wire [WOUT-1:0] s2a = s1a ^ c1a ^ s1b;
   wire [WOUT-1:0] c2a = ((s1a & c1a) | (s1a & s1b) | (c1a & s1b)) << 1;
   wire [WOUT-1:0] s2b = c1b ^ s1c ^ c1c;
   wire [WOUT-1:0] c2b = ((c1b & s1c) | (c1b & c1c) | (s1c & c1c)) << 1;
   // level 3: 5 -> 4
   wire [WOUT-1:0] s3a = s2a ^ c2a ^ s2b;
   wire [WOUT-1:0] c3a = ((s2a & c2a) | (s2a & s2b) | (c2a & s2b)) << 1;
   // level 4: 4 -> 3
   wire [WOUT-1:0] s4a = s3a ^ c3a ^ c2b;
   wire [WOUT-1:0] c4a = ((s3a & c3a) | (s3a & c2b) | (c3a & c2b)) << 1;
   // level 5: 3 -> 2
   wire [WOUT-1:0] s5a = s4a ^ c4a ^ pp9;
   wire [WOUT-1:0] c5a = ((s4a & c4a) | (s4a & pp9) | (c4a & pp9)) << 1;

   assign res = s5a + c5a;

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
   wire [18:0]   psum_w [0:N][0:N-1];
   wire [DW-1:0] a_h    [0:N-1][0:N];
   wire [DW-1:0] w_sh   [0:N-1][0:N-1];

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
