// tpu: weight-stationary systolic matmul tile, exact cycle behavior of the
// logikbench tpu, with tapered accumulator widths (max 19 bits) and dropped
// unused registers.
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

   // ---------------- input skew (row i delayed i en-steps) ----------------
   wire [DW-1:0] a_left [0:N-1];
   genvar i, j, k;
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
   // psum_w[r][c]: partial sum leaving row r-1 into row r of column c,
   // sign-extended to 19 bits (the max needed width).
   wire [18:0] psum_w [0:N][0:N-1];
   wire [DW-1:0] a_h  [0:N-1][0:N];
   wire [DW-1:0] w_sh [0:N-1][0:N-1];

   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i];
      end
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign psum_w[0][j] = 19'd0;
      end

      for (i = 0; i < N; i = i + 1) begin : g_row
         // width of partial sum leaving this row (i+1 terms accumulated)
         localparam int WS = 15 + $clog2(i + 2);
         for (j = 0; j < N; j = j + 1) begin : g_col
            // weight register (shifted in during load)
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

            // activation register east (last column's is unused)
            if (j < N-1) begin : g_ae
               reg [DW-1:0] aq;
               always @(posedge clk) begin
                  if (rst)      aq <= {DW{1'b0}};
                  else if (en)  aq <= a_h[i][j];
               end
               assign a_h[i][j+1] = aq;
            end

            // product + accumulate
            wire [2*DW-1:0] prod = $signed(a_h[i][j]) * $signed(wq);
            wire signed [WS-1:0] pn = psum_w[i][j][WS-1:0];
            wire signed [WS-1:0] pe = {{(WS-2*DW){prod[2*DW-1]}}, prod};
            reg  signed [WS-1:0] pq;
            always @(posedge clk) begin
               if (rst)      pq <= {WS{1'b0}};
               else if (en)  pq <= pn + pe;
            end
            if (WS == 19) begin : g_w19
               assign psum_w[i+1][j] = pq;
            end else begin : g_wn
               assign psum_w[i+1][j] = {{(19-WS){pq[WS-1]}}, pq};
            end
         end
      end
   endgenerate

   // ---------------- output de-skew (column j delayed 7-j) ----------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam int D = N - 1 - j;
         if (D == 0) begin : g_d0
            assign c_data[j*ACCW +: ACCW] =
              {{(ACCW-19){psum_w[N][j][18]}}, psum_w[N][j]};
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
            assign c_data[j*ACCW +: ACCW] =
              {{(ACCW-19){dr[D-1][18]}}, dr[D-1]};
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
