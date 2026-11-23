// Weight-stationary systolic matmul tile, cycle-accurate vs logikbench tpu.
// v2: per-row minimal accumulator widths, no adder in row 0, narrow de-skew
// regs, reset-free datapath, enable-free (free-running) pipelines with
// load-stall compensation at the output: a saturating count of load cycles
// shifts the output taps / valid tap by exactly the number of stalls.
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
   localparam PW   = 2*DW;                                // 16
   localparam CW   = 7;                                   // stall counter width
   localparam SMAX = (1<<CW) - 1;                         // max stalls handled
   localparam DMAX = LAT - 1 + SMAX;                      // deepest deskew tap

   wire ld = w_valid;

   // mesh nets
   wire [DW-1:0]   a_h    [0:N-1][0:N];
   wire [PMAX-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0]   w_v    [0:N][0:N-1];

   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign w_v[0][j] = w_data[j*DW +: DW];
      end

      // input skew: row i delayed i FREE-RUNNING cycles (zero when !a_valid)
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_s0
            assign a_h[i][0] = din;
         end else begin : g_sn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               sr[0] <= din;
               for (k = 1; k < i; k = k + 1) sr[k] <= sr[k-1];
            end
            assign a_h[i][0] = sr[i-1];
         end
      end

      // PE mesh
      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam W  = $clog2((1 << (2*DW-2)) * (i+1) + 1) + 1;
         localparam WU = (i == 0) ? 1 : $clog2((1 << (2*DW-2)) * i + 1) + 1;
         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [DW-1:0] wq;
            reg [DW-1:0] aq;
            reg [W-1:0]  pq;

            wire signed [PW-1:0] prod = $signed(a_h[i][j]) * $signed(wq);
            wire signed [W-1:0]  s;
            if (i == 0) begin : g_r0
               assign s = prod;
            end else begin : g_rn
               wire signed [W-1:0] pn = $signed(psum_v[i][j][WU-1:0]);
               wire signed [W-1:0] pe = prod;
               assign s = pn + pe;
            end

            always @(posedge clk) begin
               if (ld) wq <= w_v[i][j];
               aq <= a_h[i][j];
               pq <= s;
            end

            assign w_v[i+1][j] = wq;
            assign a_h[i][j+1] = aq;
            assign psum_v[i+1][j] = PMAX'($signed(pq));
         end
      end

      // stall compensation: number of load cycles since reset (saturating)
      reg [CW-1:0] w_cnt;
      always @(posedge clk or posedge rst) begin
         if (rst) w_cnt <= {CW{1'b0}};
         else if (ld && !(&w_cnt)) w_cnt <= w_cnt + 1'b1;
      end

      // free-running valid chain
      reg [LAT+SMAX-1:0] vpipe;
      always @(posedge clk or posedge rst) begin
         if (rst) vpipe <= {(LAT+SMAX){1'b0}};
         else vpipe <= {vpipe[LAT+SMAX-2:0], a_valid};
      end

      assign c_valid = vpipe[LAT-1+w_cnt];

      // output de-skew: col j raw delay (N+i) + D; choose D = N-1-j + stalls
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         reg [PMAX-1:0] dr [0:DMAX-1];
         integer k;
         always @(posedge clk) begin
            dr[0] <= psum_v[N][j];
            for (k = 1; k < DMAX; k = k + 1) dr[k] <= dr[k-1];
         end
         wire [PMAX-1:0] q = dr[(N-1-j)+w_cnt];
         assign c_data[j*ACCW +: ACCW] =
                {{(ACCW-PMAX){q[PMAX-1]}}, q};
      end
   endgenerate

endmodule
