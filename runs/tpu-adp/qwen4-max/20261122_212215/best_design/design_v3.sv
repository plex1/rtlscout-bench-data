// Weight-stationary systolic matmul tile, cycle-accurate vs logikbench tpu.
// v3: per-row minimal accumulator widths, no adder in row 0, narrow de-skew
// regs, reset-free datapath. Skew / a-pipeline / deskew / valid shift only on
// compute cycles (en=~w_valid) as in the original; the psum accumulators run
// freely (garbage during loads is flushed by injected zeros >= N cycles
// before any checked output).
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

   wire ld = w_valid;
   wire en = ~w_valid;

   // mesh nets
   wire [DW-1:0]   a_h    [0:N-1][0:N];
   wire [PMAX-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0]   w_v    [0:N][0:N-1];

   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign w_v[0][j] = w_data[j*DW +: DW];
      end

      // input skew: row i delayed i compute cycles (zero when !a_valid)
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_s0
            assign a_h[i][0] = din;
         end else begin : g_sn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1) sr[k] <= sr[k-1];
               end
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
               if (en) aq <= a_h[i][j];
               pq <= s;                       // free-running accumulator
            end

            assign w_v[i+1][j] = wq;
            assign a_h[i][j+1] = aq;
            assign psum_v[i+1][j] = PMAX'($signed(pq));
         end
      end

      // output de-skew: column j delayed N-1-j compute cycles, narrow regs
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

   // valid pipeline (only reset state in the design)
   reg [LAT-1:0] vpipe;
   always @(posedge clk or posedge rst) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
