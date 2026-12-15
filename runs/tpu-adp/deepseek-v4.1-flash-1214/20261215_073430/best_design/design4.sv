// Variant 4: fused MAC expression (encourage alumacc/maccmap), tighter
// per-row accumulator widths, no datapath resets.
module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input clk,
    input rst,
    input w_valid,
    input [N*DW-1:0] w_data,
    input a_valid,
    input [N*DW-1:0] a_data,
    output c_valid,
    output [N*ACCW-1:0] c_data
    );

   localparam LAT = 2*N - 1;
   localparam OW  = 19;
   localparam EW  = ACCW - OW;

   wire ld = w_valid;
   wire en = ~w_valid;

   // weight shift chains
   wire [N*DW-1:0] wq [0:N-1];
   genvar i, j, k;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_wcol
         reg [N*DW-1:0] q;
         always @(posedge clk) begin
            if (ld) q <= {q[(N-1)*DW-1:0], w_data[j*DW +: DW]};
         end
         assign wq[j] = q;
      end
   endgenerate

   // activation skew + east pipeline
   wire [N*DW-1:0] ah [0:N-1];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_arow
         localparam L = i + N;
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         reg  [(L-1)*DW-1:0] qr;
         always @(posedge clk) begin
            if (en) qr <= {qr[(L-2)*DW-1:0], din};
         end
         wire [L*DW-1:0] q = {qr, din};
         for (j = 0; j < N; j = j + 1) begin : g_tap
            assign ah[i][j*DW +: DW] = q[(i+j)*DW +: DW];
         end
      end
   endgenerate

   // accumulate (north -> south) and output de-skew
   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         localparam D = N - 1 - j;
         wire [OW-1:0] pv [0:N-1];
         for (i = 0; i < N; i = i + 1) begin : g_row
            // widths: 16,17,17,18,18,18,18,19
            localparam W = (i == 0) ? 16 : (i == 1) ? 17 : (i == 2) ? 17 :
                           (i < 7) ? 18 : 19;
            localparam WP = (i <= 1) ? 16 : (i == 2) ? 17 : (i <= 6) ? 18 : 19;
            wire signed [DW-1:0] av = ah[i][j*DW +: DW];
            wire signed [DW-1:0] wv = wq[j][i*DW +: DW];
            wire signed [W-1:0]  pin;
            if (i == 0) begin : g_zero
               assign pin = {W{1'b0}};
            end
            else begin : g_chain
               assign pin = {{(W-WP){pv[i-1][WP-1]}}, pv[i-1][WP-1:0]};
            end
            reg signed [W-1:0] pr;
            always @(posedge clk) begin
               if (en) pr <= pin + av * wv;
            end
            assign pv[i] = {{(OW-W){pr[W-1]}}, pr};
         end

         // de-skew
         wire [OW-1:0] dq [0:D];
         assign dq[0] = pv[N-1];
         for (k = 0; k < D; k = k + 1) begin : g_stage
            reg [OW-1:0] r;
            always @(posedge clk) begin
               if (en) r <= dq[k];
            end
            assign dq[k+1] = r;
         end
         assign c_data[j*ACCW +: ACCW] = {{EW{dq[D][OW-1]}}, dq[D]};
      end
   endgenerate

   // valid pipeline
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
