// Variant 2: broadcast A per row (uniform delay i+7), no east hops, no deskew.
// Narrow per-row accumulator widths.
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

   localparam LAT = 2*N - 1;   // 15
   localparam OW  = 2*DW + 3;  // 19 bit final width
   localparam EW  = ACCW - OW;

   wire ld = w_valid;
   wire en = ~w_valid;

   // weight shift chains (one per column, shifting south)
   wire [N*DW-1:0] wq [0:N-1];
   genvar i, j, k;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_wcol
         reg [N*DW-1:0] q;
         always @(posedge clk) begin
            if (rst) q <= {(N*DW){1'b0}};
            else if (ld) q <= {q[(N-1)*DW-1:0], w_data[j*DW +: DW]};
         end
         assign wq[j] = q;
      end
   endgenerate

   // activation delay: row i delayed (i + N - 1) cycles, broadcast to all columns
   wire [N*DW-1:0] aval;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_arow
         localparam L = i + N - 1;
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         reg  [L*DW-1:0] qr;
         always @(posedge clk) begin
            if (rst) qr <= {(L*DW){1'b0}};
            else if (en) qr <= {qr[(L-1)*DW-1:0], din};
         end
         assign aval[i*DW +: DW] = qr[(L-1)*DW +: DW];
      end
   endgenerate

   // accumulate (north -> south); result at edge m+15 for all columns
   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         wire [OW-1:0] pv [0:N-1];
         for (i = 0; i < N; i = i + 1) begin : g_row
            localparam W  = 2*DW + $clog2(i+1);   // 16,17,18,18,19,19,19,19
            localparam WP = 2*DW + $clog2(i);
            wire [DW-1:0] av = aval[i*DW +: DW];
            wire [DW-1:0] wv = wq[j][i*DW +: DW];
            wire [2*DW-1:0] prod = $signed(av) * $signed(wv);
            wire [W-1:0] prodx = {{(W-2*DW){prod[2*DW-1]}}, prod};
            wire [W-1:0] pin;
            if (i == 0) begin : g_zero
               assign pin = {W{1'b0}};
            end
            else begin : g_chain
               assign pin = {{(W-WP){pv[i-1][WP-1]}}, pv[i-1][WP-1:0]};
            end
            reg [W-1:0] pr;
            always @(posedge clk) begin
               if (rst) pr <= {W{1'b0}};
               else if (en) pr <= pin + prodx;
            end
            assign pv[i] = {{(OW-W){pr[W-1]}}, pr};
         end
         assign c_data[j*ACCW +: ACCW] = {{EW{pv[N-1][OW-1]}}, pv[N-1]};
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
