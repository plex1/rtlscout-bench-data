// Optimized weight-stationary systolic matmul tile (8x8, 8-bit signed operands)
// Cycle-accurate with the logikbench tpu reference.
//
// Optimizations vs reference:
//   - accumulator width reduced from ACCW(32) to 2*DW+3 (19) bits; the true
//     partial sums fit (max |sum| = N * 2^(2*DW-2) = 2^17), sign-extended at
//     the output only.
//   - no unused a_east register in the last column (input skew + east chain
//     merged into one per-row shift register with taps).
//   - flat generate structure, per-register enables only where required.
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
   localparam PW  = 2*DW + 3;  // 19 bit partial sum width
   localparam EW  = ACCW - PW;

   wire ld = w_valid;
   wire en = ~w_valid;

   //--------------------------------------------------------------------
   // weight shift chains (one per column, shifting south)
   //--------------------------------------------------------------------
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

   //--------------------------------------------------------------------
   // activation skew (row i delayed i) + eastward pipeline (7 hops)
   // ah[i][j*DW +: DW] is the a_west input of PE(i,j)
   //--------------------------------------------------------------------
   wire [N*DW-1:0] ah [0:N-1];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_arow
         localparam L = i + N;
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         reg  [(L-1)*DW-1:0] qr;
         always @(posedge clk) begin
            if (rst) qr <= {((L-1)*DW){1'b0}};
            else if (en) qr <= {qr[(L-2)*DW-1:0], din};
         end
         wire [L*DW-1:0] q = {qr, din};
         for (j = 0; j < N; j = j + 1) begin : g_tap
            assign ah[i][j*DW +: DW] = q[(i+j)*DW +: DW];
         end
      end
   endgenerate

   //--------------------------------------------------------------------
   // accumulate (north -> south) and output de-skew
   //--------------------------------------------------------------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         localparam D = N - 1 - j;
         wire [N*PW-1:0] pv;
         for (i = 0; i < N; i = i + 1) begin : g_row
            wire [DW-1:0] av = ah[i][j*DW +: DW];
            wire [DW-1:0] wv = wq[j][i*DW +: DW];
            wire [2*DW-1:0] prod = $signed(av) * $signed(wv);
            wire [PW-1:0] prodx = {{(PW-2*DW){prod[2*DW-1]}}, prod};
            wire [PW-1:0] pin;
            if (i == 0) begin : g_zero
               assign pin = {PW{1'b0}};
            end
            else begin : g_chain
               assign pin = pv[(i-1)*PW +: PW];
            end
            reg [PW-1:0] pr;
            always @(posedge clk) begin
               if (rst) pr <= {PW{1'b0}};
               else if (en) pr <= pin + prodx;
            end
            assign pv[i*PW +: PW] = pr;
         end

         // de-skew column j by D = N-1-j compute cycles
         wire [PW-1:0] dq [0:D];
         assign dq[0] = pv[(N-1)*PW +: PW];
         for (k = 0; k < D; k = k + 1) begin : g_stage
            reg [PW-1:0] r;
            always @(posedge clk) begin
               if (rst) r <= {PW{1'b0}};
               else if (en) r <= dq[k];
            end
            assign dq[k+1] = r;
         end
         assign c_data[j*ACCW +: ACCW] = {{EW{dq[D][PW-1]}}, dq[D]};
      end
   endgenerate

   //--------------------------------------------------------------------
   // valid pipeline
   //--------------------------------------------------------------------
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
