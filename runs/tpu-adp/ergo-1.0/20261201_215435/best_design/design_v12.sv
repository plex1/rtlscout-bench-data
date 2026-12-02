//#############################################################################
// TPU MXU, N=8, DW=8. SIMD dot-product microarchitecture.
//
// All 8 bytes of an activation row arrive together, so each output column is
// computed by 8 parallel multipliers followed by a 3-level pipelined adder
// tree. There is no input skew, no horizontal activation pipeline and no
// vertical psum pipeline. A shared input delay line sets the exact 15-cycle
// latency; all state advances only when en (=~w_valid), preserving stalls.
//#############################################################################

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input	clk,
    input	rst,
    input	w_valid,
    input [N*DW-1:0]	w_data,
    input	a_valid,
    input [N*DW-1:0]	a_data,
    output		c_valid,
    output [N*ACCW-1:0]	c_data
    );

   localparam LAT = 2*N - 1;
   localparam PW = 19;
   // Input delay: acceptance -> product reg is D cycles; tree adds 3 more.
   localparam D = 10;

   wire	      ld = w_valid;
   wire	      en = ~w_valid;

   //##########################################################################
   // Weight storage: per-column shift registers, loaded from the top.
   //##########################################################################
   wire [DW-1:0] w_v [0:N][0:N-1];
   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_wedge
         assign w_v[0][j] = w_data[j*DW +: DW];
      end
      for (i = 0; i < N; i = i + 1) begin : g_wrow
         for (j = 0; j < N; j = j + 1) begin : g_wcol
            reg [DW-1:0] w;
            always @(posedge clk) begin
               if (rst)
                 w <= {DW{1'b0}};
               else if (ld)
                 w <= w_v[i][j];
            end
            assign w_v[i+1][j] = w;
         end
      end
   endgenerate

   //##########################################################################
   // Shared input delay line (D cycles) for the activation row.
   //##########################################################################
   reg [N*DW-1:0] dline [0:D-1];
   integer dk;
   always @(posedge clk) begin
      if (rst) begin
         for (dk = 0; dk < D; dk = dk + 1)
           dline[dk] <= {N*DW{1'b0}};
      end
      else if (en) begin
         dline[0] <= a_valid ? a_data : {N*DW{1'b0}};
         for (dk = 1; dk < D; dk = dk + 1)
           dline[dk] <= dline[dk-1];
      end
   end
   wire [N*DW-1:0] a_row = dline[D-1];

   //##########################################################################
   // 64 parallel product registers.
   //##########################################################################
   wire signed [2*DW-1:0] prod_reg [0:N-1][0:N-1];
   generate
      for (i = 0; i < N; i = i + 1) begin : g_prow
         for (j = 0; j < N; j = j + 1) begin : g_pcol
            reg signed [2*DW-1:0] pr;
            always @(posedge clk) begin
               if (rst)
                 pr <= {2*DW{1'b0}};
               else if (en)
                 pr <= $signed(a_row[i*DW +: DW]) * $signed(w_v[i+1][j]);
            end
            assign prod_reg[i][j] = pr;
         end
      end
   endgenerate

   //##########################################################################
   // Per-column pipelined adder tree: 8 x 16-bit -> 19-bit sum.
   //##########################################################################
   generate
      for (j = 0; j < N; j = j + 1) begin : g_tree
         // Level 1: four 17-bit sums
         reg signed [16:0] l1 [0:3];
         // Level 2: two 18-bit sums
         reg signed [17:0] l2 [0:1];
         // Level 3: one 19-bit sum
         reg signed [18:0] l3;
         integer t;
         always @(posedge clk) begin
            if (rst) begin
               for (t = 0; t < 4; t = t + 1)
                 l1[t] <= 17'sd0;
               l2[0] <= 18'sd0;
               l2[1] <= 18'sd0;
               l3    <= 19'sd0;
            end
            else if (en) begin
               for (t = 0; t < 4; t = t + 1)
                 l1[t] <= prod_reg[2*t][j] + prod_reg[2*t+1][j];
               l2[0] <= l1[0] + l1[1];
               l2[1] <= l1[2] + l1[3];
               l3    <= l2[0] + l2[1];
            end
         end
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-PW){l3[PW-1]}}, l3};
      end
   endgenerate

   //##########################################################################
   // Valid pipeline: c_valid is a_valid delayed LAT compute cycles.
   //##########################################################################
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)
        vpipe <= {LAT{1'b0}};
      else if (en)
        vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule