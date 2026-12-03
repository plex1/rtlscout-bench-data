// Weight-stationary systolic matmul tile (TPU MXU style) - v3.
// Same cycle-exact behavior as the reference, but the per-PE accumulator
// adder is a structural Sklansky parallel-prefix adder instead of the
// default (ripple) techmap, and the partial-sum width is narrowed to the
// worst-case magnitude (19 bits for 8 products of 8-bit signed operands).
module sky_add
  #(parameter W = 19)
   (
    input  wire [W-1:0] a,
    input  wire [W-1:0] b,
    output wire [W-1:0] s
    );

   localparam M = $clog2(W);

   wire [W-1:0] g = a & b;
   wire [W-1:0] p = a ^ b;

   wire [(M+1)*W-1:0] GT;
   wire [(M+1)*W-1:0] PT;

   assign GT[W-1:0] = g;
   assign PT[W-1:0] = p;

   genvar l, k, i;
   generate
      for (l = 1; l <= M; l = l + 1) begin : lv
         for (k = 0; k < (1 << (M-l)); k = k + 1) begin : gp
            for (i = 0; i < (1 << (l-1)); i = i + 1) begin : bt
               if (k*(1<<l) + i < W) begin : wh
                  assign GT[l*W + k*(1<<l) + i] = GT[(l-1)*W + k*(1<<l) + i];
                  assign PT[l*W + k*(1<<l) + i] = PT[(l-1)*W + k*(1<<l) + i];
               end
               if (k*(1<<l) + (1<<(l-1)) + i < W) begin : bk
                  assign GT[l*W + k*(1<<l) + (1<<(l-1)) + i] =
                    GT[(l-1)*W + k*(1<<l) + (1<<(l-1)) + i] |
                    (PT[(l-1)*W + k*(1<<l) + (1<<(l-1)) + i] &
                     GT[(l-1)*W + k*(1<<l) + (1<<(l-1)) - 1]);
                  assign PT[l*W + k*(1<<l) + (1<<(l-1)) + i] =
                    PT[(l-1)*W + k*(1<<l) + (1<<(l-1)) + i] &
                    PT[(l-1)*W + k*(1<<l) + (1<<(l-1)) - 1];
               end
            end
         end
      end
   endgenerate

   wire [W-1:0] GO = GT[M*W +: W];

   assign s = p ^ {GO[W-2:0], 1'b0};

endmodule

module tpu_pe
  #(parameter DW = 8,
    parameter PSUMW = 19)
   (
    input		     clk,
    input		     rst,
    input		     ld,
    input		     en,
    input [DW-1:0]	     w_north,
    input [DW-1:0]	     a_west,
    input [PSUMW-1:0]	     psum_north,
    output [DW-1:0]	     w_south,
    output reg [DW-1:0]     a_east,
    output reg [PSUMW-1:0]  psum_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire [2*DW-1:0] prod = $signed(a_west) * $signed(w);

   wire [PSUMW-1:0] psum_next;
   sky_add #(.W(PSUMW)) u_add
     (.a(psum_north),
      .b({{(PSUMW-2*DW){prod[2*DW-1]}}, prod}),
      .s(psum_next));

   always @(posedge clk) begin
      if (rst) begin
         w          <= {DW{1'b0}};
         a_east     <= {DW{1'b0}};
         psum_south <= {PSUMW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
            a_east     <= a_west;
            psum_south <= psum_next;
         end
      end
   end

endmodule

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter PSUMW = 19)
   (
    input		    clk,
    input		    rst,
    input		    ld,
    input		    en,
    input [N*DW-1:0]	    w_top,
    input [N*DW-1:0]	    a_left,
    output [N*PSUMW-1:0]   c_bot
    );

   wire [DW-1:0]    a_h    [0:N-1][0:N];
   wire [PSUMW-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0]    w_v    [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign psum_v[0][j] = {PSUMW{1'b0}};
         assign w_v[0][j]    = w_top[j*DW +: DW];
         assign c_bot[j*PSUMW +: PSUMW] = psum_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .PSUMW(PSUMW)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .psum_north (psum_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .psum_south (psum_v[i+1][j]));
         end
      end
   endgenerate

endmodule

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input		    clk,
    input		    rst,
    input		    w_valid,
    input [N*DW-1:0]	    w_data,
    input		    a_valid,
    input [N*DW-1:0]	    a_data,
    output		    c_valid,
    output [N*ACCW-1:0]    c_data
    );

   localparam LAT    = 2*N - 1;
   localparam PSUMW  = 19;
   localparam EXT    = ACCW - PSUMW;

   wire	ld = w_valid;
   wire	en = ~w_valid;

   // input skew
   wire [N*DW-1:0] a_left;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_skew0
            assign a_left[i*DW +: DW] = din;
         end
         else begin : g_skewn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < i; k = k + 1)
                    sr[k] <= {DW{1'b0}};
               end
               else if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1)
                    sr[k] <= sr[k-1];
               end
            end
            assign a_left[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   wire [N*PSUMW-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .PSUMW(PSUMW)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .c_bot(c_bot));

   // output de-skew
   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [PSUMW-1:0] cin = c_bot[j*PSUMW +: PSUMW];
         if (D == 0) begin : g_deskew0
            assign c_data[j*ACCW +: ACCW] = {{EXT{cin[PSUMW-1]}}, cin};
         end
         else begin : g_deskewn
            reg [PSUMW-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < D; k = k + 1)
                    dr[k] <= {PSUMW{1'b0}};
               end
               else if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] = {{EXT{dr[D-1][PSUMW-1]}}, dr[D-1]};
         end
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)
        vpipe <= {LAT{1'b0}};
      else if (en)
        vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
