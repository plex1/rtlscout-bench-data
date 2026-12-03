// Weight-stationary systolic matmul tile (TPU MXU style) - v6.
//
// Key idea vs. the reference: the partial-sum chain is carry-save AND the
// local product is registered before it is added, one row further south
// ("product retiming"). The product A[m][i]*B[i][j] is computed in PE(i,j)
// (cycle t) and added into the carry-save accumulator in PE(i+1,j) (cycle
// t+1), which belongs to the same result row m -- the cycle behaviour is
// therefore identical to the reference. This removes the wide adder from the
// multiplier's critical path: the PE now has two short pipeline stages
// (FF -> mult -> FF  and  FF -> CSA -> FF) instead of one long one.
// Rows 0/1 need no adder at all (their accumulators are still empty), and the
// last row's product is folded in at the column output.
module csa
  #(parameter W = 19)
   (
    input  wire [W-1:0] a,
    input  wire [W-1:0] b,
    input  wire [W-1:0] c,
    output wire [W-1:0] s,
    output wire [W-1:0] co
    );
   assign s  = a ^ b ^ c;
   assign co = (a & b) | (a & c) | (b & c);
endmodule

module tpu_pe
  #(parameter DW     = 8,
    parameter PSUMW  = 19,
    parameter MODE   = 2,   // 0 = top row, 1 = second row, 2 = full PE
    parameter HAS_AE = 1)
   (
    input		    clk,
    input		    rst,
    input		    ld,
    input		    en,
    input [DW-1:0]	    w_north,
    input [DW-1:0]	    a_west,
    input [PSUMW-1:0]	    s_north,
    input [PSUMW-1:0]	    c_north,
    input [2*DW-1:0]	    p_north,   // registered product from the row above
    output [DW-1:0]	    w_south,
    output [DW-1:0]	    a_east,
    output [PSUMW-1:0]	    s_south,
    output [PSUMW-1:0]	    c_south,
    output reg [2*DW-1:0]   p_south    // this PE's product, registered
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire [2*DW-1:0] prod = $signed(a_west) * $signed(w);

   generate
      // full PE: carry-save add of (sum, carry, delayed product)
      if (MODE == 2) begin : g_full
         wire [PSUMW-1:0] pext =
           {{(PSUMW-2*DW){p_north[2*DW-1]}}, p_north};
         wire [PSUMW-1:0] smid, cmid;
         csa #(.W(PSUMW)) u_csa
           (.a(s_north), .b(c_north), .c(pext), .s(smid), .co(cmid));
         reg [PSUMW-1:0] sr, cr;
         always @(posedge clk) begin
            if (rst) begin
               sr <= {PSUMW{1'b0}};
               cr <= {PSUMW{1'b0}};
            end
            else if (en) begin
               sr <= smid;
               cr <= {cmid[PSUMW-2:0], 1'b0};
            end
         end
         assign s_south = sr;
         assign c_south = cr;
      end
      // second row: accumulator still empty, so the "adder" is a wire
      else if (MODE == 1) begin : g_r1
         reg [PSUMW-1:0] sr;
         always @(posedge clk) begin
            if (rst)
              sr <= {PSUMW{1'b0}};
            else if (en)
              sr <= {{(PSUMW-2*DW){p_north[2*DW-1]}}, p_north};
         end
         assign s_south = sr;
         assign c_south = {PSUMW{1'b0}};
      end
      // top row: nothing to accumulate
      else begin : g_r0
         assign s_south = {PSUMW{1'b0}};
         assign c_south = {PSUMW{1'b0}};
      end
   endgenerate

   // activation flows west -> east
   generate
      if (HAS_AE) begin : g_ae
         reg [DW-1:0] ae;
         always @(posedge clk) begin
            if (rst)
              ae <= {DW{1'b0}};
            else if (en)
              ae <= a_west;
         end
         assign a_east = ae;
      end
      else begin : g_nae
         assign a_east = {DW{1'b0}};
      end
   endgenerate

   always @(posedge clk) begin
      if (rst) begin
         w       <= {DW{1'b0}};
         p_south <= {(2*DW){1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en)
           p_south <= prod;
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

   wire [DW-1:0]     a_h [0:N-1][0:N];
   wire [PSUMW-1:0]  s_v [0:N][0:N-1];
   wire [PSUMW-1:0]  c_v [0:N][0:N-1];
   wire [2*DW-1:0]   p_v [0:N][0:N-1];
   wire [DW-1:0]     w_v [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign s_v[0][j] = {PSUMW{1'b0}};
         assign c_v[0][j] = {PSUMW{1'b0}};
         assign p_v[0][j] = {(2*DW){1'b0}};
         assign w_v[0][j] = w_top[j*DW +: DW];

         // column output: fold in the last row's registered product
         wire [PSUMW-1:0] pext =
           {{(PSUMW-2*DW){p_v[N][j][2*DW-1]}}, p_v[N][j]};
         wire [PSUMW-1:0] s2, c2;
         csa #(.W(PSUMW)) u_ocsa
           (.a(s_v[N][j]), .b(c_v[N][j]), .c(pext), .s(s2), .co(c2));
         assign c_bot[j*PSUMW +: PSUMW] = s2 + {c2[PSUMW-2:0], 1'b0};
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe
              #(.DW(DW), .PSUMW(PSUMW),
                .MODE(i == 0 ? 0 : (i == 1 ? 1 : 2)),
                .HAS_AE(j != N-1))
              u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .s_north    (s_v[i][j]),
               .c_north    (c_v[i][j]),
               .p_north    (p_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .s_south    (s_v[i+1][j]),
               .c_south    (c_v[i+1][j]),
               .p_south    (p_v[i+1][j]));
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
         wire [DW-1:0] din = a_data[i*DW +: DW] & {DW{a_valid}};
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
