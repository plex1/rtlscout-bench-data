// Weight-stationary systolic matmul tile (TPU MXU style) - v4.
// The partial-sum chain is kept in carry-save (redundant) form: each PE adds
// its product into the (sum, carry) pair with a 3:2 compressor (2-3 gate
// levels) instead of a wide two's-complement adder. All arithmetic is exact
// modulo 2^W, and since |sum of 8 products of 8-bit signed| <= 2^17 < 2^18,
// a single W=19 bit final adder per column recovers the exact result.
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
  #(parameter DW = 8,
    parameter PSUMW = 19)
   (
    input		     clk,
    input		     rst,
    input		     ld,
    input		     en,
    input [DW-1:0]	     w_north,
    input [DW-1:0]	     a_west,
    input [PSUMW-1:0]	     s_north,
    input [PSUMW-1:0]	     c_north,
    output [DW-1:0]	     w_south,
    output reg [DW-1:0]     a_east,
    output reg [PSUMW-1:0]  s_south,
    output reg [PSUMW-1:0]  c_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire [2*DW-1:0] prod = $signed(a_west) * $signed(w);
   wire [PSUMW-1:0] p   = {{(PSUMW-2*DW){prod[2*DW-1]}}, prod};

   wire [PSUMW-1:0] s_mid, c_mid;
   csa #(.W(PSUMW)) u_csa
     (.a(s_north), .b(c_north), .c(p), .s(s_mid), .co(c_mid));

   always @(posedge clk) begin
      if (rst) begin
         w       <= {DW{1'b0}};
         a_east  <= {DW{1'b0}};
         s_south <= {PSUMW{1'b0}};
         c_south <= {PSUMW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
            a_east  <= a_west;
            s_south <= s_mid;
            c_south <= {c_mid[PSUMW-2:0], 1'b0};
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

   wire [DW-1:0]    a_h [0:N-1][0:N];
   wire [PSUMW-1:0] s_v [0:N][0:N-1];
   wire [PSUMW-1:0] c_v [0:N][0:N-1];
   wire [DW-1:0]    w_v [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign s_v[0][j] = {PSUMW{1'b0}};
         assign c_v[0][j] = {PSUMW{1'b0}};
         assign w_v[0][j] = w_top[j*DW +: DW];
         assign c_bot[j*PSUMW +: PSUMW] = s_v[N][j] + c_v[N][j];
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
               .s_north    (s_v[i][j]),
               .c_north    (c_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .s_south    (s_v[i+1][j]),
               .c_south    (c_v[i+1][j]));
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
