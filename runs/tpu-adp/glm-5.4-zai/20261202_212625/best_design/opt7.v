// Weight-stationary systolic matmul tile (TPU MXU style) - v7.
//
// Architecture: "product retiming". Each PE registers its own product and the
// accumulation happens one row south, so the critical path per cycle is either
//   FF -> multiplier -> FF            (product path)
//   FF -> 18-bit adder -> FF          (accumulate path)
// instead of FF -> multiplier -> wide adder -> FF.
//
// Timing: PE(i,j) computes prod(i,j) at cycle t+i+j (row i skew + column j
// hop) and registers it; PE(i+1,j) adds it during cycle t+i+j+1. Row 7's
// registered product is folded in at the column output, so column j's result
// is valid at cycle t+8+j exactly as in the reference; the output de-skew
// (N-1-j stages) then aligns all columns and c_valid is a_valid delayed by
// 2N-1 = 15 cycles.
//
// Widths: the accumulator entering row i holds i-1 products of |.| <= 2^15,
// so 18 bits cover every stage (max 7*16384 = 114688 < 2^17); only the final
// column sum (8 products, |.| <= 2^17) needs 19 bits.
module tpu_pe
  #(parameter DW     = 8,
    parameter AW     = 18,
    parameter MODE   = 2,   // 0 = row 0, 1 = row 1, 2 = adder row
    parameter HAS_AE = 1)
   (
    input		    clk,
    input		    ld,
    input		    en,
    input [DW-1:0]	    w_north,
    input [DW-1:0]	    a_west,
    input [AW-1:0]	    acc_north,
    input [2*DW-1:0]	    p_north,
    output [DW-1:0]	    w_south,
    output [DW-1:0]	    a_east,
    output [AW-1:0]	    acc_south,
    output reg [2*DW-1:0]   p_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire [2*DW-1:0] prod = $signed(a_west) * $signed(w);
   wire [AW-1:0]   pext = {{(AW-2*DW){p_north[2*DW-1]}}, p_north};

   generate
      if (MODE == 2) begin : g_add
         reg [AW-1:0] acc;
         always @(posedge clk)
           if (en)
             acc <= acc_north + pext;
         assign acc_south = acc;
      end
      else if (MODE == 1) begin : g_r1
         reg [AW-1:0] acc;
         always @(posedge clk)
           if (en)
             acc <= pext;
         assign acc_south = acc;
      end
      else begin : g_r0
         assign acc_south = {AW{1'b0}};
      end
   endgenerate

   generate
      if (HAS_AE) begin : g_ae
         reg [DW-1:0] ae;
         always @(posedge clk)
           if (en)
             ae <= a_west;
         assign a_east = ae;
      end
      else begin : g_nae
         assign a_east = {DW{1'b0}};
      end
   endgenerate

   always @(posedge clk) begin
      if (ld)
        w <= w_north;
      if (en)
        p_south <= prod;
   end

endmodule

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter AW = 18)
   (
    input		    clk,
    input		    ld,
    input		    en,
    input [N*DW-1:0]	    w_top,
    input [N*DW-1:0]	    a_left,
    output [N*19-1:0]	    c_bot
    );

   localparam PW = 2*DW;

   wire [DW-1:0]    a_h   [0:N-1][0:N];
   wire [AW-1:0]    acc_v [0:N][0:N-1];
   wire [PW-1:0]    p_v   [0:N][0:N-1];
   wire [DW-1:0]    w_v   [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign acc_v[0][j] = {AW{1'b0}};
         assign p_v[0][j]   = {PW{1'b0}};
         assign w_v[0][j]   = w_top[j*DW +: DW];

         // fold in the last row's registered product
         wire [18:0] pext9 = {{(19-PW){p_v[N][j][PW-1]}}, p_v[N][j]};
         assign c_bot[j*19 +: 19] = {acc_v[N][j][AW-1], acc_v[N][j]} + pext9;
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe
              #(.DW(DW), .AW(AW),
                .MODE(i == 0 ? 0 : (i == 1 ? 1 : 2)),
                .HAS_AE(j != N-1))
              u_pe
              (.clk        (clk),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .acc_north  (acc_v[i][j]),
               .p_north    (p_v[i][j]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .acc_south  (acc_v[i+1][j]),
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

   localparam LAT   = 2*N - 1;
   localparam EXT   = ACCW - 19;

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
               if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1)
                    sr[k] <= sr[k-1];
               end
            end
            assign a_left[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   wire [N*19-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW)) u_array
     (.clk(clk), .ld(ld), .en(en),
      .w_top(w_data), .a_left(a_left), .c_bot(c_bot));

   // output de-skew
   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [18:0] cin = c_bot[j*19 +: 19];
         if (D == 0) begin : g_deskew0
            assign c_data[j*ACCW +: ACCW] = {{EXT{cin[18]}}, cin};
         end
         else begin : g_deskewn
            reg [18:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] = {{EXT{dr[D-1][18]}}, dr[D-1]};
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
