// Weight-stationary systolic matmul tile (TPU MXU style) - optimized v2.
//  * low 16 bits of a signed 8x8 product == unsigned 8x8 product (mod 2^16),
//    so the multiplier can be a plain unsigned multiply (no sign-extension logic)
//  * accumulator width per row is sized to the worst-case partial-sum magnitude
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

   localparam PW = 2*DW;   // product width

   reg [DW-1:0] w;
   assign w_south = w;

   // unsigned multiply; the low 2*DW bits are identical to the signed product
   wire [PW-1:0] prod = a_west * w;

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
            psum_south <= $signed(psum_north) + $signed(prod);
         end
      end
   end

endmodule

module tpu_array
  #(parameter N = 8,
    parameter DW = 8)
   (
    input		    clk,
    input		    rst,
    input		    ld,
    input		    en,
    input [N*DW-1:0]	    w_top,
    input [N*DW-1:0]	    a_left,
    output [N*19-1:0]	    c_bot
    );

   // per-row accumulator width: sum of (i+1) products, |p| <= 2^(2*DW-1)
   function integer pw;
      input integer row;
      integer k;
      begin
         k = 1;
         pw = 2*DW;
         while (k < 2*(row+1)) begin
            k = k * 2;
            pw = pw + 1;
         end
      end
   endfunction

   wire [DW-1:0]  a_h    [0:N-1][0:N];
   wire [18:0]    psum_v [0:N][0:N-1];
   wire [DW-1:0]  w_v    [0:N][0:N-1];

   genvar	   i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_west
         assign a_h[i][0] = a_left[i*DW +: DW];
      end
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign psum_v[0][j] = 19'd0;
         assign w_v[0][j]    = w_top[j*DW +: DW];
         assign c_bot[j*19 +: 19] = psum_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .PSUMW(pw(i))) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_west     (a_h[i][j]),
               .psum_north (psum_v[i][j][pw(i)-1:0]),
               .w_south    (w_v[i+1][j]),
               .a_east     (a_h[i][j+1]),
               .psum_south (psum_v[i+1][j][pw(i)-1:0]));
            if (pw(i) < 19) begin : g_ext
               assign psum_v[i+1][j][18:pw(i)] =
                 {(19-pw(i)){psum_v[i+1][j][pw(i)-1]}};
            end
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
   tpu_array #(.N(N), .DW(DW)) u_array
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
