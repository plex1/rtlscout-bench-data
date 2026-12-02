module tpu_pe_v5
  #(parameter DW = 8,
    parameter ACCW = 19)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [DW-1:0]	  w_north,
    input [DW-1:0]	  a_west,
    input [ACCW-1:0]	  psum_s_north,
    input [ACCW-1:0]	  psum_c_north,
    output [DW-1:0]	  w_south,
    output reg [DW-1:0]	  a_east,
    output reg [ACCW-1:0] psum_s_south,
    output reg [ACCW-1:0] psum_c_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   wire [ACCW-1:0] brow [0:3];
   wire [3:0]      bneg;
   genvar g;
   generate
      for (g = 0; g < 4; g = g + 1) begin : g_booth
         wire b2 = w[2*g+1];
         wire b1 = w[2*g];
         wire b0 = (g == 0) ? 1'b0 : w[2*g-1];
         wire one = b1 ^ b0;
         wire two = ~(b1 ^ b0) & (b2 ^ b1);
         wire neg = b2 & ~(b1 & b0);
         wire [DW:0] mag = one ? {a_west[DW-1], a_west} :
                           two ? {a_west, 1'b0} : {(DW+1){1'b0}};
         wire [ACCW-1:0] base = {{(ACCW-DW-1){mag[DW]}}, mag} << (2*g);
         localparam [ACCW-1:0] LOWMASK = ({{(ACCW-1){1'b0}},1'b1} << (2*g)) - 1'b1;
         assign brow[g] = neg ? (~base & ~LOWMASK) : base;
         assign bneg[g] = neg;
      end
   endgenerate

   wire [ACCW-1:0] corr = {{(ACCW-7){1'b0}},
                           bneg[3], 1'b0, bneg[2], 1'b0, bneg[1], 1'b0, bneg[0]};

   function [ACCW-1:0] maj3;
      input [ACCW-1:0] x, y, z;
      begin maj3 = (x & y) | (x & z) | (y & z); end
   endfunction

   wire [ACCW-1:0] m1 = maj3(brow[0], brow[1], brow[2]);
   wire [ACCW-1:0] s1 = brow[0] ^ brow[1] ^ brow[2];
   wire [ACCW-1:0] c1 = {m1[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m2 = maj3(brow[3], psum_s_north, psum_c_north);
   wire [ACCW-1:0] s2 = brow[3] ^ psum_s_north ^ psum_c_north;
   wire [ACCW-1:0] c2 = {m2[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m3 = maj3(s1, c1, s2);
   wire [ACCW-1:0] s3 = s1 ^ c1 ^ s2;
   wire [ACCW-1:0] c3 = {m3[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m4 = maj3(s3, c3, c2);
   wire [ACCW-1:0] s4 = s3 ^ c3 ^ c2;
   wire [ACCW-1:0] c4 = {m4[ACCW-2:0], 1'b0};

   wire [ACCW-1:0] m5 = maj3(s4, c4, corr);
   wire [ACCW-1:0] s5 = s4 ^ c4 ^ corr;
   wire [ACCW-1:0] c5 = {m5[ACCW-2:0], 1'b0};

   always @(posedge clk) begin
      if (rst)
        w <= {DW{1'b0}};
      else if (ld)
        w <= w_north;
   end

   always @(posedge clk) begin
      if (en) begin
         a_east      <= a_west;
         psum_s_south <= s5;
         psum_c_south <= c5;
      end
   end

endmodule
