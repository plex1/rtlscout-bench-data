module tpu_pe_v6b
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
         wire [DW:0] low = neg ? ~mag : mag;
         wire s = low[DW];
         assign brow[g] = ({10'b0, low} << (2*g)) |
                          ({18'b0, ~s}  << (2*g+9));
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

module tb;
  reg clk=0, rst=1, ld=0, en=1;
  reg [7:0] w_north=0, a_west=0;
  reg [18:0] ps=0, pc=0;
  wire [7:0] ws5, ae5;
  wire [18:0] ss5, sc5;
  wire [7:0] ws6, ae6;
  wire [18:0] ss6, sc6;

  tpu_pe_v5 p5(.clk(clk),.rst(rst),.ld(ld),.en(en),.w_north(w_north),.a_west(a_west),
    .psum_s_north(ps),.psum_c_north(pc),.w_south(ws5),.a_east(ae5),
    .psum_s_south(ss5),.psum_c_south(sc5));
  tpu_pe_v6b p6(.clk(clk),.rst(rst),.ld(ld),.en(en),.w_north(w_north),.a_west(a_west),
    .psum_s_north(ps),.psum_c_north(pc),.w_south(ws6),.a_east(ae6),
    .psum_s_south(ss6),.psum_c_south(sc6));

  always #5 clk=~clk;
  integer i;
  initial begin
    repeat(2) @(negedge clk); rst=0;
    for (i=0;i<2000;i=i+1) begin
      @(negedge clk);
      w_north = $random; a_west = $random; ps = $random; pc = $random;
      ld = (i%7==0);
      #1;
      // compressed PE differs from exact PE by +0x75600 (mod 2^19) per PE
      if ((ss5+sc5) !== ((ss6+sc6 - 19'h75600) & 19'h7FFFF)) begin
        $display("MISMATCH i=%0d w=%h a=%h ps=%h pc=%h v5=%h v6=%h",i,w_north,a_west,ps,pc,ss5+sc5,(ss6+sc6-19'h75600)&19'h7FFFF);
        $finish;
      end
    end
    $display("PE MATCH");
    $finish;
  end
endmodule
