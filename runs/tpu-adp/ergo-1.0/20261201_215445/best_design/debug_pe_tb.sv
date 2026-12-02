`timescale 1ns/1ps
module tb;
  reg clk=0, rst=1, ld=0, en=1;
  reg [7:0] w_north=0, a_west=0;
  reg [18:0] ps=0, pc=0;
  wire [7:0] ws5, ws6, ae5, ae6;
  wire [18:0] ss5, sc5, ss6, sc6;

  tpu_pe_v5 p5(.clk(clk),.rst(rst),.ld(ld),.en(en),.w_north(w_north),.a_west(a_west),
    .psum_s_north(ps),.psum_c_north(pc),.w_south(ws5),.a_east(ae5),
    .psum_s_south(ss5),.psum_c_south(sc5));
  tpu_pe_v6 p6(.clk(clk),.rst(rst),.ld(ld),.en(en),.w_north(w_north),.a_west(a_west),
    .psum_s_north(ps),.psum_c_north(pc),.w_south(ws6),.a_east(ae6),
    .psum_s_south(ss6),.psum_c_south(sc6));

  always #5 clk=~clk;
  integer i;
  initial begin
    repeat(2) @(negedge clk); rst=0;
    for (i=0;i<200;i=i+1) begin
      @(negedge clk);
      w_north = $random; a_west = $random; ps = $random; pc = $random;
      ld = (i%7==0);
      #1;
      if ((ss5+sc5) !== (ss6+sc6)) begin
        $display("MISMATCH i=%0d w=%h a=%h ps=%h pc=%h v5=%h v6=%h",i,w_north,a_west,ps,pc,ss5+sc5,ss6+sc6);
        $finish;
      end
    end
    $display("PE MATCH");
    $finish;
  end
endmodule
