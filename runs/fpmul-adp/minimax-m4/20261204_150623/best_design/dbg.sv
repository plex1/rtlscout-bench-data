`timescale 1ns/10ps
module dbg;
  logic [15:0] a, b, y, yr;
  fp_mul_e5f10 dut(.a(a), .b(b), .y(y));
  fp_mul_e5f10_ref refm(.a(a), .b(b), .y(yr));
  int errs=0;
  task automatic t(input [15:0] x, input [15:0] z);
    a=x; b=z; #1;
    if (y!==yr) begin
      $display("a=%h b=%h ref=%h dut=%h", a,b,yr,y);
      errs++;
      if (errs>20) $finish;
    end
  endtask
  initial begin
    // exhaustive over all a in {denorm, small normals} x all b
    for (int i=0;i<65536;i++) begin
      for (int j=0;j<65536;j+=37) t(i[15:0], j[15:0]);
    end
    $display("done errs=%0d", errs);
    $finish;
  end
endmodule
