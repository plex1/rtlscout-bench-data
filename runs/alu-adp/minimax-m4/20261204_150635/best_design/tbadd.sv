`timescale 1ns/1ps
module tbadd;
  logic [35:0] a, b, s; logic co;
  add_prefix #(.W(36)) dut (.a(a), .b(b), .s(s), .co(co));
  logic [36:0] exp;
  int bad = 0;
  initial begin
    for (int i = 0; i < 200000; i++) begin
      a = $urandom; a = {a, $urandom}; a = a[35:0];
      b = $urandom; b = {b, $urandom}; b = b[35:0];
      #1;
      exp = {1'b0, a} + {1'b0, b};
      if (s !== exp[35:0] || co !== exp[36]) begin
        bad++;
        if (bad < 5) $display("MISMATCH a=%h b=%h s=%h co=%b exp=%h", a, b, s, co, exp);
      end
    end
    $display("prefix adder mismatches = %0d", bad);
    $finish;
  end
endmodule
