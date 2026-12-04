module tb_dbg3;
  logic [15:0] a, b; wire [15:0] y; wire [15:0] yref;
  fp_mul_e5f10 dut (.a(a), .b(b), .y(y));
  fp_mul_e5f10_ref refm (.a(a), .b(rb_), .y(yref));
  logic [15:0] rb_;
  initial begin
    a = 16'd23040; b = 16'd56942; rb_ = b;
    #1;
    $display("a=%h b=%h y=%h yref=%h", a, b, y, yref);
    $display("ea=%0d eb=%0d fa=%h fb=%h", dut.ea, dut.eb, dut.fa, dut.fb);
    $display("prod=%h lz=%0d sum=%0d normal=%b s=%0d", dut.prod, dut.lz, dut.sum, dut.normal, dut.s);
    $display("E8=%0d ovf_a=%b ovf_b=%b carry_n=%b carry_s=%b m=%h", dut.E8, dut.ovf_a, dut.ovf_b, dut.carry_n, dut.carry_s, dut.m);
    $display("exp_y=%0d frac_y=%h", dut.exp_y, dut.frac_y);
  end
endmodule
