module debug_tb;
  reg [15:0] a,b; wire [15:0] y;
  fp_mul_e5f10 d(.a(a),.b(b),.y(y));
  initial begin
    a=16d512; b=16d5119; #1;
    $display("a=%h b=%h y=%h",a,b,y);
    $display("na=%b m_a=%b lz_a=%d", d.na, d.m_a_n, d.lz_a);
    $display("nb=%b m_b=%b lz_b=%d", d.nb, d.m_b_n, d.lz_b);
    $display("prod=%h exp_sum=%d base=%d under=%b", d.prod, d.exp_sum, d.base, d.underflow);
    $display("total_shift=%d sub_shifted=%h frac_sub=%h round_s=%b", d.total_shift, d.sub_shifted, d.frac_sub, d.round_s);
    a=16d1; b=16d14337; #1;
    $display("a=%h b=%h y=%h",a,b,y);
    $display("na=%b m_a=%b lz_a=%d", d.na, d.m_a_n, d.lz_a);
    $display("nb=%b m_b=%b lz_b=%d", d.nb, d.m_b_n, d.lz_b);
    $display("prod=%h exp_sum=%d base=%d under=%b", d.prod, d.exp_sum, d.base, d.underflow);
    $display("total_shift=%d sub_shifted=%h frac_sub=%h round_s=%b", d.total_shift, d.sub_shifted, d.frac_sub, d.round_s);
    $finish;
  end
endmodule