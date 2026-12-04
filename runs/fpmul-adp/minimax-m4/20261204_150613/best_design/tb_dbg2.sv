module tb_dbg2;
  logic [15:0] a, b; wire [15:0] y;
  dbg d (.a(a), .b(b), .y(y));
  logic [15:0] ra, rb, yref;
  fp_mul_e5f10_ref refm (.a(ra), .b(rb), .y(yref));
  int errs = 0;
  initial begin
    a = 16'h0001; b = 16'h3801;
    #1;
    $display("a=%h b=%h  y=%h  normal=%b s=%0d lz=%0d sum=%0d g=%b st=%b rup=%b m=%b frac=%b cn=%b cs=%b",
             a, b, y, y[15], y[14:10], y[9:5], y[4:0], y[3], y[2], y[1], y[0]);
    $display("raw: %b", y);
    for (int k = 0; k < 200000; k++) begin
      ra = $random; rb = $random;
      a = ra; b = rb; #1;
      if (y[0] !== yref[0]) errs++;
    end
    $display("errs=%0d", errs);
  end
endmodule
