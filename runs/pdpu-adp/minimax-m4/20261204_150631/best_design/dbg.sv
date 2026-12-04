module dbg;
  logic clk = 0;
  always #5 clk = ~clk;
  logic [127:0] a, b; logic [15:0] acc, r;
  pdpu_top_pipelined dut(.clk(clk), .operands_a(a), .operands_b(b), .acc(acc), .result_o(r));
  initial begin
    a = '0; b = '0; acc = 16'h0000;
    // apply a single nonzero lane: a=0x40 (=1.0) on lane 0, b=0x40
    a[0 +: 8] = 8'h40; b[0 +: 8] = 8'h40;
    repeat (8) @(posedge clk);
    $display("lane0 1.0*1.0, acc=0 : got=%04h exp=4000", r);
    a[0 +: 8] = 8'h00; b[0 +: 8] = 8'h00; acc = 16'h4000;
    repeat (8) @(posedge clk);
    $display("acc=1.0 : got=%04h exp=4000", r);
    a[0 +: 8] = 8'h41; b[0 +: 8] = 8'h40; acc = 16'h0000;
    repeat (8) @(posedge clk);
    $display("1.5*1.0 acc=0 : got=%04h exp=6000", r);
    a[0 +: 8] = 8'h50; b[0 +: 8] = 8'h40; acc = 16'h0000;
    repeat (8) @(posedge clk);
    $display("a=0x50 b=0x40 : got=%04h", r);
    $finish;
  end
endmodule
