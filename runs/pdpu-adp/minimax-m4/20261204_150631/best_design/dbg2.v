module dbg2;
  logic clk = 0;
  always #5 clk = ~clk;
  logic [127:0] a, b; logic [15:0] acc, r;
  pdpu_top_pipelined dut(.clk(clk), .operands_a(a), .operands_b(b), .acc(acc), .result_o(r));
  initial begin
    a = '0; b = '0; acc = 16'h0000;
    repeat (8) @(posedge clk);
    $display("all zero            : got=%04h", r);
    a = '0; b = '0; acc = 16'h0000;
    b[0 +: 8] = 8'h09;
    repeat (8) @(posedge clk);
    $display("a=0 b=09 lane0      : got=%04h (ref 0000?)", r);
    a = '0; b = {16{8'h09}}; acc = 16'h0000;
    repeat (8) @(posedge clk);
    $display("a=0 b=09 all        : got=%04h", r);
    a = {16{8'h40}}; b = {16{8'h40}}; acc = 16'h0000;
    repeat (8) @(posedge clk);
    $display("16*1.0*1.0          : got=%04h", r);
    a = {16{8'h40}}; b = {16{8'h40}}; acc = 16'h4000;
    repeat (8) @(posedge clk);
    $display("16*1.0*1.0 + 1.0    : got=%04h", r);
    a = {16{8'h40}}; b = {16{8'h40}}; acc = 16'h0000;
    a[0 +: 8] = 8'h00; b[0 +: 8] = 8'h00;
    repeat (8) @(posedge clk);
    $display("15*1.0*1.0          : got=%04h", r);
    a = {16{8'hC0}}; b = {16{8'h40}}; acc = 16'h0000;
    repeat (8) @(posedge clk);
    $display("16*(-1)*1.0         : got=%04h", r);
    a = {16{8'h40}}; b = {16{8'h40}}; acc = 16'hC000;
    repeat (8) @(posedge clk);
    $display("16*1*1 + (-1)       : got=%04h", r);
    $finish;
  end
endmodule
