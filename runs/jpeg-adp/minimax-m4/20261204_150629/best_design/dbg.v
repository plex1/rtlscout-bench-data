// Debug harness: reference (starting_point) + my design side by side
module dbg;
  logic clk, rst, img_start, inport_valid;
  logic [15:0] d0,d1,d2,d3;
  logic [2:0] inport_idx;
  wire ov_a, ov_b; wire [31:0] od_a, od_b; wire [5:0] oi_a, oi_b;

  jpeg_idct_2d_ref ref_i (.clk(clk),.rst(rst),.img_start_i(img_start),.img_end_i(1'b0),
    .inport_valid_i(inport_valid),.inport_data0_i(d0),.inport_data1_i(d1),.inport_data2_i(d2),
    .inport_data3_i(d3),.inport_idx_i(inport_idx),
    .outport_valid_o(ov_a),.outport_data_o(od_a),.outport_idx_o(oi_a));

  jpeg_idct_2d dut (.clk(clk),.rst(rst),.img_start_i(img_start),.img_end_i(1'b0),
    .inport_valid_i(inport_valid),.inport_data0_i(d0),.inport_data1_i(d1),.inport_data2_i(d2),
    .inport_data3_i(d3),.inport_idx_i(inport_idx),
    .outport_valid_o(ov_b),.outport_data_o(od_b),.outport_idx_o(oi_b));

  initial clk=0; always #5 clk=~clk;
  int n=0;
  always @(posedge clk) begin
    #1;
    if (ov_a || ov_b) begin
      $display("t=%0t ref v=%b i=%0d d=%0d | dut v=%b i=%0d d=%0d", $time, ov_a, oi_a, $signed(od_a), ov_b, oi_b, $signed(od_b));
      n++;
    end
    if (n>80) $finish;
  end

  logic [15:0] c [0:63];
  initial begin
    rst=1; img_start=0; inport_valid=0; inport_idx=0; d0=0;d1=0;d2=0;d3=0;
    for (int i=0;i<64;i++) c[i]=0;
    c[0]=16'h7fff;
    repeat(4) @(negedge clk);
    rst=0;
    @(negedge clk); img_start=1; @(negedge clk); img_start=0;
    for (int r=0;r<8;r++) for (int k=0;k<8;k++) begin
      @(negedge clk);
      inport_valid=1; inport_idx=k[2:0];
      if (k==0||k==2||k==5||k==7) begin d0=c[r*8+0]; d1=c[r*8+2]; d2=c[r*8+4]; d3=c[r*8+6]; end
      else begin d0=c[r*8+1]; d1=c[r*8+3]; d2=c[r*8+5]; d3=c[r*8+7]; end
    end
    @(negedge clk); inport_valid=0; inport_idx=0; d0=0;d1=0;d2=0;d3=0;
    repeat(400) @(negedge clk);
    $finish;
  end
endmodule
