#!/bin/bash
sed -e 's/module tpu_pe/module tpu_pe_v6/' -e 's/module tpu_array/module tpu_array_v6/' -e 's/module tpu$/module tpu_v6/' -e 's/tpu_pe /tpu_pe_v6 /' -e 's/tpu_array /tpu_array_v6 /' design_v6.sv > v6_renamed.sv
sed -e 's/module tpu_pe/module tpu_pe_v7/' -e 's/module tpu_array/module tpu_array_v7/' -e 's/module tpu$/module tpu_v7/' -e 's/tpu_pe /tpu_pe_v7 /' -e 's/tpu_array /tpu_array_v7 /' design_v7.sv > v7_renamed.sv
cat > debug_tb.sv <<'EOF'
`timescale 1ns/1ps
module debug_tb;
  reg clk=0, rst=1, w_valid=0, a_valid=0;
  reg [63:0] w_data=0, a_data=0;
  wire cv6, cv7;
  wire [255:0] cd6, cd7;
  tpu_v6 d6(.clk(clk),.rst(rst),.w_valid(w_valid),.w_data(w_data),.a_valid(a_valid),.a_data(a_data),.c_valid(cv6),.c_data(cd6));
  tpu_v7 d7(.clk(clk),.rst(rst),.w_valid(w_valid),.w_data(w_data),.a_valid(a_valid),.a_data(a_data),.c_valid(cv7),.c_data(cd7));
  always #5 clk=~clk;
  integer i, j;
  reg [7:0] B[0:7][0:7];
  reg [7:0] A[0:7][0:7];
  initial begin
    for (i=0;i<8;i=i+1) for (j=0;j<8;j=j+1) begin B[i][j] = (i==j)?8'd1:8'd0; A[i][j] = i*8+j+1; end
    repeat(3) @(negedge clk); rst=0;
    // load weights, bottom row first
    for (i=7;i>=0;i=i-1) begin
      @(negedge clk); w_valid=1; w_data={B[i][7],B[i][6],B[i][5],B[i][4],B[i][3],B[i][2],B[i][1],B[i][0]};
    end
    @(negedge clk); w_valid=0;
    for (i=0;i<8;i=i+1) begin
      @(negedge clk); a_valid=1; a_data={A[i][7],A[i][6],A[i][5],A[i][4],A[i][3],A[i][2],A[i][1],A[i][0]};
    end
    @(negedge clk); a_valid=0;
    repeat(20) begin
      @(negedge clk);
      $display("t cv6=%b cv7=%b", cv6, cv7);
      $display("  cd6=%h", cd6);
      $display("  cd7=%h", cd7);
      if (cv6 && cv6===cv7 && cd6!==cd7) $display("  MISMATCH");
    end
    $finish;
  end
endmodule
EOF
verilator --binary --timing -Wno-fatal -Wno-WIDTH -Wno-CASEINCOMPLETE --top-module debug_tb v6_renamed.sv v7_renamed.sv debug_tb.sv -o simv >/tmp/vlog.log 2>&1 && ./obj_dir/simv
