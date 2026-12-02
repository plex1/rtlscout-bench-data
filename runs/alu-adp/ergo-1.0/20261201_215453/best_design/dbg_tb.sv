`timescale 1ns/1ps
module dbg_tb;
  logic clk=0, rst_n=0, enable_i=0, ex_ready_i=1;
  logic [6:0] op; logic [31:0] a,b,c; logic [1:0] vm,ive,csh; logic [4:0] bma,bmb; logic cpx,sbr;
  logic [31:0] r1,r2; logic cmp1,cmp2,rd1,rd2;
  cv32e40p_alu dut(.clk(clk),.rst_n(rst_n),.enable_i(enable_i),.operator_i(op),.operand_a_i(a),.operand_b_i(b),.operand_c_i(c),
    .vector_mode_i(vm),.bmask_a_i(bma),.bmask_b_i(bmb),.imm_vec_ext_i(ive),.is_clpx_i(cpx),.is_subrot_i(sbr),.clpx_shift_i(csh),
    .result_o(r1),.comparison_result_o(cmp1),.ready_o(rd1),.ex_ready_i(ex_ready_i));
  cv32e40p_alu_ref refm(.clk(clk),.rst_n(rst_n),.enable_i(enable_i),.operator_i(op),.operand_a_i(a),.operand_b_i(b),.operand_c_i(c),
    .vector_mode_i(vm),.bmask_a_i(bma),.bmask_b_i(bmb),.imm_vec_ext_i(ive),.is_clpx_i(cpx),.is_subrot_i(sbr),.clpx_shift_i(csh),
    .result_o(r2),.comparison_result_o(cmp2),.ready_o(rd2),.ex_ready_i(ex_ready_i));
  always #5 clk=~clk;
  initial begin
    op=7'h18; vm=2'b10; bma=5'd0; bmb=5'd0; ive=0;cpx=0;sbr=0;csh=0; a=32'h0000ffff; b=32'h55555555; c=0;
    #1;
    $display("dut=%h ref=%h",r1,r2);
    $display("dut adder_result=%h round=%h rr=%h shamt=%h shr=%h",dut.adder_result,dut.adder_round_value,dut.adder_round_result,dut.shift_amt_int,dut.shift_right_result);
    $display("ref adder_result=%h round=%h rr=%h shamt=%h shr=%h",refm.adder_result,refm.adder_round_value,refm.adder_round_result,refm.shift_amt_int,refm.shift_right_result);
    $display("dut add_b0=%h add_b1=%h add_b2=%h add_b3=%h cin1=%b",dut.add_b0,dut.add_b1,dut.add_b2,dut.add_b3,dut.cin1);
    $finish;
  end
endmodule