// Isolated test: x-pass only, wrapped in the top-level interface for the x benchmark
// (verifies idct1d against the reference arithmetic)
module jpeg_idct_2d
(
     input           clk
    ,input           rst
    ,input           img_start_i
    ,input           img_end_i
    ,input           inport_valid_i
    ,input  [ 15:0]  inport_data0_i
    ,input  [ 15:0]  inport_data1_i
    ,input  [ 15:0]  inport_data2_i
    ,input  [ 15:0]  inport_data3_i
    ,input  [  2:0]  inport_idx_i
    ,output          outport_valid_o
    ,output [ 31:0]  outport_data_o
    ,output [  5:0]  outport_idx_o
);
idct1d #(.IN_W(16), .OUT_SHIFT(11), .OUT_W(20))
u_idct_x
(
     .clk(clk), .rst(rst), .img_start_i(img_start_i),
     .valid_i(inport_valid_i), .idx_i(inport_idx_i),
     .d0_i(inport_data0_i), .d1_i(inport_data1_i), .d2_i(inport_data2_i), .d3_i(inport_data3_i),
     .valid_o(outport_valid_o), .data_o(outport_data_o), .idx_o(outport_idx_o)
);
endmodule
