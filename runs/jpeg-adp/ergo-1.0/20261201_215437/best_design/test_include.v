`define jpeg_idct_2d jpeg_idct_2d_orig
`include "starting_point.v"
`undef jpeg_idct_2d
module jpeg_idct_2d
(
     input clk, input rst, input img_start_i, input img_end_i,
     input inport_valid_i,
     input [15:0] inport_data0_i, input [15:0] inport_data1_i,
     input [15:0] inport_data2_i, input [15:0] inport_data3_i,
     input [2:0] inport_idx_i,
     output outport_valid_o, output [31:0] outport_data_o,
     output [5:0] outport_idx_o
);
jpeg_idct_2d_orig u_orig(.clk(clk),.rst(rst),.img_start_i(img_start_i),.img_end_i(img_end_i),
 .inport_valid_i(inport_valid_i),.inport_data0_i(inport_data0_i),.inport_data1_i(inport_data1_i),
 .inport_data2_i(inport_data2_i),.inport_data3_i(inport_data3_i),.inport_idx_i(inport_idx_i),
 .outport_valid_o(outport_valid_o),.outport_data_o(outport_data_o),.outport_idx_o(outport_idx_o));
endmodule