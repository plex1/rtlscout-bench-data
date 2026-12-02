`define pdpu_top_pipelined pdpu_top_pipelined_orig
`include "starting_point.v"
`undef pdpu_top_pipelined

module tiny(input logic a, output logic b);
  assign b = a;
endmodule