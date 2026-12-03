`include "starting_point.v"

module pdpu_top_pipelined (
    input logic clk,
    input logic [127:0] operands_a,
    input logic [127:0] operands_b,
    input logic [15:0] acc,
    output logic [15:0] result_o
);
    pdpu_core core (
        .clk(clk), .operands_a(operands_a), .operands_b(operands_b), .acc(acc), .result_o(result_o)
    );
endmodule
