`define cv32e40p_alu cv32e40p_alu_ref
`define cv32e40p_popcnt cv32e40p_popcnt_ref
`define cv32e40p_ff_one cv32e40p_ff_one_ref
`define cv32e40p_alu_div cv32e40p_alu_div_ref
`include "starting_point.sv"
`undef cv32e40p_alu
`undef cv32e40p_popcnt
`undef cv32e40p_ff_one
`undef cv32e40p_alu_div
`include "design.sv"
`include "dbg_tb.sv"