#!/bin/bash
# Local equivalence check using the provided tb (rename ref modules to match tb).
set -e
D=${1:-design.sv}
W=localrun
rm -rf $W; mkdir -p $W
sed -e 's/`define cv32e40p_alu cv32e40p_alu_ref/`define cv32e40p_alu cv32e40p_alu__ref/' \
    -e 's/`define cv32e40p_popcnt cv32e40p_popcnt_ref/`define cv32e40p_popcnt cv32e40p_popcnt__ref/' \
    -e 's/`define cv32e40p_ff_one cv32e40p_ff_one_ref/`define cv32e40p_ff_one cv32e40p_ff_one__ref/' \
    -e 's/`define cv32e40p_alu_div cv32e40p_alu_div_ref/`define cv32e40p_alu_div cv32e40p_alu_div__ref/' \
    dbg_compile.sv > $W/top.sv
# dbg_compile includes design.sv and dbg_tb.sv: strip those, append real tb.
head -n -2 $W/top.sv > $W/top2.sv
cp "$D" submods.sv vectors.dat $W/
cat $W/top2.sv tb.sv > $W/all.sv
cd $W
verilator --binary --timing -Wno-fatal --top-module tb all.sv -o sim >/dev/null 2>&1
./obj_dir/sim 2>&1 | tail -5