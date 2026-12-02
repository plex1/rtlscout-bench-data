#!/bin/bash
# args: design.sv [target_ps]
set -e
D=${1:-design.sv}
T=${2:-500}
W=$(mktemp -d)
cp "$D" "$W/" ; cp submods.sv "$W/" 2>/dev/null || true
cd "$W"
verilator --binary --timing -Wno-fatal --top-module tb /scratch/farnold/eda_package/rtlscout_pkg_bench_work/rtlscout-bench/runs/alu-adp/ergo-1.0/cv32e40p_alu_verilog/amazon_ergo-1.0/20261201_215453/workspace/tb.sv "$D" -o sim >/dev/null 2>&1
./obj_dir/sim 2>&1 | tail -4
echo "--- synthesis ---"
cat > s.ys <<EOF
read_verilog -sv $D
synth -top cv32e40p_alu -flatten
dfflibmap -liberty /scratch/farnold/eda_package/rtlscout_pkg_bench_work/rtlscout-bench/libs/asap7/asap7_small.lib
abc -liberty /scratch/farnold/eda_package/rtlscout_pkg_bench_work/rtlscout-bench/libs/asap7/asap7_small.lib -D $T
stat -liberty /scratch/farnold/eda_package/rtlscout_pkg_bench_work/rtlscout-bench/libs/asap7/asap7_small.lib
EOF
yosys -q -s s.ys 2>&1 | tail -30