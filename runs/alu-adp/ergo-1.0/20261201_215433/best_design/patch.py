#!/usr/bin/env python3
src = open('design_orig.sv').read()
helper = open('csadd.svh').read()

old = """  assign adder_result_expanded = $signed(adder_in_a) + $signed(adder_in_b);
  assign adder_result = {
    adder_result_expanded[35:28],
    adder_result_expanded[26:19],
    adder_result_expanded[17:10],
    adder_result_expanded[8:1]
  };"""
new = """  logic [35:0] adder_sum36;
  cs_add #(.W(36), .B(4)) i_adder_main (
      .a(adder_in_a), .b(adder_in_b), .cin(1'b0), .sum(adder_sum36), .cout());
  assign adder_result_expanded = {adder_sum36[35], adder_sum36};
  assign adder_result = {
    adder_sum36[35:28],
    adder_sum36[26:19],
    adder_sum36[17:10],
    adder_sum36[8:1]
  };"""
assert old in src
src = src.replace(old, new)

old = """  assign adder_round_result = adder_result + adder_round_value;"""
new = """  cs_add #(.W(32), .B(4)) i_adder_round (
      .a(adder_result), .b(adder_round_value), .cin(1'b0),
      .sum(adder_round_result), .cout());"""
assert old in src
src = src.replace(old, new)

old = """  assign AddTmp_D = (LoadEn_S) ? 0 : AReg_DP;
  assign AddOut_D = (PmSel_S) ? AddTmp_D + AddMux_D : AddTmp_D - $signed(AddMux_D);"""
new = """  logic [31:0] div_b_eff;
  assign AddTmp_D = (LoadEn_S) ? 0 : AReg_DP;
  assign div_b_eff = PmSel_S ? AddMux_D : ~AddMux_D;
  cs_add #(.W(32), .B(4)) i_div_add (
      .a(AddTmp_D), .b(div_b_eff), .cin(~PmSel_S), .sum(AddOut_D), .cout());"""
assert old in src
src = src.replace(old, new)

src = src + "\n" + helper
open('design.sv','w').write(src)
print("written", len(src))
