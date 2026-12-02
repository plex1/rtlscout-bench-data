src = open('design_opt1.v').read()
old = """wire signed [31:0] s5_prod_w = o_t6_5 * 181;
wire signed [31:0] s6_prod_w = o_t5_6 * 181;
wire signed [31:0] s5_div_w  = (s5_prod_w + (s5_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] s6_div_w  = (s6_prod_w + (s6_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;"""
new = """wire signed [31:0] s5_prod_w = (o_t6_5 <<< 7) + (o_t6_5 <<< 5) + (o_t6_5 <<< 4) + (o_t6_5 <<< 2) + o_t6_5;
wire signed [31:0] s6_prod_w = (o_t5_6 <<< 7) + (o_t5_6 <<< 5) + (o_t5_6 <<< 4) + (o_t5_6 <<< 2) + o_t5_6;
wire signed [31:0] s5_div_w  = (s5_prod_w + (s5_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;
wire signed [31:0] s6_div_w  = (s6_prod_w + (s6_prod_w[31] ? 32'sd255 : 32'sd0)) >>> 8;"""
assert src.count(old) == 2, src.count(old)
src = src.replace(old, new)
open('design_opt3_base.v','w').write(src)
