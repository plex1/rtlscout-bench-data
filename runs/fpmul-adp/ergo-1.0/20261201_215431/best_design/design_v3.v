// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// v3: normalization shift derived from operand CLZ (parallel with multiply),
// single 24-bit jam right shifter produces mantissa/guard/sticky.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire       s_a = a[15];
  wire       s_b = b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

  wire e_a_zero = (e_a == 5'd0);
  wire e_b_zero = (e_b == 5'd0);
  wire e_a_ones = (e_a == 5'd31);
  wire e_b_ones = (e_b == 5'd31);
  wire f_a_zero = (f_a == 10'd0);
  wire f_b_zero = (f_b == 10'd0);

  wire zero_a = e_a_zero & f_a_zero;
  wire zero_b = e_b_zero & f_b_zero;
  wire inf_a  = e_a_ones & f_a_zero;
  wire inf_b  = e_b_ones & f_b_zero;
  wire nan_a  = e_a_ones & ~f_a_zero;
  wire nan_b  = e_b_ones & ~f_b_zero;

  wire nan_in = nan_a | nan_b | (inf_a & zero_b) | (inf_b & zero_a);
  wire inf_in = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire s_y = s_a ^ s_b;

  wire [10:0] m_a = {~e_a_zero, f_a};
  wire [10:0] m_b = {~e_b_zero, f_b};
  wire [5:0]  e_sum = (e_a_zero ? 6'd1 : {1'b0, e_a})
                    + (e_b_zero ? 6'd1 : {1'b0, e_b});

  // leading zero count of each 11-bit significand (0..11)
  function [2:0] clz5;
    input [4:0] v;
    begin
      case (1'b1)
        v[4]: clz5 = 3'd0;
        v[3]: clz5 = 3'd1;
        v[2]: clz5 = 3'd2;
        v[1]: clz5 = 3'd3;
        v[0]: clz5 = 3'd4;
        default: clz5 = 3'd5;
      endcase
    end
  endfunction
  wire [4:0] lz_a = (|f_a[9:5]) ? {2'b0, clz5(f_a[9:5])} : (5'd5 + {2'b0, clz5(f_a[4:0])});
  wire [4:0] lz_b = (|f_b[9:5]) ? {2'b0, clz5(f_b[9:5])} : (5'd5 + {2'b0, clz5(f_b[4:0])});
  wire [4:0] clz_a = e_a_zero ? (lz_a + 5'd1) : 5'd0;
  wire [4:0] clz_b = e_b_zero ? (lz_b + 5'd1) : 5'd0;
  wire [4:0] clz_sum = clz_a + clz_b;

  // base = 20 - clz_sum (product msb is base or base+1)
  // normal-path biased exponent before the possible +1 from product msb
  wire signed [7:0] e_base = $signed({2'b00, e_sum}) - $signed({3'b000, clz_sum}) - 8'sd15;
  wire normal_sel = ~e_base[7];

  wire [4:0] sh_norm = 5'd11 - clz_sum;
  wire signed [7:0] r_sub_w = 8'sd26 - $signed({2'b00, e_sum});
  wire sub_too_small = (r_sub_w >= 8'sd23);
  wire [4:0] sh_sub = (r_sub_w > 8'sd22) ? 5'd22 :
                      (r_sub_w < 8'sd0)  ? 5'd0  : r_sub_w[4:0];
  wire [4:0] sh = normal_sel ? sh_norm : sh_sub;

  wire [21:0] prod = m_a * m_b;
  wire [23:0] u = {prod, 2'b00};

  // 24-bit right barrel shifter with jam (sticky) accumulation
  wire [23:0] sh_t1 = sh[0] ? {1'b0,  u[23:1]}     : u;
  wire        sh_j1 = sh[0] & u[0];
  wire [23:0] sh_t2 = sh[1] ? {2'b0,  sh_t1[23:2]} : sh_t1;
  wire        sh_j2 = sh[1] & (|sh_t1[1:0]);
  wire [23:0] sh_t3 = sh[2] ? {4'b0,  sh_t2[23:4]} : sh_t2;
  wire        sh_j3 = sh[2] & (|sh_t2[3:0]);
  wire [23:0] sh_t4 = sh[3] ? {8'b0,  sh_t3[23:8]} : sh_t3;
  wire        sh_j4 = sh[3] & (|sh_t3[7:0]);
  wire [23:0] sh_t5 = sh[4] ? {16'b0, sh_t4[23:16]} : sh_t4;
  wire        sh_j5 = sh[4] & (|sh_t4[15:0]);
  wire        jam = sh_j1 | sh_j2 | sh_j3 | sh_j4 | sh_j5;
  wire [12:0] t = sh_t5[12:0];

  // normal result: leading one is at t[12] (product msb = base+1) or t[11]
  wire        carry = t[12];
  wire [10:0] mant_n = carry ? t[12:2] : t[11:1];
  wire        guard_n = carry ? t[1] : t[0];
  wire        sticky_n = carry ? (jam | t[0]) : jam;
  wire        rnd_n = guard_n & (sticky_n | mant_n[0]);
  wire [10:0] frac_n_full = {1'b0, mant_n[9:0]} + {10'd0, rnd_n};
  wire        carry_f = frac_n_full[10];
  wire [9:0]  frac_n = frac_n_full[9:0];
  wire signed [7:0] exp_n = e_base + {7'd0, carry} + {7'd0, carry_f};
  wire        overflow = (exp_n >= 8'sd31);

  // subnormal result
  wire [9:0]  frac_s0 = t[11:2];
  wire        guard_s = t[1];
  wire        sticky_s = jam | t[0];
  wire        rnd_s = guard_s & (sticky_s | frac_s0[0]);
  wire [10:0] frac_s_full = {1'b0, frac_s0} + {10'd0, rnd_s};
  wire        carry_s = frac_s_full[10];
  wire [9:0]  frac_s = frac_s_full[9:0];
  wire        sub_is_zero = (frac_s_full == 11'd0);

  wire normal_result = normal_sel & ~zero_in & (carry | (e_base != 8'sd0));

  wire res_nan = nan_in;
  wire res_inf = ~res_nan & (inf_in | (normal_result & overflow));
  wire res_normal = ~res_nan & ~res_inf & normal_result;
  wire res_zero = ~res_nan & ~res_inf & ~normal_result &
                  (zero_in | sub_too_small | sub_is_zero);
  wire res_sub = ~res_nan & ~res_inf & ~normal_result & ~res_zero;

  wire [4:0] exp_y = res_nan ? 5'd31 :
                     res_inf ? 5'd31 :
                     res_normal ? exp_n[4:0] :
                     res_sub ? {4'd0, carry_s} : 5'd0;
  wire [9:0] frac_y = res_nan ? 10'h200 :
                      (res_inf | res_zero) ? 10'd0 :
                      res_normal ? frac_n : frac_s;
  wire sign_y = res_nan ? 1'b0 : s_y;

  assign y = {sign_y, exp_y, frac_y};
endmodule
