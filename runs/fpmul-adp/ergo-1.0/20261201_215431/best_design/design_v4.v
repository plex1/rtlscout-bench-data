// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// v4: carry-save exponent computation; combined exponent/fraction rounding.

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
  wire [4:0]  ea_eff = e_a_zero ? 5'd1 : e_a;
  wire [4:0]  eb_eff = e_b_zero ? 5'd1 : e_b;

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

  wire [5:0] e_sum = {1'b0, ea_eff} + {1'b0, eb_eff};

  // e_base = ea_eff + eb_eff - clz_sum - 15, via carry-save + one CPA
  wire [8:0] xa = {4'b0000, ea_eff};
  wire [8:0] xb = {4'b0000, eb_eff};
  wire [8:0] xc = {4'b0000, ~clz_sum};
  wire [8:0] m1 = (xa & xb) | (xa & xc) | (xb & xc);
  wire [8:0] s1 = xa ^ xb ^ xc;
  wire [8:0] c1 = {m1[7:0], 1'b0};
  wire [8:0] xk = 9'h1D2; // xc = {4'b0, ~clz} = 31-clz; K = -46 gives e_base = ea+eb-clz-15
  wire [8:0] m2 = (s1 & c1) | (s1 & xk) | (c1 & xk);
  wire [8:0] s2 = s1 ^ c1 ^ xk;
  wire [8:0] c2 = {m2[7:0], 1'b0};
  wire [8:0] e_base9 = s2 + c2;
  wire [7:0] e_base = e_base9[7:0];
  wire       e_base_neg = e_base9[8];
  wire       e_base_nz = |e_base9[7:0];
  wire       normal_sel = ~e_base_neg;

  wire [4:0] sh_norm = 5'd11 - clz_sum;
  wire signed [7:0] r_sub_w = 8'sd26 - $signed({2'b00, e_sum});
  wire        sub_too_small = (r_sub_w >= 8'sd23);
  wire [4:0]  sh_sub = (r_sub_w > 8'sd22) ? 5'd22 :
                       (r_sub_w < 8'sd0)  ? 5'd0  : r_sub_w[4:0];
  wire [4:0]  sh = normal_sel ? sh_norm : sh_sub;

  wire [21:0] prod = m_a * m_b;
  wire [23:0] u = {prod, 2'b00};

  // 24-bit right barrel shifter with jam (sticky) accumulation
  wire [23:0] sh_t1 = sh[0] ? {1'b0,  u[23:1]}      : u;
  wire        sh_j1 = sh[0] & u[0];
  wire [23:0] sh_t2 = sh[1] ? {2'b0,  sh_t1[23:2]}  : sh_t1;
  wire        sh_j2 = sh[1] & (|sh_t1[1:0]);
  wire [23:0] sh_t3 = sh[2] ? {4'b0,  sh_t2[23:4]}  : sh_t2;
  wire        sh_j3 = sh[2] & (|sh_t2[3:0]);
  wire [23:0] sh_t4 = sh[3] ? {8'b0,  sh_t3[23:8]}  : sh_t3;
  wire        sh_j4 = sh[3] & (|sh_t3[7:0]);
  wire [23:0] sh_t5 = sh[4] ? {16'b0, sh_t4[23:16]} : sh_t4;
  wire        sh_j5 = sh[4] & (|sh_t4[15:0]);
  wire        jam = sh_j1 | sh_j2 | sh_j3 | sh_j4 | sh_j5;
  wire [12:0] t = sh_t5[12:0];

  // normal result
  wire        carry = t[12];
  wire [10:0] mant_n = carry ? t[12:2] : t[11:1];
  wire        guard_n = carry ? t[1] : t[0];
  wire        sticky_n = carry ? (jam | t[0]) : jam;
  wire        rnd_n = guard_n & (sticky_n | mant_n[0]);
  wire [7:0]  e0 = e_base + {7'd0, carry};
  wire [17:0] rnd_pack = {e0, mant_n[9:0]} + {17'd0, rnd_n};
  wire [7:0]  exp_n = rnd_pack[17:10];
  wire [9:0]  frac_n = rnd_pack[9:0];
  wire        overflow = (exp_n >= 8'd31);

  // subnormal result
  wire [9:0]  frac_s0 = t[11:2];
  wire        guard_s = t[1];
  wire        sticky_s = jam | t[0];
  wire        rnd_s = guard_s & (sticky_s | frac_s0[0]);
  wire [10:0] frac_s_full = {1'b0, frac_s0} + {10'd0, rnd_s};
  wire        carry_s = frac_s_full[10];
  wire [9:0]  frac_s = frac_s_full[9:0];
  wire        sub_is_zero = (frac_s_full == 11'd0);

  wire normal_result = normal_sel & ~zero_in & (carry | e_base_nz);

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
