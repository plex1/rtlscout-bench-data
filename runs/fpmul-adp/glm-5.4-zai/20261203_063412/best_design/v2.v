// fp_mul_e5f10 -- binary16 multiplier, compact unified shift+round datapath.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire       s_y     = a[15] ^ b[15];
  wire [4:0] e_a     = a[14:10];
  wire [4:0] e_b     = b[14:10];
  wire [9:0] f_a     = a[9:0];
  wire [9:0] f_b     = b[9:0];

  wire e_a_zero = (e_a == 5'd0);
  wire e_b_zero = (e_b == 5'd0);
  wire e_a_ones = (e_a == 5'd31);
  wire e_b_ones = (e_b == 5'd31);

  wire zero_a = e_a_zero & (f_a == 10'd0);
  wire zero_b = e_b_zero & (f_b == 10'd0);
  wire nan_a  = e_a_ones & (f_a != 10'd0);
  wire nan_b  = e_b_ones & (f_b != 10'd0);
  wire inf_a  = e_a_ones & (f_a == 10'd0);
  wire inf_b  = e_b_ones & (f_b == 10'd0);

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  wire [10:0] m_a = {~e_a_zero, f_a};
  wire [10:0] m_b = {~e_b_zero, f_b};

  // prod in [2^20, 2^22) for nonzero inputs (both >= 2^10), so lz is 0 or 1.
  wire [21:0] prod = m_a * m_b;
  wire lz0 = ~prod[21];                 // one leading zero -> shift 1 less
  wire [4:0] sr = 5'd11 - {4'd0, lz0};  // 11 or 10
  wire [21:0] shifted = prod >> sr;
  wire [10:0] mant_pre = shifted[10:0];

  // guard / sticky for rounding (sr is 10 or 11)
  wire g_bit = sr[0] ? prod[9]  : prod[10];
  wire s_bits = sr[0] ? |prod[8:0] : |prod[9:0];

  wire round_up = g_bit & (s_bits | mant_pre[0]);
  wire [11:0] mant_round = {1'b0, mant_pre} + {11'd0, round_up};
  wire carry = mant_round[11];
  wire [10:0] mant_post = carry ? mant_round[11:1] : mant_round[10:0];
  wire [9:0]  frac_norm = mant_post[9:0];

  wire [5:0] exp_sum = {1'b0, e_a} + {1'b0, e_b};   // 0..62
  wire [6:0] lhs = {1'b0, exp_sum} + 7'd1 + {6'd0, carry};
  wire [6:0] limit_under = 7'd15 + {6'd0, lz0};     // BIAS + lz
  wire [6:0] limit_over  = 7'd45 + {6'd0, lz0};     // BIAS+30 + lz
  wire underflow = (lhs <= limit_under);
  wire overflow  = (lhs >  limit_over);
  wire [6:0] e_norm = lhs - limit_under;
  wire [4:0] exp_norm = e_norm[4:0];

  // subnormal path: shift raw product onto the subnormal grid
  wire [5:0] tshift = 6'd26 - exp_sum;   // BIAS+10+1 - exp_sum
  wire sub_ok = (tshift < 6'd22);
  wire [21:0] sub_shifted = sub_ok ? (prod >> tshift) : 22'd0;
  wire [9:0] frac_trunc = sub_shifted[9:0];
  wire g_s = sub_ok ? prod[tshift-1] : 1'b0;
  wire s_s = sub_ok ? |(prod << (6'd22 - tshift)) : 1'b0;
  wire round_s = g_s & (s_s | frac_trunc[0]);
  wire [10:0] frac_sum = {1'b0, frac_trunc} + {10'd0, round_s};
  wire carry_s = frac_sum[10];
  wire [9:0] frac_sub = frac_sum[9:0];
  wire [4:0] exp_sub = {4'd0, carry_s};

  wire is_nan = nan_in;
  wire is_inf = ~is_nan & (inf_in | (overflow & ~zero_in));
  wire is_sub = ~is_nan & ~is_inf & underflow;
  wire sub_is_zero = is_sub & (exp_sub == 5'd0) & (frac_sub == 10'd0);
  wire is_zero = ~is_nan & ~is_inf & (zero_in | sub_is_zero);

  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'd31 : is_zero ? 5'd0 : is_sub ? exp_sub : exp_norm;
  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | is_zero) ? 10'd0 : is_sub ? frac_sub : frac_norm;

  assign y = {is_nan ? 1'b0 : s_y, exp_y, frac_y};
endmodule
