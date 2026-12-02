// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// v6: split rounding (10-bit frac increment) with parallel exponent increment;
// subnormal zero/carry derived directly from shifter output (off adder path).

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

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (inf_b & zero_a);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire s_y     = s_a ^ s_b;

  wire [10:0] m_a = {~e_a_zero, f_a};
  wire [10:0] m_b = {~e_b_zero, f_b};
  wire [4:0]  ea_eff = e_a_zero ? 5'd1 : e_a;
  wire [4:0]  eb_eff = e_b_zero ? 5'd1 : e_b;

  // leading-zero count of {1'b0,f} for subnormal operands (1..11)
  function [4:0] clz_hi;
    input [4:0] v;
    begin
      case (1'b1)
        v[4]: clz_hi = 5'd1;
        v[3]: clz_hi = 5'd2;
        v[2]: clz_hi = 5'd3;
        v[1]: clz_hi = 5'd4;
        v[0]: clz_hi = 5'd5;
        default: clz_hi = 5'd0;
      endcase
    end
  endfunction
  function [4:0] clz_lo;
    input [4:0] v;
    begin
      case (1'b1)
        v[4]: clz_lo = 5'd6;
        v[3]: clz_lo = 5'd7;
        v[2]: clz_lo = 5'd8;
        v[1]: clz_lo = 5'd9;
        v[0]: clz_lo = 5'd10;
        default: clz_lo = 5'd11;
      endcase
    end
  endfunction
  wire [4:0] clz_a = ~e_a_zero ? 5'd0 :
                     (|f_a[9:5]) ? clz_hi(f_a[9:5]) : clz_lo(f_a[4:0]);
  wire [4:0] clz_b = ~e_b_zero ? 5'd0 :
                     (|f_b[9:5]) ? clz_hi(f_b[9:5]) : clz_lo(f_b[4:0]);

  // e_base = ea_eff + eb_eff - clz_a - clz_b - 15 (8-bit signed, mod 256)
  wire [7:0] xa = {3'b000, ea_eff};
  wire [7:0] xb = {3'b000, eb_eff};
  wire [7:0] xc = {3'b000, ~clz_a};
  wire [7:0] xd = {3'b000, ~clz_b};
  wire [7:0] e_s1 = xa ^ xb ^ xc;
  wire [7:0] e_m1 = (xa & xb) | (xa & xc) | (xb & xc);
  wire [7:0] e_c1 = {e_m1[6:0], 1'b0};
  wire [7:0] e_s2 = e_s1 ^ e_c1 ^ xd;
  wire [7:0] e_m2 = (e_s1 & e_c1) | (e_s1 & xd) | (e_c1 & xd);
  wire [7:0] e_c2 = {e_m2[6:0], 1'b0};
  wire [7:0] e_k  = 8'hB3; // -77 mod 256
  wire [7:0] e_s3 = e_s2 ^ e_c2 ^ e_k;
  wire [7:0] e_m3 = (e_s2 & e_c2) | (e_s2 & e_k) | (e_c2 & e_k);
  wire [7:0] e_c3 = {e_m3[6:0], 1'b0};
  wire [7:0] e_base = e_s3 + e_c3;
  wire       e_base_nz = |e_base;
  wire       normal_sel = ~e_base[7];

  // normal-path shift = 11 - clz_a - clz_b (5-bit, mod 32)
  wire [4:0] s_s1 = 5'd11 ^ ~clz_a ^ ~clz_b;
  wire [4:0] s_m1 = (5'd11 & ~clz_a) | (5'd11 & ~clz_b) | (~clz_a & ~clz_b);
  wire [4:0] s_c1 = {s_m1[3:0], 1'b0};
  wire [4:0] s_s2 = s_s1 ^ s_c1 ^ 5'd2;
  wire [4:0] s_m2 = (s_s1 & s_c1) | (s_s1 & 5'd2) | (s_c1 & 5'd2);
  wire [4:0] s_c2 = {s_m2[3:0], 1'b0};
  wire [4:0] sh_norm = s_s2 + s_c2;

  // subnormal-path shift = 26 - (ea_eff + eb_eff), clamped to 0..23
  wire [5:0] e_sum = {1'b0, ea_eff} + {1'b0, eb_eff};
  wire signed [6:0] r_sub_w = 7'sd26 - $signed({1'b0, e_sum});
  wire [4:0] sh_sub = (r_sub_w > 7'sd23) ? 5'd23 :
                      (r_sub_w < 7'sd0)  ? 5'd0 : r_sub_w[4:0];
  wire [4:0] sh = normal_sel ? sh_norm : sh_sub;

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

  // ---- rounding (10-bit fraction increment; exponent increment in parallel) ----
  wire        carry = t[12];
  wire        normal_result = normal_sel & ~zero_in & (carry | e_base_nz);
  wire        sel_hi = normal_result & carry;
  wire        sel_nm = normal_result & ~carry;
  wire [9:0]  mant_base = sel_hi ? t[11:2] :
                          sel_nm ? t[10:1] : t[11:2];
  wire        guard  = sel_hi ? t[1] : sel_nm ? t[0] : t[1];
  wire        sticky = jam | (t[0] & ~sel_nm);
  wire        rnd = guard & (sticky | mant_base[0]);

  wire [10:0] frac_sum = {1'b0, mant_base} + {10'd0, rnd};
  wire [9:0]  frac_r = frac_sum[9:0];
  wire        carry_f = frac_sum[10];

  // exponent: e0 = e_base + carry; e0p1 = e_base + carry + 1 (parallel)
  wire [7:0]  e0   = e_base + {7'd0, carry};
  wire [7:0]  e0p1 = e_base + {7'd0, carry} + 8'd1;
  wire [7:0]  exp_n = carry_f ? e0p1 : e0;
  wire        ov0 = (|e0[7:5]) | (&e0[4:0]);
  wire        ov1 = (|e0p1[7:5]) | (&e0p1[4:0]);
  wire        overflow = normal_result & (carry_f ? ov1 : ov0);

  // subnormal result zero/carry directly from shifter output (parallel with adder)
  wire        carry_s = rnd & (&t[11:2]);
  wire        sub_is_zero = ~rnd & ~(|t[11:2]);

  wire res_nan = nan_in;
  wire res_inf = ~res_nan & (inf_in | overflow);
  wire res_normal = ~res_nan & ~res_inf & normal_result;
  wire res_sub = ~res_nan & ~res_inf & ~normal_result & ~zero_in & ~sub_is_zero;
  wire res_zero = ~res_nan & ~res_inf & ~res_normal & ~res_sub;

  wire [4:0] exp_y = (res_nan | res_inf) ? 5'd31 :
                     res_normal ? exp_n[4:0] :
                     res_sub ? {4'd0, carry_s} : 5'd0;
  wire [9:0] frac_y = res_nan ? 10'h200 :
                      (res_inf | res_zero) ? 10'd0 : frac_r;
  wire       sign_y = res_nan ? 1'b0 : s_y;

  assign y = {sign_y, exp_y, frac_y};
endmodule
