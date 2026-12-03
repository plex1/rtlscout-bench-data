// fp_mul_e5f10 -- binary16 multiplier. Separate normal/subnormal datapaths.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a, b;
  output [15:0] y;

  wire       s   = a[15] ^ b[15];
  wire [4:0] ea  = a[14:10], eb = b[14:10];
  wire [9:0] fa  = a[9:0],    fb = b[9:0];

  wire a_sub  = (ea == 5'd0);
  wire b_sub  = (eb == 5'd0);
  wire a_nan  = &ea & |fa;
  wire b_nan  = &eb & |fb;
  wire a_inf  = &ea & ~|fa;
  wire b_inf  = &eb & ~|fb;
  wire a_zero = a_sub & ~|fa;
  wire b_zero = b_sub & ~|fb;

  // ---------- common ----------
  wire [10:0] ma = {~a_sub, fa};
  wire [10:0] mb = {~b_sub, fb};
  wire [21:0] prod = ma * mb;          // value = prod * 2^(esum-50)

  wire [5:0] esum = {1'b0, a_sub ? 5'd1 : ea} + {1'b0, b_sub ? 5'd1 : eb};
  wire [5:0] e_n0 = esum + {5'b0, prod[21]};   // biased exponent + 15
  wire       is_sub = (e_n0 < 6'd16);          // biased exp <= 0

  // ---------- normal path ----------
  wire [5:0]  sh_n  = 6'd10 + {5'b0, prod[21]};
  wire [21:0] psh_n = prod >> sh_n;
  wire [9:0]  f_n   = psh_n[9:0];
  wire        guard_n = (sh_n == 6'd11) ? prod[10] : prod[9];
  wire        sticky_n = |(prod & ((22'd1 << (sh_n - 6'd1)) - 22'd1));
  wire        ru_n = guard_n & (sticky_n | f_n[0]);
  wire [10:0] fr_n = {1'b0, f_n} + {10'd0, ru_n};
  wire        c_n  = fr_n[10];

  wire [5:0]  e_n   = e_n0 + {5'b0, c_n};     // biased exponent + 15
  wire        ovf_n = (e_n >= 6'd46);         // biased >= 31

  // ---------- subnormal path ----------
  wire [5:0]  sh_s  = 6'd26 - esum;           // 10..24 when sub
  wire [21:0] psh_s = prod >> sh_s;
  wire [9:0]  f_s   = psh_s[9:0];
  wire [5:0]  gsidx = sh_s - 6'd1;
  wire        guard_s = (prod >> gsidx) & 22'd1;
  wire        sticky_s = |(prod & ((22'd1 << gsidx) - 22'd1));

  wire        ru_s = guard_s & (sticky_s | f_s[0]);
  wire [10:0] fr_s = {1'b0, f_s} + {10'd0, ru_s};
  wire        c_s  = fr_s[10];

  // ---------- select ----------
  wire [10:0] fr_sel = is_sub ? fr_s : fr_n;
  wire        c_sel  = is_sub ? c_s  : c_n;
  wire        ovf    = ~is_sub & ovf_n;

  wire nan_out  = a_nan | b_nan | (a_inf & b_zero) | (b_inf & a_zero);
  wire inf_out  = ~nan_out & (a_inf | b_inf);
  wire zero_out = ~nan_out & ~inf_out & (a_zero | b_zero);
  wire ovf_out  = ~nan_out & ~inf_out & ~zero_out & ovf;

  wire [4:0] exp_y = (nan_out | inf_out | ovf_out) ? 5'd31 :
                     zero_out ? 5'd0 :
                     is_sub  ? {4'd0, c_sel} : (e_n - 6'd15);
  wire [9:0] frac_y = nan_out ? 10'h200 :
                      (inf_out | ovf_out | zero_out) ? 10'd0 : fr_sel[9:0];

  assign y = {nan_out ? 1'b0 : s, exp_y, frac_y};
endmodule
