// fp_mul_e5f10 -- binary16 multiplier.
// Approach: normalise each operand significand (cheap 10-bit LZC+shifter) so the
// 11x11 product is always in [2^20,2^22) -> product normalisation is a mux,
// guard/sticky sit at fixed bit positions.  Subnormal results are produced by
// shifting the already-normalised 13-bit fixed point value (mant|guard|sticky)
// with a single sticky-accumulating barrel shifter.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---- unpack & classify ----
  wire       s_y  = a[15] ^ b[15];
  wire [4:0] e_a  = a[14:10];
  wire [4:0] e_b  = b[14:10];
  wire [9:0] f_a  = a[9:0];
  wire [9:0] f_b  = b[9:0];

  wire e_a_zero = ~|e_a;
  wire e_b_zero = ~|e_b;
  wire e_a_ones = &e_a;
  wire e_b_ones = &e_b;

  wire zero_a = e_a_zero & ~|f_a;
  wire zero_b = e_b_zero & ~|f_b;
  wire nan_a  = e_a_ones & |f_a;
  wire nan_b  = e_b_ones & |f_b;
  wire inf_a  = e_a_ones & ~|f_a;
  wire inf_b  = e_b_ones & ~|f_b;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  // ---- operand normalisation ----
  function [3:0] lzc10;
    input [9:0] f;
    integer i;
    begin
      lzc10 = 4'd10;
      for (i = 0; i < 10; i = i + 1)
        if (f[i]) lzc10 = 9 - i;
    end
  endfunction

  wire [3:0] lz_a = lzc10(f_a);
  wire [3:0] lz_b = lzc10(f_b);

  wire [9:0] shf_a = f_a << lz_a;
  wire [9:0] shf_b = f_b << lz_b;

  wire [10:0] m_a = e_a_zero ? {shf_a, 1'b0} : {1'b1, f_a};
  wire [10:0] m_b = e_b_zero ? {shf_b, 1'b0} : {1'b1, f_b};

  // value = m * 2^(E - 25)
  wire [5:0] Ea = e_a_zero ? (6'd0 - {2'd0, lz_a}) : {1'b0, e_a};
  wire [5:0] Eb = e_b_zero ? (6'd0 - {2'd0, lz_b}) : {1'b0, e_b};
  wire [6:0] Esum = {Ea[5], Ea} + {Eb[5], Eb};

  // ---- product & normalise (leading one onto bit 10) ----
  wire [21:0] prod = m_a * m_b;
  wire        lz0      = ~prod[21];
  wire [10:0] mant_pre = lz0 ? prod[20:10] : prod[21:11];
  wire        guard    = lz0 ? prod[9]  : prod[10];
  wire        sticky   = lz0 ? |prod[8:0] : |prod[9:0];

  wire        round_up = guard & (sticky | mant_pre[0]);
  wire [11:0] mant_round = {1'b0, mant_pre} + {11'd0, round_up};
  wire        carry    = mant_round[11];
  wire [9:0]  frac_norm = carry ? mant_round[10:1] : mant_round[9:0];

  // ---- exponent of a normal result ----
  wire [6:0] B = {Esum[6], Esum} - {6'd0, lz0};      // Esum - lz0
  wire [7:0] e_out = {B[6], B} - 8'd14 + {7'd0, carry};
  wire underflow = e_out[7] | ~|e_out[6:0];          // e_out <= 0
  wire overflow  = ~e_out[7] & ((|e_out[6:5]) | (&e_out[4:0]));
  wire [4:0] exp_norm = e_out[4:0];

  // ---- subnormal result path ----
  wire [12:0] v = {mant_pre, guard, sticky};         // exact up to folded sticky
  wire [7:0]  tsub = 8'd16 - {B[6], B};              // (shift-1)
  wire [3:0]  s_eff = (tsub[7] | (tsub > 8'd13)) ? 4'd13 : tsub[3:0];

  wire [12:0] w1 = s_eff[0] ? {1'b0, v[12:1]}   : v;
  wire        st1 = s_eff[0] & v[0];
  wire [12:0] w2 = s_eff[1] ? {2'b0, w1[12:2]}  : w1;
  wire        st2 = st1 | (s_eff[1] & |w1[1:0]);
  wire [12:0] w3 = s_eff[2] ? {4'b0, w2[12:4]}  : w2;
  wire        st3 = st2 | (s_eff[2] & |w2[3:0]);
  wire [12:0] w4 = s_eff[3] ? {8'b0, w3[12:8]}  : w3;
  wire        st4 = st3 | (s_eff[3] & |w3[7:0]);

  wire        guard_s  = w4[0];
  wire [10:0] f_trunc  = w4[11:1];
  wire        round_s  = guard_s & (st4 | f_trunc[0]);
  wire [10:0] f_sum    = f_trunc + {10'd0, round_s};
  wire        carry_s  = f_sum[10];
  wire [9:0]  frac_sub = f_sum[9:0];

  // ---- pack ----
  wire is_nan = nan_in;
  wire is_inf = ~is_nan & (inf_in | (overflow & ~zero_in));
  wire is_sub = ~is_nan & ~is_inf & underflow;
  wire sub_is_zero = is_sub & ~|f_sum;
  wire is_zero = ~is_nan & ~is_inf & (zero_in | sub_is_zero);

  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'd31 : is_zero ? 5'd0 : is_sub ? {4'd0, carry_s} : exp_norm;
  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | is_zero) ? 10'd0 : is_sub ? frac_sub : frac_norm;

  assign y = {is_nan ? 1'b0 : s_y, exp_y, frac_y};
endmodule
