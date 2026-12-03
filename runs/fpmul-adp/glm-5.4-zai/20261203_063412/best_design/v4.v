// fp_mul_e5f10 -- binary16 multiplier. v4: single left-align barrel after the
// multiplier (fixed guard/sticky positions), 13-bit sticky-accumulating right
// shifter for subnormal results, flattened pack.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---- unpack & classify ----
  wire       s_y  = a[15] ^ b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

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

  // ---- effective significands / exponent ----
  wire [10:0] m_a = {~e_a_zero, f_a};
  wire [10:0] m_b = {~e_b_zero, f_b};
  wire [4:0] ea_eff = e_a_zero ? 5'd1 : e_a;
  wire [4:0] eb_eff = e_b_zero ? 5'd1 : e_b;
  wire [5:0] E = {1'b0, ea_eff} + {1'b0, eb_eff};   // 2..62

  // ---- product, leading-zero count, left alignment ----
  wire [21:0] prod = m_a * m_b;

  function [4:0] lzc22;
    input [21:0] p;
    integer i;
    begin
      lzc22 = 5'd0;
      for (i = 0; i < 22; i = i + 1)
        if (p[i]) lzc22 = 5'd21 - i[4:0];
    end
  endfunction
  wire [4:0] lz = lzc22(prod);

  wire [21:0] n1 = lz[0] ? {prod[20:0],  1'b0} : prod;
  wire [21:0] n2 = lz[1] ? {n1[19:0],   2'b0}  : n1;
  wire [21:0] n3 = lz[2] ? {n2[17:0],   4'b0}  : n2;
  wire [21:0] n4 = lz[3] ? {n3[13:0],   8'b0}  : n3;
  wire [21:0] nrm = lz[4] ? {n4[11:0], 10'b0}  : n4;   // leading one at bit 21

  wire [10:0] mant_pre = nrm[21:11];
  wire        guard    = nrm[10];
  wire        sticky   = |nrm[9:0];

  // ---- round (nearest, ties to even) ----
  wire        round_up = guard & (sticky | mant_pre[0]);
  wire [11:0] mant_round = mant_pre + {11'd0, round_up};
  wire        carry    = mant_round[11];
  wire [9:0]  frac_norm = carry ? mant_round[10:1] : mant_round[9:0];

  // ---- exponent ----
  wire [6:0] B = {1'b0, E} - {2'd0, lz};            // E - lz
  wire [7:0] eo = {B[6], B} - 8'd14 + {7'd0, carry}; // biased exponent
  wire underflow = eo[7] | ~|eo[6:0];                // <= 0
  wire overflow  = ~eo[7] & (eo[6:5] != 2'b00 || (eo[5:0] > 6'd30));
  wire [4:0] exp_norm = eo[4:0];

  // ---- subnormal result: shift the aligned 13-bit value, fold sticky, round ----
  wire [7:0] S = 8'd16 - {B[6], B};                 // right shift minus one (guard at w[0])
  wire [3:0] s_eff = (S[7] || S[6:4] != 4'b000) ? 4'd13 : S[3:0]; // clamp >=13 -> 13

  wire [12:0] v = {mant_pre, guard, sticky};
  wire [12:0] w1 = s_eff[0] ? {1'b0, v[12:1]}      : v;
  wire        st1 = s_eff[0] & v[0];
  wire [12:0] w2 = s_eff[1] ? {2'b0, w1[12:2]}     : w1;
  wire        st2 = st1 | (s_eff[1] & |w1[1:0]);
  wire [12:0] w3 = s_eff[2] ? {4'b0, w2[12:4]}     : w2;
  wire        st3 = st2 | (s_eff[2] & |w2[3:0]);
  wire [12:0] w4 = s_eff[3] ? {8'b0, w3[12:8]}     : w3;
  wire        st4 = st3 | (s_eff[3] & |w3[7:0]);

  wire        guard_s  = w4[0];
  wire [10:0] f_trunc  = w4[11:1];
  wire        round_s  = guard_s & (st4 | f_trunc[0]);
  wire [10:0] f_sum    = f_trunc + {10'd0, round_s};
  wire        carry_s  = f_sum[10];
  wire [9:0]  frac_sub = f_sum[9:0];

  // ---- pack ----
  wire is_nan    = nan_in;
  wire is_inf    = ~is_nan & (inf_in | (overflow & ~zero_in));
  wire is_subsel = ~is_nan & ~is_inf & (underflow | zero_in);

  assign y = is_nan    ? 16'h7E00
           : is_inf    ? {s_y, 5'h1F, 10'd0}
           : is_subsel ? {s_y, 4'd0, carry_s, frac_sub}
           :             {s_y, exp_norm, frac_norm};
endmodule
