// fp_mul_e5f10 -- binary16 multiplier (1s/5e/10f), subnormals supported.
//
// Architecture:
//  * subnormal inputs are pre-normalized with a shared leading-one counter +
//    barrel shifter (at most one input can be subnormal when the result != 0)
//  * with both hidden bits implicit, prod = 2^20 + (Fa+Fb)<<10 + Fa*Fb, so the
//    core multiplier is only 10x10
//  * normal path: shift is 10 or 11 (select = prod[21]), guard/sticky are cheap
//    fixed ORs; subnormal path: 12-bit barrel shifter + thermometer sticky mask
//  * rounding increments are precomputed (f+1) and selected by round-up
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
  wire both_sub = a_sub & b_sub;      // product < 2^-28 -> rounds to zero

  // ---- leading-one position of the 10-bit fractions ----
  function [3:0] lzc;
    input [9:0] f;
    integer i;
    begin
      lzc = 4'd0;
      for (i = 1; i <= 9; i = i + 1)
        if (f[i]) lzc = i[3:0];
    end
  endfunction
  wire [3:0] pa = lzc(fa);
  wire [3:0] pb = lzc(fb);

  // ---- shared normalizer (used only when exactly one input is subnormal) ----
  wire [9:0]  fin   = a_sub ? fa : fb;
  wire [3:0]  psel  = a_sub ? pa : pb;
  wire [3:0]  shamt = 4'd10 - {1'b0, psel};
  wire [10:0] norm  = {1'b0, fin} << shamt;   // leading one moved to bit 10
  wire [9:0]  Fa = a_sub ? norm[9:0] : fa;
  wire [9:0]  Fb = b_sub ? norm[9:0] : fb;

  // ---- exponents: value = significand * 2^(X-41) ----
  wire [6:0] Xa = a_sub ? ({3'b0, pa} + 7'd7)  : ({2'b0, ea} + 7'd16);
  wire [6:0] Xb = b_sub ? ({3'b0, pb} + 7'd7)  : ({2'b0, eb} + 7'd16);
  wire [7:0] esum = Xa + Xb;                    // 14..92

  // ---- product = 2^20 + (Fa+Fb)*2^10 + Fa*Fb ----
  wire [19:0] L    = Fa * Fb;
  wire [10:0] S    = Fa + Fb;
  wire [10:0] tadd = {1'b0, L[19:10]} + {1'b0, S[9:0]};
  wire        c1   = tadd[10];
  wire [1:0]  ptop = 2'd1 + {1'b0, S[10]} + {1'b0, c1};
  wire [21:0] prod = {ptop, tadd[9:0], L[9:0]};
  wire        p21  = prod[21];

  // ---- result range: subnormal iff value < 2^-14 iff prod < 2^(68-esum) ----
  wire is_sub = (esum <= 8'd46) | ((esum == 8'd47) & ~p21);

  // ---- normal path ----
  wire [9:0] f_n     = p21 ? prod[20:11] : prod[19:10];
  wire       guard_n = p21 ? prod[10] : prod[9];
  wire       sticky_n = p21 ? |prod[9:0] : |prod[8:0];
  wire       ru_n = guard_n & (sticky_n | f_n[0]);
  wire [9:0] fr_n = ru_n ? (f_n + 10'd1) : f_n;
  wire       c_n  = ru_n & (&f_n);

  wire [7:0] e0  = esum - 8'd47 + {7'b0, p21};   // biased exponent before rounding
  wire [7:0] e_n = c_n ? (e0 + 8'd1) : e0;
  wire       ovf = ~is_sub & ((e0 >= 8'd31) | ((e0 == 8'd30) & c_n));

  // ---- subnormal path: frac = (prod >> (11+rr))[9:0] ----
  wire [7:0] rr = 8'd47 - esum;                  // 0..33 when is_sub
  wire [3:0] rc = (|rr[7:4]) ? 4'd15 : rr[3:0];
  wire [11:0] t = prod[21:10];
  wire [11:0] v = t >> rc;                       // v[0]=guard, v[10:1]=fraction
  wire       guard_s  = v[0];
  wire [9:0] f_s      = v[10:1];
  wire [11:0] smask   = (12'd1 << rr) - 12'd1;
  wire       sticky_s = |(t & smask) | |prod[9:0];
  wire       ru_s = guard_s & (sticky_s | f_s[0]);
  wire [9:0] fr_s = ru_s ? (f_s + 10'd1) : f_s;
  wire       c_s  = ru_s & (&f_s);

  // ---- specials ----
  wire nan_out  = a_nan | b_nan | (a_inf & b_zero) | (b_inf & a_zero);
  wire inf_out  = ~nan_out & (a_inf | b_inf);
  wire zero_out = ~nan_out & ~inf_out & (a_zero | b_zero | both_sub);
  wire ovf_out  = ~nan_out & ~inf_out & ~zero_out & ovf;

  wire [4:0] exp_y = (nan_out | inf_out | ovf_out) ? 5'd31 :
                     zero_out ? 5'd0 :
                     is_sub  ? {4'd0, c_s} : e_n[4:0];
  wire [9:0] frac_y = nan_out ? 10'h200 :
                      (inf_out | ovf_out | zero_out) ? 10'd0 :
                      is_sub ? fr_s : fr_n;

  assign y = {nan_out ? 1'b0 : s, exp_y, frac_y};
endmodule
