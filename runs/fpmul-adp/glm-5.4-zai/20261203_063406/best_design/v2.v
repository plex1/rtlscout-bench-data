// fp_mul_e5f10 -- binary16 multiplier (1s/5e/10f), subnormals supported.
// Strategy: pre-normalize subnormal inputs (leading-one count + left shift),
// 11x11 product, unified variable right-shift for the fraction (normal and
// subnormal results), single round-to-nearest-even increment.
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

  // leading-one position of the 10-bit fraction (0..9, 0 if none)
  function [3:0] lzc10;
    input [9:0] f;
    integer i;
    begin
      lzc10 = 4'd0;
      for (i = 1; i <= 9; i = i + 1)
        if (f[i]) lzc10 = i[3:0];
    end
  endfunction

  wire [3:0] pa = lzc10(fa);
  wire [3:0] pb = lzc10(fb);

  // pre-normalized significands (hidden one at bit 10) and binary exponents:
  // normal:      a = ma * 2^(ea-25);  subnormal: a = ma * 2^(pa-34)
  wire [3:0]  sa = a_sub ? (4'd10 - {1'b0, pa}) : 4'd0;
  wire [3:0]  sb = b_sub ? (4'd10 - {1'b0, pb}) : 4'd0;
  wire [10:0] ma = {~a_sub, fa} << sa;
  wire [10:0] mb = {~b_sub, fb} << sb;
  wire [7:0]  A  = a_sub ? ({4'b0, pa} - 8'd34) : ({3'b0, ea} - 8'd25);
  wire [7:0]  B  = b_sub ? ({4'b0, pb} - 8'd34) : ({3'b0, eb} - 8'd25);

  // product: value = prod * 2^P, prod in [2^20, 2^22) for non-zero inputs
  wire [21:0] prod = ma * mb;
  wire        lead = prod[21];
  wire [7:0]  P    = A + B;                          // signed, -68..10
  wire [7:0]  e_pre = P + 8'd35 + {7'b0, lead};      // biased exponent (signed)
  wire        is_sub = e_pre[7] | (e_pre[6:0] == 7'd0);  // <= 0 -> subnormal/zero

  // unified shift: frac = (prod >> sh)[9:0]
  wire [7:0] sub_sh = 8'd0 - P - 8'd24;              // -P-24, in [11,44] when sub
  wire [5:0] sh     = is_sub ? sub_sh[5:0] : (6'd10 + {5'b0, lead});

  wire [21:0] psh  = prod >> sh;
  wire [9:0]  frac = psh[9:0];

  // guard / sticky
  wire [5:0]  gidx  = sh - 6'd1;
  wire [21:0] gsh   = prod >> gidx;
  wire        guard = gsh[0];
  wire [21:0] smask = (22'd1 << gidx) - 22'd1;
  wire        sticky = |(prod & smask);

  // round to nearest, ties to even
  wire        round_up = guard & (sticky | frac[0]);
  wire [10:0] frac_rnd = {1'b0, frac} + {10'd0, round_up};
  wire        carry    = frac_rnd[10];

  // result exponent
  wire [7:0] e_y = e_pre + {7'b0, carry};
  wire       ovf = ~is_sub & (e_y >= 8'd31);

  // special cases
  wire nan_out  = a_nan | b_nan | (a_inf & b_zero) | (b_inf & a_zero);
  wire inf_out  = ~nan_out & (a_inf | b_inf);
  wire zero_out = ~nan_out & ~inf_out & (a_zero | b_zero);
  wire ovf_out  = ~nan_out & ~inf_out & ovf;

  wire [4:0] exp_y = (nan_out | inf_out | ovf_out) ? 5'd31 :
                     zero_out ? 5'd0 :
                     is_sub  ? {4'd0, carry} : e_y[4:0];
  wire [9:0] frac_y = nan_out ? 10'h200 :
                      (inf_out | ovf_out | zero_out) ? 10'd0 : frac_rnd[9:0];

  assign y = {nan_out ? 1'b0 : s, exp_y, frac_y};
endmodule
