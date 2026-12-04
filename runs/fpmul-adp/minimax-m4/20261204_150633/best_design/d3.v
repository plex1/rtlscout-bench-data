// fp_mul_e5f10 -- binary16 multiplier, optimised architecture (v3).
//
//  * the 11x11 significand product is formed from the *raw* significands
//    ({hidden, frac}), so the multiplier starts immediately; the number of
//    leading zeros of subnormal operands is only used to build the shift
//    amount of a single output barrel shifter.
//  * the leading-one position of the product is 20-U0+delta (U0 = sum of the
//    input leading-zero counts, delta = 1 bit taken out of the product), so a
//    single 5-stage bidirectional barrel shifter performs input normalisation,
//    product normalisation and the subnormal-output right shift at once.
//  * round-to-nearest-even performed once, carry-select style.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------------------------------------------------------- unpack
  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],  fb = b[9:0];
  wire        ea0  = ~|ea, eb0  = ~|eb;
  wire        ea31 =  &ea, eb31 =  &eb;
  wire        fa0  = ~|fa, fb0  = ~|fb;

  // --------------------------------------- leading zeros of subnormal inputs
  function [3:0] lzc10(input [9:0] f);
    begin
      if      (f[9]) lzc10 = 4'd0;
      else if (f[8]) lzc10 = 4'd1;
      else if (f[7]) lzc10 = 4'd2;
      else if (f[6]) lzc10 = 4'd3;
      else if (f[5]) lzc10 = 4'd4;
      else if (f[4]) lzc10 = 4'd5;
      else if (f[3]) lzc10 = 4'd6;
      else if (f[2]) lzc10 = 4'd7;
      else if (f[1]) lzc10 = 4'd8;
      else           lzc10 = 4'd9;
    end
  endfunction

  wire [3:0] lza = lzc10(fa);
  wire [3:0] lzb = lzc10(fb);

  wire [4:0] na = ea0 ? ({1'b0, lza} + 5'd1) : 5'd0;   // 0 for normal, 1..10 subnormal
  wire [4:0] nb = eb0 ? ({1'b0, lzb} + 5'd1) : 5'd0;
  wire [4:0] U0 = na + nb;                             // 0..20

  // --------------------------------------------------------------- product
  wire [10:0] ra = {~ea0, fa};
  wire [10:0] rb = {~eb0, fb};
  wire [21:0] Pr = ra * rb;
  wire        delta = Pr[5'd21 - U0];                  // leading one at 20-U0+delta

  // ------------------------------------------------------------- exponents
  wire signed [6:0] ean  = ea0 ? 7'sd1 : $signed({2'b00, ea});
  wire signed [6:0] ebn  = eb0 ? 7'sd1 : $signed({2'b00, eb});
  wire signed [6:0] ebr  = ean + ebn - 7'sd15;         // [-13, 45]
  wire signed [6:0] E0   = ebr - $signed({2'b00, U0}); // result exponent, delta=0
  wire signed [6:0] E1   = E0 + 7'sd1;                 // result exponent, delta=1

  // ------------------------------------------------------- output shift amount
  //   sh = u - clamp(1-E,0,12) with u = U0-delta (left shift positive)
  wire signed [6:0] w    = $signed({2'b00, U0}) - ebr + 7'sd1;   // 1 - E0
  wire              w_le = (w <= 7'sd0);
  wire              w_ge = (w >= 7'sd13);
  wire [3:0]        c0   = w_le ? 4'd0 : w_ge ? 4'd12 : w[3:0];
  wire signed [6:0] sh0  = $signed({2'b00, U0}) - $signed({3'b000, c0});
  wire signed [6:0] sh1  = sh0 - ((w_le | w_ge) ? 7'sd1 : 7'sd0);

  wire [4:0] L0 = (sh0 >  7'sd0) ? sh0[4:0] : 5'd0;
  wire [4:0] L1 = (sh1 >  7'sd0) ? sh1[4:0] : 5'd0;
  wire [6:0] n0 = -sh0;
  wire [6:0] n1 = -sh1;
  wire [3:0] R0 = (sh0 <= 7'sd0) ? n0[3:0] : 4'd0;
  wire [3:0] R1 = (sh1 <= 7'sd0) ? n1[3:0] : 4'd0;
  wire [4:0] L  = delta ? L1 : L0;
  wire [3:0] R  = delta ? R1 : R0;

  wire [21:0] v0 = Pr;
  wire [21:0] v1 = R[0] ? {1'b0,  v0[21:1]} : (L[0] ? {v0[20:0], 1'b0} : v0);
  wire [21:0] v2 = R[1] ? {2'b0,  v1[21:2]} : (L[1] ? {v1[19:0], 2'b0} : v1);
  wire [21:0] v3 = R[2] ? {4'b0,  v2[21:4]} : (L[2] ? {v2[17:0], 4'b0} : v2);
  wire [21:0] v4 = R[3] ? {8'b0,  v3[21:8]} : (L[3] ? {v3[13:0], 8'b0} : v3);
  wire [21:0] v5 = L[4] ? {v4[5:0], 16'b0} : v4;

  wire st0    = R[0] & v0[0];
  wire st1    = st0 | (R[1] & (|v1[1:0]));
  wire st2    = st1 | (R[2] & (|v2[3:0]));
  wire st3    = st2 | (R[3] & (|v3[7:0]));
  wire sticky = st3 | (|v4[8:0]);

  // ----------------------------------------------------------------- round
  wire [9:0]  frac     = v5[19:10];
  wire        guard    = v5[9];
  wire        rup      = guard & (sticky | frac[0]);
  wire [9:0]  frac_inc = frac + 10'd1;
  wire [9:0]  frac_r   = rup ? frac_inc : frac;
  wire        carry    = rup & (&frac);

  // -------------------------------------------------------------- exponent
  wire [4:0] expA = (E0 <= 7'sd0) ? 5'd0 : E0[4:0];
  wire [4:0] expB = (E1 <= 7'sd0) ? 5'd0 : E1[4:0];
  wire [4:0] exp0 = delta ? expB : expA;
  wire       ovfE = delta ? (E1 >= 7'sd31) : (E0 >= 7'sd31);
  wire [4:0] exp_inc = exp0 + 5'd1;
  wire [4:0] exp1 = carry ? exp_inc : exp0;
  wire       ovf  = ovfE | (exp1 == 5'd31);

  // --------------------------------------------------------- special cases
  wire zero_in = (ea0 & fa0) | (eb0 & fb0);
  wire spec    = ea31 | eb31;
  wire is_nan  = ea31 ? (~fa0 | (eb0 & fb0)) : (eb31 & (~fb0 | (ea0 & fa0)));
  wire zf      = spec | ovf | zero_in;

  wire [4:0] exp_y  = (spec | ovf) ? 5'h1f : zero_in ? 5'd0 : exp1;
  wire [9:0] frac_y = {is_nan | (frac_r[9] & ~zf), frac_r[8:0] & {9{~zf}}};
  wire       sign_y = ~is_nan & (sa ^ sb);

  assign y = {sign_y, exp_y, frac_y};
endmodule
