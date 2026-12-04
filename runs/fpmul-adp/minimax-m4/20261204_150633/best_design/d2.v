// fp_mul_e5f10 -- binary16 multiplier, optimised architecture (v2).
//
//  * subnormal inputs are pre-normalised (10-bit LZC + small left shift) so that
//    the 11x11 product always has its leading one in bit 21 or 20.
//  * one output barrel shifter handles both the 1-bit product normalisation and
//    the right shift needed for a subnormal (underflowing) result; its shift
//    amount and all exponent decisions are precomputed from the (early)
//    exponent sum, with the late product MSB / rounding carry only steering
//    final multiplexers.
//  * round-to-nearest-even performed once, carry-select style.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------------------------------------------------------- unpack
  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],  fb = b[9:0];
  wire        ea0  = (ea == 5'd0),  eb0  = (eb == 5'd0);
  wire        ea31 = (ea == 5'd31), eb31 = (eb == 5'd31);
  wire        fa0  = (fa == 10'd0), fb0 = (fb == 10'd0);

  // ------------------------------------------- subnormal input normalising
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

  wire [3:0]  sha = lza + 4'd1;
  wire [10:0] a0 = {1'b0, fa};
  wire [10:0] a1 = sha[0] ? {a0[9:0], 1'b0} : a0;
  wire [10:0] a2 = sha[1] ? {a1[8:0], 2'b0} : a1;
  wire [10:0] a3 = sha[2] ? {a2[6:0], 4'b0} : a2;
  wire [10:0] a4 = sha[3] ? {a3[2:0], 8'b0} : a3;
  wire [10:0] ma = ea0 ? a4 : {1'b1, fa};

  wire [3:0]  shb = lzb + 4'd1;
  wire [10:0] b0 = {1'b0, fb};
  wire [10:0] b1 = shb[0] ? {b0[9:0], 1'b0} : b0;
  wire [10:0] b2 = shb[1] ? {b1[8:0], 2'b0} : b1;
  wire [10:0] b3 = shb[2] ? {b2[6:0], 4'b0} : b2;
  wire [10:0] b4 = shb[3] ? {b3[2:0], 8'b0} : b3;
  wire [10:0] mb = eb0 ? b4 : {1'b1, fb};

  // ------------------------------------------------------------- exponents
  wire signed [6:0] ean  = ea0 ? -$signed({3'b000, lza}) : $signed({2'b00, ea});
  wire signed [6:0] ebn  = eb0 ? -$signed({3'b000, lzb}) : $signed({2'b00, eb});
  wire signed [6:0] esum = ean + ebn;            // [-18, 60]
  wire signed [6:0] ebr  = esum - 7'sd15;        // [-33, 45]

  // --------------------------------------------------------------- product
  wire [21:0] P  = ma * mb;
  wire        nz = P[21];

  // ------------------------------------- shift amount for the output shifter
  //   t = 16 - esum = 1 - ebr ;  amt = nz + clamp(t - nz, 0, 12)
  wire        t_le0  = (ebr >= 7'sd1);
  wire        t_ge13 = (ebr <= -7'sd12);
  wire        clamp  = t_le0 | t_ge13;
  wire [3:0]  c0     = t_le0 ? 4'd0 : t_ge13 ? 4'd12 : (4'd1 - ebr[3:0]);
  wire [3:0]  c1     = c0 + 4'd1;
  wire [3:0]  amt    = (nz & clamp) ? c1 : c0;

  wire [21:0] p1 = amt[0] ? {1'b0, P[21:1]}  : P;
  wire [21:0] p2 = amt[1] ? {2'b0, p1[21:2]} : p1;
  wire [21:0] p3 = amt[2] ? {4'b0, p2[21:4]} : p2;
  wire [21:0] p4 = amt[3] ? {8'b0, p3[21:8]} : p3;

  wire st0 = amt[0] & P[0];
  wire st1 = st0 | (amt[1] & (|p1[1:0]));
  wire st2 = st1 | (amt[2] & (|p2[3:0]));
  wire st3 = st2 | (amt[3] & (|p3[7:0]));
  wire sticky = st3 | (|p4[8:0]);

  // ----------------------------------------------------------------- round
  wire [9:0]  frac    = p4[19:10];
  wire        guard   = p4[9];
  wire        rup     = guard & (sticky | frac[0]);
  wire [9:0]  frac_inc= frac + 10'd1;
  wire [9:0]  frac_r  = rup ? frac_inc : frac;
  wire        carry   = guard & (&frac);

  // ------------------------------------------------------------- exponent
  wire [4:0] e_n0 = (ebr <= 7'sd0) ? 5'd0 : ebr[4:0];
  wire [4:0] e_n1 = (ebr <  7'sd0) ? 5'd0 : (ebr[4:0] + 5'd1);
  wire [4:0] exp0 = nz ? e_n1 : e_n0;
  wire [4:0] exp_inc = exp0 + 5'd1;
  wire [4:0] exp1 = carry ? exp_inc : exp0;
  wire       ovfE = (ebr >= 7'sd31) | (nz & (ebr == 7'sd30));

  // --------------------------------------------------------- special cases
  wire zero_in = (ea0 & fa0) | (eb0 & fb0);
  wire spec    = ea31 | eb31;
  wire is_nan  = ea31 ? (~fa0 | (eb0 & fb0)) : (eb31 & (~fb0 | (ea0 & fa0)));
  wire zf      = spec | ovfE | zero_in;

  wire [4:0] exp_y  = (spec | ovfE) ? 5'h1f : zero_in ? 5'd0 : exp1;
  wire [9:0] frac_y = {is_nan | (frac_r[9] & ~zf), frac_r[8:0] & {9{~zf}}};
  wire       sign_y = ~is_nan & (sa ^ sb);

  assign y = {sign_y, exp_y, frac_y};
endmodule
