// fp_mul_e5f10 -- binary16 multiplier, optimised architecture.
//
//  * subnormal inputs are pre-normalised (10-bit LZC + small left shift) so that
//    the 11x11 product always has its leading one in bit 21 or 20.
//  * one output barrel shifter handles both the 1-bit product normalisation and
//    the right shift needed for a subnormal (underflowing) result, with the
//    shift amount depending only on the exponent sum plus the (late) carry-out
//    of the multiplier.
//  * round-to-nearest-even performed once on the 10-bit fraction.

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
  wire signed [6:0] ebr  = esum - 7'sd15;        // [-33, 45], +nz later

  // --------------------------------------------------------------- product
  wire [21:0] P  = ma * mb;
  wire        nz = P[21];

  // ------------------------------------- shift amount for the output shifter
  //   amt = nz + clamp(16 - esum - nz, 0, 12)
  wire signed [6:0] t     = 7'sd16 - esum;       // [-44, 34]
  wire              t_le0 = (t <= 7'sd0);
  wire              t_ge13= (t >= 7'sd13);
  wire [3:0]        c0    = t_le0 ? 4'd0 : t_ge13 ? 4'd12 : t[3:0];
  wire [3:0]        amt   = c0 + {3'b000, nz & (t_le0 | t_ge13)};

  wire [21:0] p1 = amt[0] ? {1'b0, P[21:1]}  : P;
  wire [21:0] p2 = amt[1] ? {2'b0, p1[21:2]} : p1;
  wire [21:0] p3 = amt[2] ? {4'b0, p2[21:4]} : p2;
  wire [21:0] p4 = amt[3] ? {8'b0, p3[21:8]} : p3;

  wire st0 = amt[0] & P[0];
  wire st1 = st0 | (amt[1] & (|p1[1:0]));
  wire st2 = st1 | (amt[2] & (|p2[3:0]));
  wire st3 = st2 | (amt[3] & (|p3[7:0]));
  wire sticky = st3 | (|p4[8:0]);

  wire [9:0]  frac   = p4[19:10];
  wire        guard  = p4[9];
  wire        rup    = guard & (sticky | frac[0]);
  wire [10:0] frac_r = {1'b0, frac} + {10'd0, rup};
  wire        carry  = frac_r[10];

  // ------------------------------------------------------------- exponent
  wire signed [6:0] E     = ebr + $signed({6'b000000, nz});
  wire              e_le0 = (E <= 7'sd0);
  wire              e_ge31= (E >= 7'sd31);
  wire [4:0]        exp0  = e_le0 ? 5'd0 : E[4:0];
  wire [5:0]        exp1  = {1'b0, exp0} + {5'd0, carry};
  wire              ovf   = e_ge31 | (exp1[4:0] == 5'd31);

  // --------------------------------------------------------- special cases
  wire is_nan  = (ea31 & ~fa0) | (eb31 & ~fb0) | (ea31 & fa0 & eb0 & fb0)
               | (eb31 & fb0 & ea0 & fa0);
  wire is_inf  = ~is_nan & (ea31 | eb31 | ovf);
  wire is_zero = ~is_nan & ~is_inf & ((ea0 & fa0) | (eb0 & fb0));

  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | is_zero) ? 10'd0 : frac_r[9:0];
  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'h1f : is_zero ? 5'd0 : exp1[4:0];
  wire       sign_y = ~is_nan & (sa ^ sb);

  assign y = {sign_y, exp_y, frac_y};
endmodule
