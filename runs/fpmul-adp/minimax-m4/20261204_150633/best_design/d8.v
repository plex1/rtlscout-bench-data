// fp_mul_e5f10 -- binary16 multiplier, optimised architecture (v8).
//  v7 + faster subnormal input normalisation:
//    the shift amount is lzc(f) + 1 = (number of leading zeros) + 1; both the
//    "leading bit set" and "leading bit clear" variants of the last two shift
//    stages are prepared and selected by f[9], so the input path only pays for
//    one shift stage after the LZC.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],  fb = b[9:0];
  wire        ea0  = ~|ea, eb0  = ~|eb;
  wire        ea31 =  &ea, eb31 =  &eb;
  wire        fa0  = ~|fa, fb0  = ~|fb;

  // 10-bit leading-zero count, split so the low part is available early
  function [2:0] lz_hi(input [4:0] f);   // f[4] is the MSB of the half
    begin
      if      (f[4]) lz_hi = 3'd0;
      else if (f[3]) lz_hi = 3'd1;
      else if (f[2]) lz_hi = 3'd2;
      else if (f[1]) lz_hi = 3'd3;
      else           lz_hi = 3'd4;
    end
  endfunction

  wire [2:0] lza_hi = lz_hi(fa[9:5]);
  wire [2:0] lza_lo = lz_hi(fa[4:0]);
  wire [2:0] lzb_hi = lz_hi(fb[9:5]);
  wire [2:0] lzb_lo = lz_hi(fb[4:0]);

  wire [3:0] lza = (|fa[9:5]) ? {1'b0, lza_hi} : (3'd5 + lza_lo);
  wire [3:0] lzb = (|fb[9:5]) ? {1'b0, lzb_hi} : (3'd5 + lzb_lo);

  // ------------------------------------------- subnormal input normalising
  wire [10:0] a0 = {fa, 1'b0};
  wire [10:0] a1 = lza[0] ? {a0[9:0], 1'b0} : a0;
  wire [10:0] a2 = lza[1] ? {a1[8:0], 2'b0} : a1;
  wire [10:0] a3 = lza[2] ? {a2[6:0], 4'b0} : a2;
  wire [10:0] a4 = lza[3] ? {a3[2:0], 8'b0} : a3;
  wire [10:0] ma = ea0 ? a4 : {1'b1, fa};

  wire [10:0] b0 = {fb, 1'b0};
  wire [10:0] b1 = lzb[0] ? {b0[9:0], 1'b0} : b0;
  wire [10:0] b2 = lzb[1] ? {b1[8:0], 2'b0} : b1;
  wire [10:0] b3 = lzb[2] ? {b2[6:0], 4'b0} : b2;
  wire [10:0] b4 = lzb[3] ? {b3[2:0], 8'b0} : b3;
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
  wire [9:0]  frac  = p4[19:10];
  wire        guard = p4[9];
  wire        rup   = guard & (sticky | frac[0]);

  wire [9:0]  pc;
  assign pc[0] = 1'b1;
  assign pc[1] = frac[0];
  assign pc[2] = &frac[1:0];
  assign pc[3] = &frac[2:0];
  assign pc[4] = &frac[3:0];
  assign pc[5] = &frac[4:0];
  assign pc[6] = &frac[5:0];
  assign pc[7] = &frac[6:0];
  assign pc[8] = &frac[7:0];
  assign pc[9] = &frac[8:0];
  wire [9:0]  frac_inc = frac ^ pc;
  wire [9:0]  frac_r   = rup ? frac_inc : frac;
  wire        carry    = guard & (&frac);

  // ------------------------------------------------------------- exponent
  wire ge30 = (ebr >= 7'sd30);
  wire ge31 = (ebr >= 7'sd31);
  wire le0  = (ebr <= 7'sd0);
  wire lt0  = (ebr <  7'sd0);

  wire [4:0] eA0 = ge31 ? 5'h1f : le0 ? 5'd1 : (ebr[4:0] + 5'd1);
  wire [4:0] eB0 = ge31 ? 5'h1f : le0 ? 5'd0 : ebr[4:0];
  wire [4:0] eA1 = ge30 ? 5'h1f : lt0 ? 5'd1 : (ebr[4:0] + 5'd2);
  wire [4:0] eB1 = ge30 ? 5'h1f : lt0 ? 5'd0 : (ebr[4:0] + 5'd1);

  // --------------------------------------------------------- special cases
  wire zero_in = (ea0 & fa0) | (eb0 & fb0);
  wire spec    = ea31 | eb31;
  wire is_nan  = ea31 ? (~fa0 | (eb0 & fb0)) : (eb31 & (~fb0 | (ea0 & fa0)));
  wire ovf     = ge31 | (nz & ge30);
  wire kill    = spec | ovf | zero_in;

  wire [4:0] eA0s = spec ? 5'h1f : zero_in ? 5'd0 : eA0;
  wire [4:0] eB0s = spec ? 5'h1f : zero_in ? 5'd0 : eB0;
  wire [4:0] eA1s = spec ? 5'h1f : zero_in ? 5'd0 : eA1;
  wire [4:0] eB1s = spec ? 5'h1f : zero_in ? 5'd0 : eB1;

  wire [4:0] exp_y  = carry ? (nz ? eA1s : eA0s) : (nz ? eB1s : eB0s);
  wire [9:0] frac_y = {is_nan | (frac_r[9] & ~kill), frac_r[8:0] & {9{~kill}}};
  wire       sign_y = ~is_nan & (sa ^ sb);

  assign y = {sign_y, exp_y, frac_y};
endmodule
