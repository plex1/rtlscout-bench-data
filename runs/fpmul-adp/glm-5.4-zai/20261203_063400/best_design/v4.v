// fp_mul_e5f10 -- binary16 (1+5+10) multiplier, subnormal-capable, RNE.
// v4: shift control computed early from operand leading-zero counts and the
// exponent sum (parallel to the multiplier), so the barrel shifter is a pure
// mux chain once the product is ready.
module fp_mul_e5f10 (input [15:0] a, input [15:0] b, output [15:0] y);

  function [3:0] msb4(input [3:0] v);
    msb4 = v[3] ? 4'd3 : v[2] ? 4'd2 : v[1] ? 4'd1 : 4'd0;
  endfunction
  function [3:0] msb10(input [9:0] v);
    msb10 = v[9] ? 4'd9 : v[8] ? 4'd8 :
            (|v[7:4] ? (4'd4 + msb4(v[7:4])) : msb4(v[3:0]));
  endfunction

  // ---- unpack & classify ----
  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],   fb = b[9:0];

  wire eaz = (ea == 5'd0),  ebz = (eb == 5'd0);
  wire eam = (ea == 5'd31), ebm = (eb == 5'd31);
  wire faz = (fa == 10'd0), fbz = (fb == 10'd0);
  wire za  = eaz & faz,     zb  = ebz & fbz;   // zero inputs
  wire na  = eam & ~faz,    nb  = ebm & ~fbz;  // NaN inputs
  wire ia  = eam & faz,     ib  = ebm & fbz;   // inf inputs

  wire nan_in  = na | nb | (ia & zb) | (za & ib);
  wire inf_in  = ia | ib;
  wire zero_in = za | zb;
  wire s_y     = sa ^ sb;

  // ---- operands ----
  wire [10:0] ma   = {~eaz, fa};
  wire [10:0] mb   = {~ebz, fb};
  wire [21:0] prod = ma * mb;
  wire [5:0]  esum = (eaz ? 6'd1 : {1'b0, ea}) + (ebz ? 6'd1 : {1'b0, eb});

  // ---- early shift control (computed alongside the multiplier) ----
  wire [3:0] lza = eaz ? (4'd10 - msb10(fa)) : 4'd0;
  wire [3:0] lzb = ebz ? (4'd10 - msb10(fb)) : 4'd0;
  wire [4:0] L   = {1'b0, lza} + {1'b0, lzb};         // leading zeros of product
  wire [6:0] d   = {1'b0, esum} - {2'b00, L};
  wire       def_norm = ~d[6] & (d[5] | d[4]);         // surely-normal result
  wire [4:0] r0  = 5'd10 - L;                          // normal pre-shift
  wire [5:0] rs6 = 6'd26 - esum;                       // subnormal shift
  wire [4:0] rsub = rs6[5] ? 5'd0 : rs6[4:0];
  wire [4:0] r   = def_norm ? r0 : rsub;
  wire [4:0] s   = r - 5'd1;      // shifter drops [r-2:0], keeps guard at V[0]

  // ---- barrel shifter: V = {0,prod} >> s, sticky = |prod[r-2:0] ----
  wire [22:0] dpx = {1'b0, prod};
  wire [22:0] u16 = s[4] ? {7'd0, dpx[22:16]} : dpx;
  wire        s16 = s[4] & (|dpx[15:0]);
  wire [22:0] u8  = s[3] ? {8'd0, u16[22:8]}   : u16;
  wire        s8  = s[3] & (|u16[7:0]);
  wire [19:0] w8  = u8[19:0];
  wire [19:0] u4  = s[2] ? {4'd0, w8[19:4]}    : w8;
  wire        s4  = s[2] & (|w8[3:0]);
  wire [15:0] w4  = u4[15:0];
  wire [15:0] u2  = s[1] ? {2'd0, w4[15:2]}    : w4;
  wire        s2  = s[1] & (|w4[1:0]);
  wire [13:0] w2  = u2[13:0];
  wire [13:0] u1  = s[0] ? {1'b0, w2[13:1]}    : w2;
  wire        s1  = s[0] & w2[0];
  wire [12:0] V   = u1[12:0];
  wire        sticky0 = s16 | s8 | s4 | s2 | s1;

  // ---- 1-bit normalisation correction (leading one at V[12] instead of V[11]) ----
  wire        corr   = def_norm & V[12];
  wire [10:0] mant11 = corr ? V[12:2] : V[11:1];
  wire        guard  = corr ? V[1] : V[0];
  wire        sticky = corr ? (V[0] | sticky0) : sticky0;

  // ---- round to nearest, ties to even ----
  wire round_up = guard & (sticky | mant11[0]);
  wire [11:0] r0p = {mant11, 1'b1};
  wire [11:0] r1p = r0p & {r0p[10:0], 1'b1};
  wire [11:0] r2p = r1p & {r1p[9:0], 2'b11};
  wire [11:0] r4p = r2p & {r2p[7:0], 4'hF};
  wire [11:0] r8p = r4p & {r4p[3:0], 8'hFF};
  wire [10:0] mr   = mant11 ^ ({11{round_up}} & r8p[10:0]);
  wire        carry = round_up & r8p[11];

  // ---- exponent / special cases / pack ----
  wire [6:0] exp_pre  = {1'b0, esum} + {2'b00, r} + {6'b0, corr} - 7'd26;
  wire       normal   = mant11[10];
  wire [6:0] exp_fin  = exp_pre + {6'b0, carry};
  wire       overflow = normal & ((exp_pre >= 7'd31) | ((exp_pre == 7'd30) & carry));
  wire       is_nan   = nan_in;
  wire       is_inf   = ~is_nan & (inf_in | (overflow & ~zero_in));

  wire [4:0] exp_y = (is_nan | is_inf) ? 5'd31 :
                     zero_in            ? 5'd0 :
                     normal             ? exp_fin[4:0] : {4'd0, mr[10]};
  wire [9:0] frac_y = is_nan              ? 10'h200 :
                      (is_inf | zero_in)  ? 10'd0    : mr[9:0];

  assign y = {is_nan ? 1'b0 : s_y, exp_y, frac_y};
endmodule
