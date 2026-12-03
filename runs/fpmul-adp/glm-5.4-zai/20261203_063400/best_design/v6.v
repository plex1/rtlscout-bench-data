// fp_mul_e5f10 -- binary16 (1+5+10) multiplier, subnormal-capable, RNE.
// v6: shift control (def_norm, r) computed from per-operand leading-bit
// positions and effective exponents, avoiding the serial subtractor chain.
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

  // ---- exponents and leading-bit positions ----
  wire [5:0] esum = (eaz ? 6'd1 : {1'b0, ea}) + (ebz ? 6'd1 : {1'b0, eb});
  wire [3:0] msb_a = eaz ? msb10(fa) : 4'd10;
  wire [3:0] msb_b = ebz ? msb10(fb) : 4'd10;

  // u = esum + (msb_a + msb_b) - 2 = esum - L + 18 (L = leading zeros of product)
  wire [5:0] u_a = eaz ? {2'b00, msb_a} : ({1'b0, ea} + 6'd9);
  wire [5:0] u_b = ebz ? {2'b00, msb_b} : ({1'b0, eb} + 6'd9);
  wire [6:0] u   = {1'b0, u_a} + {1'b0, u_b};
  // result surely normal iff esum - L >= 16  <=>  u >= 34
  wire def_norm = u[6] | (u[5] & (|u[4:1]));

  // shift amount: normal pre-shift r0 = msb_a + msb_b - 10, subnormal rs = 26 - esum
  wire [3:0] ra   = msb_a - 4'd5;                      // signed [-5,5]
  wire [3:0] rb   = msb_b - 4'd5;
  wire [4:0] r0   = {ra[3], ra} + {rb[3], rb};         // >= 0 when def_norm
  wire [5:0] rs   = 6'd26 - esum;
  wire [4:0] rsub = rs[5] ? 5'd0 : rs[4:0];
  wire [4:0] r    = def_norm ? r0 : rsub;

  // ---- barrel shifter: V = (prod<<1) >> r; V[11:1]=mantissa, V[0]=guard ----
  wire [22:0] dpx = {prod, 1'b0};
  wire [22:0] u16 = r[4] ? {16'd0, dpx[22:16]} : dpx;
  wire        s16 = r[4] & (|dpx[15:0]);
  wire [19:0] w8  = r[3] ? {5'd0, u16[22:8]} : u16[19:0];
  wire        s8  = r[3] & (|u16[7:0]);
  wire [15:0] w4  = r[2] ? w8[19:4] : w8[15:0];
  wire        s4  = r[2] & (|w8[3:0]);
  wire [13:0] w2  = r[1] ? w4[15:2] : w4[13:0];
  wire        s2  = r[1] & (|w4[1:0]);
  wire [12:0] V   = r[0] ? w2[13:1] : w2[12:0];
  wire        s1  = r[0] & w2[0];
  wire        st  = s16 | s8 | s4 | s2 | s1;

  // ---- 1-bit normalisation correction (leading one at V[12] not V[11]) ----
  wire        corr   = def_norm & V[12];
  wire [10:0] mant11 = corr ? V[12:2] : V[11:1];
  wire        guard  = corr ? V[1] : V[0];
  wire        sticky = corr ? (V[0] | st) : st;

  // ---- round to nearest, ties to even ----
  wire round_up = guard & (sticky | mant11[0]);
  wire [11:0] r0p = {mant11, 1'b1};
  wire [11:0] r1p = r0p & {r0p[10:0], 1'b1};
  wire [11:0] r2p = r1p & {r1p[9:0], 2'b11};
  wire [11:0] r4p = r2p & {r2p[7:0], 4'hF};
  wire [11:0] r8p = r4p & {r4p[3:0], 8'hFF};
  wire [10:0] mr   = mant11 ^ ({11{round_up}} & r8p[10:0]);
  wire        carry = round_up & r8p[11];

  // ---- exponent ----
  // for surely-normal results: E_b = u + corr - 33 (+ carry); else 0/1 via mr[10]
  wire [6:0] e1     = u - 7'd33;
  wire [6:0] exp_n  = e1 + {6'b0, corr};
  wire       normal = mant11[10];
  wire       overflow = normal & ((exp_n >= 7'd31) | ((exp_n == 7'd30) & carry));
  wire [6:0] exp_f  = exp_n + {6'b0, carry};
  wire [4:0] exp_d  = def_norm ? exp_f[4:0] : {4'd0, mr[10]};

  // ---- special cases / pack ----
  wire is_nan = nan_in;
  wire is_inf = ~is_nan & (inf_in | (overflow & ~zero_in));

  wire [4:0] exp_y = (is_nan | is_inf) ? 5'd31 :
                     zero_in            ? 5'd0 : exp_d;
  wire [9:0] frac_y = is_nan              ? 10'h200 :
                      (is_inf | zero_in)  ? 10'd0    : mr[9:0];

  assign y = {is_nan ? 1'b0 : s_y, exp_y, frac_y};
endmodule
