// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
//
// Architecture (delay oriented):
//   * raw 11x11 partial products -> explicit 3:2 CSA (Wallace) tree -> final add
//   * the rounding/normalisation right shift amount is derived from the operand
//     exponents and leading-zero counts (available before the product), so the
//     funnel shifter selects are early.
//   * one extra precision bit in the shifted window resolves the 1-bit
//     normalisation ambiguity (leading one at bit 21 or 20) after the shift.
//   * the sticky bit is obtained from the partial-product columns (the lowest
//     nonzero column of a product equals its trailing-zero count), so it costs
//     no carry propagation.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------- unpack / classify ----------------
  wire       s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],  f_b = b[9:0];

  wire ea_z = (e_a == 5'd0),  eb_z = (e_b == 5'd0);
  wire ea_o = (e_a == 5'd31), eb_o = (e_b == 5'd31);
  wire fa_z = (f_a == 10'd0), fb_z = (f_b == 10'd0);

  wire zero_a = ea_z & fa_z,  zero_b = eb_z & fb_z;
  wire nan_a  = ea_o & ~fa_z, nan_b  = eb_o & ~fb_z;
  wire inf_a  = ea_o & fa_z,  inf_b  = eb_o & fb_z;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  wire [10:0] M_a = {~ea_z, f_a};
  wire [10:0] M_b = {~eb_z, f_b};

  // ---------------- leading zero counts (0..10) ----------------
  function [3:0] lzc11;
    input [10:0] v;
    reg [15:0] w;
    reg [7:0]  p;
    reg [3:0]  q;
    reg [1:0]  r;
    reg [3:0]  lz;
    begin
      w     = {5'b0, v};
      lz[3] = (w[15:8] == 8'b0);
      p     = lz[3] ? w[7:0] : w[15:8];
      lz[2] = (p[7:4] == 4'b0);
      q     = lz[2] ? p[3:0] : p[7:4];
      lz[1] = (q[3:2] == 2'b0);
      r     = lz[1] ? q[1:0] : q[3:2];
      lz[0] = ~r[1];
      lzc11 = lz - 4'd5;
    end
  endfunction

  wire [3:0] la = lzc11(M_a);
  wire [3:0] lb = lzc11(M_b);
  wire [4:0] L  = {1'b0, la} + {1'b0, lb};          // 0..20

  wire [4:0] ea_eff = ea_z ? 5'd1 : e_a;
  wire [4:0] eb_eff = eb_z ? 5'd1 : e_b;
  wire [5:0] Sp     = {1'b0, ea_eff} + {1'b0, eb_eff};
  wire signed [6:0] Ss = $signed({1'b0, Sp}) - $signed({2'b0, L});

  // ---------------- partial products ----------------
  wire [21:0] r [0:10];
  genvar gi;
  generate
    for (gi = 0; gi < 11; gi = gi + 1) begin : g_pp
      assign r[gi] = ({22{M_b[gi]}} & {11'b0, M_a}) << gi;
    end
  endgenerate

  // ---------------- sticky from partial product columns ----------------
  wire [20:0] col_or;
  genvar gc;
  generate
    for (gc = 0; gc < 21; gc = gc + 1) begin : g_col
      assign col_or[gc] = r[0][gc] | r[1][gc] | r[2][gc] | r[3][gc] | r[4][gc] |
                          r[5][gc] | r[6][gc] | r[7][gc] | r[8][gc] | r[9][gc] |
                          r[10][gc];
    end
  endgenerate

  wire [21:0] pref;
  assign pref[0] = 1'b0;
  genvar gm;
  generate
    for (gm = 1; gm < 22; gm = gm + 1) begin : g_pref
      assign pref[gm] = |col_or[gm-1:0];
    end
  endgenerate

  // ---------------- CSA (Wallace) tree: 11 -> 2 ----------------
  function [21:0] csum;
    input [21:0] x, y, z;
    csum = x ^ y ^ z;
  endfunction
  function [21:0] ccar;
    input [21:0] x, y, z;
    ccar = ((x & y) | (y & z) | (x & z)) << 1;
  endfunction

  wire [21:0] s1a = csum(r[0], r[1], r[2]),  c1a = ccar(r[0], r[1], r[2]);
  wire [21:0] s1b = csum(r[3], r[4], r[5]),  c1b = ccar(r[3], r[4], r[5]);
  wire [21:0] s1c = csum(r[6], r[7], r[8]),  c1c = ccar(r[6], r[7], r[8]);

  wire [21:0] s2a = csum(s1a, c1a, s1b),     c2a = ccar(s1a, c1a, s1b);
  wire [21:0] s2b = csum(c1b, s1c, c1c),     c2b = ccar(c1b, s1c, c1c);

  wire [21:0] s3a = csum(s2a, c2a, s2b),     c3a = ccar(s2a, c2a, s2b);
  wire [21:0] s3b = csum(c2b, r[9], r[10]),  c3b = ccar(c2b, r[9], r[10]);

  wire [21:0] s4a = csum(s3a, c3a, s3b),     c4a = ccar(s3a, c3a, s3b);

  wire [21:0] s5a = csum(s4a, c4a, c3b),     c5a = ccar(s4a, c4a, c3b);

  wire [21:0] P0  = s5a + c5a;

  // ---------------- shift amount (early) ----------------
  // t_true = 11 - L + max(0,15-S) - delta_eff ; extra precision bit -> s = t0 - 2 + 11
  wire [6:0] s0  = 7'd20 - {2'b0, L};               // 20 - L
  wire       s1v = (Sp <= 6'd35);
  wire [6:0] s1  = 7'd35 - {1'b0, Sp};              // 35 - Sp
  wire [6:0] s   = (s1v && (s1 > s0)) ? s1 : s0;    // 0..33
  wire [5:0] s6  = s[5:0];

  // sticky: bits of P0 below position (s-11)
  wire [6:0] m7 = s - 7'd11;
  wire [4:0] mi = (s <= 7'd11) ? 5'd0 : (m7 > 7'd21 ? 5'd21 : m7[4:0]);
  wire       S_lost = pref[mi];

  // ---------------- funnel shifter (right shift of {P0,11'b0}) ----------------
  wire [32:0] w0 = {P0, 11'b0};
  wire [32:0] w1 = s6[0] ? (w0 >> 1)  : w0;
  wire [32:0] w2 = s6[1] ? (w1 >> 2)  : w1;
  wire [32:0] w3 = s6[2] ? (w2 >> 4)  : w2;
  wire [32:0] w4 = s6[3] ? (w3 >> 8)  : w3;
  wire [32:0] w5 = s6[4] ? (w4 >> 16) : w4;
  wire [32:0] w6 = s6[5] ? (w5 >> 32) : w5;
  wire [12:0] Z  = w6[12:0];

  // ---------------- normalise / round ----------------
  wire        dlt  = ~Z[12] & (Ss >= 7'sd16);
  wire [10:0] I0   = Z[12:2];
  wire [10:0] I1   = Z[11:1];
  wire        ru0  = Z[1] & (Z[0] | S_lost | Z[2]);
  wire        ru1  = Z[0] & (S_lost | Z[1]);
  wire [10:0] I    = dlt ? I1 : I0;
  wire        ru   = dlt ? ru1 : ru0;
  wire [11:0] M    = {1'b0, I} + {11'b0, ru};

  // ---------------- exponent ----------------
  wire signed [6:0] p0 = Ss - 7'sd15;
  wire signed [6:0] p1 = Ss - 7'sd14;
  wire signed [6:0] p2 = Ss - 7'sd13;
  wire gt16 = (Ss >= 7'sd16);
  wire eq15 = (Ss == 7'sd15);
  wire normal = gt16 | (eq15 & Z[12]);

  wire [6:0] e_sel = Z[12] ? (M[11] ? p2 : p1) : (M[11] ? p1 : p0);
  wire       ovf   = normal & (e_sel > 7'sd30);
  wire [4:0] E_field = normal ? e_sel[4:0] : {4'b0, M[10]};

  // ---------------- pack ----------------
  wire is_nan = nan_in;
  wire is_inf = ~nan_in & (inf_in | (~zero_in & ovf));
  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'd31 : zero_in ? 5'd0 : E_field;
  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | zero_in) ? 10'd0 : M[9:0];
  wire       sign_y = is_nan ? 1'b0 : (s_a ^ s_b);

  assign y = {sign_y, exp_y, frac_y};
endmodule
