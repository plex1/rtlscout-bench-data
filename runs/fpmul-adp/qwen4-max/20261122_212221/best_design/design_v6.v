// fp_mul_e5f10 -- IEEE binary16 multiplier.
// v6: v5 + carry-select on sub_sel (split on E==0) and on ovf (split E>=31 vs
// E in {29,30}), so late product signals only pass 2:1 muxes / simple gates.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a, b;
  output [15:0] y;

  wire sa = a[15], sb = b[15];
  wire [4:0] ea = a[14:10], eb = b[14:10];
  wire [9:0] fa = a[9:0],  fb = b[9:0];

  wire eaz = ~|ea, ebz = ~|eb;
  wire faz = ~|fa, fbz = ~|fb;
  wire eam = &ea,  ebm = &eb;
  wire az = eaz & faz, bz = ebz & fbz;
  wire ia = eam & faz, ib = ebm & fbz;
  wire nan = (eam & ~faz) | (ebm & ~fbz) | (ia & bz) | (az & ib);
  wire inf_in = ia | ib;
  wire zero_in = az | bz;
  wire s = sa ^ sb;

  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [21:0] prod = ma * mb;

  // ---- input leading-one positions (parallel with multiplier) ----
  wire [15:0] fax = {6'b0, fa};
  wire a3 = |fax[15:8];
  wire [7:0] am8 = a3 ? fax[15:8] : fax[7:0];
  wire a2 = |am8[7:4];
  wire [3:0] am4 = a2 ? am8[7:4] : am8[3:0];
  wire a1_ = |am4[3:2];
  wire [1:0] am2 = a1_ ? am4[3:2] : am4[1:0];
  wire a0 = am2[1];
  wire [3:0] la = eaz ? {1'b0, a3, a2, a1_, a0} : 4'd10;

  wire [15:0] fbx = {6'b0, fb};
  wire b3 = |fbx[15:8];
  wire [7:0] bm8 = b3 ? fbx[15:8] : fbx[7:0];
  wire b2 = |bm8[7:4];
  wire [3:0] bm4 = b2 ? bm8[7:4] : bm8[3:0];
  wire b1_ = |bm4[3:2];
  wire [1:0] bm2 = b1_ ? bm4[3:2] : bm4[1:0];
  wire b0 = bm2[1];
  wire [3:0] lb = ebz ? {1'b0, b3, b2, b1_, b0} : 4'd10;

  wire [4:0] K = 5'd20 - {1'b0, la} - {1'b0, lb};   // 0..20, early

  // ---- exponent skeleton (early) ----
  wire [5:0] expsum = {1'b0, ea} + {1'b0, eb} + {5'b0, eaz} + {5'b0, ebz};
  // E = expsum + la + lb - 35 (signed 7-bit, -33..47)
  wire [6:0] E = {1'b0, expsum} - 7'd15 - {2'b0, K};
  wire E_neg   = E[6];
  wire E_zero  = ~|E;
  wire E_ge31  = ~E[6] & (E >= 7'd31);
  wire E_eq30  = (E == 7'd30);
  wire E_eq29  = (E == 7'd29);
  wire E_low   = ~E_neg & ~E_ge31 & ~E_eq30 & ~E_eq29;

  // ---- normal path ----
  wire [21:0] prod_n = prod << K;      // leading one at bit 20 or 21
  wire top = prod_n[21];
  wire [10:0] mant_n = top ? prod_n[21:11] : prod_n[20:10];

  // below[k] = |prod[k:0], balanced tree
  wire [21:0] below;
  assign below[0] = prod[0];
  assign below[1] = prod[1] | prod[0];
  genvar k;
  generate
    for (k = 2; k < 22; k = k + 2) begin : g_be
      assign below[k] = prod[k] | below[k-1];
    end
    for (k = 3; k < 22; k = k + 2) begin : g_bo
      assign below[k] = prod[k] | prod[k-1] | below[k-2];
    end
  endgenerate

  wire [4:0] i9 = 5'd9 - K;
  wire [4:0] i8 = 5'd8 - K;
  wire st9 = (K <= 5'd9) ? below[i9[3:0]] : 1'b0;
  wire st8 = (K <= 5'd8) ? below[i8[3:0]] : 1'b0;
  wire guard_n  = top ? prod_n[10] : prod_n[9];
  wire sticky_n = top ? st9 : st8;
  wire rnd_n = guard_n & (sticky_n | mant_n[0]);

  // prefix AND of mant_n (balanced): a1[i] = &mant_n[i-1:0]
  wire b01 = mant_n[1] & mant_n[0];
  wire b23 = mant_n[3] & mant_n[2];
  wire b45 = mant_n[5] & mant_n[4];
  wire b67 = mant_n[7] & mant_n[6];
  wire b89 = mant_n[9] & mant_n[8];
  wire c03 = b23 & b01;
  wire c05 = b45 & c03;
  wire c07 = b67 & c05;
  wire c09 = b89 & c07;
  wire [11:0] a1;
  assign a1[0]  = 1'b1;
  assign a1[1]  = mant_n[0];
  assign a1[2]  = b01;
  assign a1[3]  = mant_n[2] & b01;
  assign a1[4]  = c03;
  assign a1[5]  = mant_n[4] & c03;
  assign a1[6]  = b45 & c03;
  assign a1[7]  = mant_n[6] & c05;
  assign a1[8]  = c07;
  assign a1[9]  = mant_n[8] & c07;
  assign a1[10] = b89 & c07;
  assign a1[11] = mant_n[10] & c09;
  wire carry_n = rnd_n & a1[11];

  wire [9:0] frac_n_raw;
  generate
    for (k = 0; k < 10; k = k + 1) begin : g_fr
      assign frac_n_raw[k] = mant_n[k] ^ (rnd_n & a1[k]);
    end
  endgenerate

  wire ovf = ~zero_in & (E_ge31 | (E_eq30 & (top | carry_n)) |
                         (E_eq29 & top & carry_n));

  // sub_sel = (E<0) | (E==0 & ~top); early-select mux (carry-select on E==0)
  wire sub_sel = E_neg ? 1'b1 : (E_zero ? ~top : 1'b0);

  // exponent field candidates: E + top + carry_n (early +1 increments)
  wire [4:0] E0 = E[4:0];
  wire [4:0] E1 = E[4:0] + 5'd1;
  wire [4:0] E2 = E[4:0] + 5'd2;

  // normal word without overflow masking (used when E <= 28: never overflows)
  wire [4:0] e7lo = top ? (carry_n ? E2 : E1) : (carry_n ? E1 : E0);
  wire [9:0] fn_lo;
  generate
    for (k = 0; k < 10; k = k + 1) begin : g_fn
      assign fn_lo[k] = ~carry_n & frac_n_raw[k];
    end
  endgenerate
  wire [14:0] norm_lo = {e7lo, fn_lo};

  // normal word with overflow masking (used when E >= 29)
  wire [4:0] exp_ov;
  wire [9:0] frac_ov;
  generate
    for (k = 0; k < 5; k = k + 1) begin : g_eo
      assign exp_ov[k] = ovf | e7lo[k];
    end
    for (k = 0; k < 10; k = k + 1) begin : g_fo
      assign frac_ov[k] = ~ovf & ~carry_n & frac_n_raw[k];
    end
  endgenerate
  wire [14:0] norm_hi = {exp_ov, frac_ov};

  // ---- subnormal path (shift depends only on expsum; early) ----
  wire [6:0] t = 7'd26 - {1'b0, expsum};
  wire [4:0] sh_s = (expsum >= 6'd26) ? 5'd0 :
                    (expsum <= 6'd3)  ? 5'd23 : t[4:0];
  wire [21:0] sub_sh = prod >> sh_s;
  wire [9:0] mant_s = sub_sh[9:0];
  wire [31:0] p_ext = {10'b0, prod};
  wire [4:0] shm1 = sh_s - 5'd1;
  wire [4:0] shm2 = sh_s - 5'd2;
  wire guard_s  = p_ext[shm1];
  wire sticky_s = (sh_s >= 5'd2) ? below[shm2] : 1'b0;
  wire rnd_s = guard_s & (sticky_s | mant_s[0]);
  wire carry_s = rnd_s & (&mant_s);
  wire [9:0] frac_s = mant_s + {9'd0, rnd_s};
  wire [14:0] sub_word = {4'b0, carry_s, frac_s};

  // ---- pack: AND-OR with early selects ----
  wire sel_inf  = ~nan & inf_in;
  wire sel_zero = ~nan & ~inf_in & zero_in;
  wire base     = ~nan & ~inf_in & ~zero_in;
  wire sel_sub  = base & sub_sel;
  wire sel_norm_lo = base & ~sub_sel & E_low;
  wire sel_norm_hi = base & ~sub_sel & (E_ge31 | E_eq30 | E_eq29);

  wire [14:0] ymag;
  assign ymag = ({15{sel_inf}}  & 15'h7C00) |
                ({15{sel_sub}}  & sub_word) |
                ({15{sel_norm_lo}} & norm_lo) |
                ({15{sel_norm_hi}} & norm_hi) |
                ({15{nan}}      & 15'h7E00);
  assign y = {nan ? 1'b0 : s, ymag};
endmodule
