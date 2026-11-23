// fp_mul_e5f10 -- IEEE binary16 multiplier.
// v7: unified single right shifter over PX = prod<<10. Shift select fully
// early (input leading-one sums + exponent class); late 'top' only chooses
// between adjacent windows. One shared round-to-nearest-even network.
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
  wire [31:0] PX = {prod, 10'b0};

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

  wire [4:0] L = {1'b0, la} + {1'b0, lb};        // 0..20, early
  wire [4:0] K = 5'd20 - L;

  // ---- exponent skeleton (early) ----
  wire [5:0] expsum = {1'b0, ea} + {1'b0, eb} + {5'b0, eaz} + {5'b0, ebz};
  // E = expsum + L - 35 (signed 7-bit)
  wire [6:0] E = {1'b0, expsum} - 7'd15 - {2'b0, K};
  wire E_neg  = E[6];
  wire E_zero = ~|E;
  wire E_pos  = ~E_neg & ~E_zero;
  wire E_ge31 = ~E[6] & (E >= 7'd31);
  wire E_eq30 = (E == 7'd30);
  wire E_eq29 = (E == 7'd29);

  // subnormal shift (exponent-only, early)
  wire [6:0] t = 7'd26 - {1'b0, expsum};
  wire [4:0] sh_s = (expsum >= 6'd26) ? 5'd0 :
                    (expsum <= 6'd3)  ? 5'd23 : t[4:0];

  // unified shift select Tm = T0 - 1 (all early):
  //  E<0 : sh_s+9   (subnormal window)
  //  E==0: L        (window shared by sub/normal, distinguished by top)
  //  E>0 : L-1      (normal window; +top applied by adjacent-bit mux)
  wire [5:0] Ts9 = {1'b0, sh_s} + 6'd9;
  wire [5:0] Tm = E_neg ? Ts9 : (E_zero ? {1'b0, L} : {1'b0, L} - 6'd1);

  wire [31:0] Wfull = PX >> Tm;
  wire [12:0] W = Wfull[12:0];

  // top = prod[L+1] (early select mux, parallel with shifter)
  wire [31:0] p_ext = {10'b0, prod};
  wire [4:0] Lp1 = L + 5'd1;
  wire top = p_ext[Lp1];

  wire top_sel = E_pos & top;
  wire [10:0] m = top_sel ? W[12:2] : W[11:1];
  wire guard    = top_sel ? W[1] : W[0];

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

  // sticky_base = |PX[Tm-1:0] = below[Tm-11] (0 if Tm < 11)
  wire [5:0] si = Tm - 6'd11;
  wire sticky_base = (Tm >= 6'd11) ? below[si[4:0]] : 1'b0;
  wire sticky = sticky_base | (top_sel & W[0]);

  wire rnd = guard & (sticky | m[0]);

  // prefix AND of m (balanced): a1[i] = &m[i-1:0]
  wire b01 = m[1] & m[0];
  wire b23 = m[3] & m[2];
  wire b45 = m[5] & m[4];
  wire b67 = m[7] & m[6];
  wire b89 = m[9] & m[8];
  wire c03 = b23 & b01;
  wire c05 = b45 & c03;
  wire c07 = b67 & c05;
  wire c09 = b89 & c07;
  wire [11:0] a1;
  assign a1[0]  = 1'b1;
  assign a1[1]  = m[0];
  assign a1[2]  = b01;
  assign a1[3]  = m[2] & b01;
  assign a1[4]  = c03;
  assign a1[5]  = m[4] & c03;
  assign a1[6]  = b45 & c03;
  assign a1[7]  = m[6] & c05;
  assign a1[8]  = c07;
  assign a1[9]  = m[8] & c07;
  assign a1[10] = b89 & c07;
  assign a1[11] = m[10] & c09;
  wire c11 = rnd & a1[11];          // normal-path mantissa overflow

  // unified increment: frac = (m + rnd)[9:0] works for both paths
  wire [9:0] frac_r;
  generate
    for (k = 0; k < 10; k = k + 1) begin : g_fr
      assign frac_r[k] = m[k] ^ (rnd & a1[k]);
    end
  endgenerate
  wire c10 = m[10] | (rnd & a1[10]);   // mant_r[10] (sub exp bit / hidden)

  wire sub_sel = E_neg | (E_zero & ~top);
  wire ovf = ~zero_in & (E_ge31 | (E_eq30 & (top | c11)) |
                         (E_eq29 & top & c11));

  // exponent field: E + top + c11 (early candidate increments)
  wire [4:0] E0 = E[4:0];
  wire [4:0] E1 = E[4:0] + 5'd1;
  wire [4:0] E2 = E[4:0] + 5'd2;
  wire [4:0] e7lo = top ? (c11 ? E2 : E1) : (c11 ? E1 : E0);

  wire [14:0] sub_word  = {4'b0, c10, frac_r};
  wire [4:0] exp_norm;
  wire [9:0] frac_norm;
  generate
    for (k = 0; k < 5; k = k + 1) begin : g_en
      assign exp_norm[k] = ovf | e7lo[k];
    end
    for (k = 0; k < 10; k = k + 1) begin : g_fn
      assign frac_norm[k] = ~ovf & frac_r[k];
    end
  endgenerate
  wire [14:0] norm_word = {exp_norm, frac_norm};

  // ---- pack: AND-OR with early selects (carry-select split on E==0) ----
  wire sel_inf  = ~nan & inf_in;
  wire base     = ~nan & ~inf_in & ~zero_in;
  wire sel_subA = base & E_neg;
  wire sel_subB = base & E_zero;
  wire sel_norm = base & E_pos;

  wire [14:0] ymag;
  assign ymag = ({15{sel_inf}}  & 15'h7C00) |
                ({15{sel_subA}} & sub_word) |
                ({15{sel_subB}} & (top ? norm_word : sub_word)) |
                ({15{sel_norm}} & norm_word) |
                ({15{nan}}      & 15'h7E00);
  assign y = {nan ? 1'b0 : s, ymag};
endmodule
