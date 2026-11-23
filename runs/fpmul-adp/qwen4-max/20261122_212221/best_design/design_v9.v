// fp_mul_e5f10 -- IEEE binary16 multiplier.
// v9: v7 unified early-select shifter + explicit Wallace-tree multiplier
// (3:2 CSA levels) with Kogge-Stone final adder.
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

  // ---- Wallace-tree 11x11 multiplier ----
  wire [21:0] pp0  = {11'b0, ma & {11{mb[0]}}};
  wire [21:0] pp1  = {10'b0, ma & {11{mb[1]}}, 1'b0};
  wire [21:0] pp2  = {9'b0,  ma & {11{mb[2]}}, 2'b0};
  wire [21:0] pp3  = {8'b0,  ma & {11{mb[3]}}, 3'b0};
  wire [21:0] pp4  = {7'b0,  ma & {11{mb[4]}}, 4'b0};
  wire [21:0] pp5  = {6'b0,  ma & {11{mb[5]}}, 5'b0};
  wire [21:0] pp6  = {5'b0,  ma & {11{mb[6]}}, 6'b0};
  wire [21:0] pp7  = {4'b0,  ma & {11{mb[7]}}, 7'b0};
  wire [21:0] pp8  = {3'b0,  ma & {11{mb[8]}}, 8'b0};
  wire [21:0] pp9  = {2'b0,  ma & {11{mb[9]}}, 9'b0};
  wire [21:0] pp10 = {1'b0,  ma & {11{mb[10]}}, 10'b0};

  // level 1: 11 -> 8 rows
  wire [21:0] s0 = pp0 ^ pp1 ^ pp2;
  wire [21:0] c0 = ((pp0 & pp1) | (pp0 & pp2) | (pp1 & pp2)) << 1;
  wire [21:0] s1 = pp3 ^ pp4 ^ pp5;
  wire [21:0] c1 = ((pp3 & pp4) | (pp3 & pp5) | (pp4 & pp5)) << 1;
  wire [21:0] s2 = pp6 ^ pp7 ^ pp8;
  wire [21:0] c2 = ((pp6 & pp7) | (pp6 & pp8) | (pp7 & pp8)) << 1;
  // level 2: 8 -> 6
  wire [21:0] s3 = s0 ^ c0 ^ s1;
  wire [21:0] c3 = ((s0 & c0) | (s0 & s1) | (c0 & s1)) << 1;
  wire [21:0] s4 = c1 ^ s2 ^ c2;
  wire [21:0] c4 = ((c1 & s2) | (c1 & c2) | (s2 & c2)) << 1;
  // level 3: 6 -> 4
  wire [21:0] s5 = s3 ^ c3 ^ s4;
  wire [21:0] c5 = ((s3 & c3) | (s3 & s4) | (c3 & s4)) << 1;
  wire [21:0] s6 = c4 ^ pp9 ^ pp10;
  wire [21:0] c6 = ((c4 & pp9) | (c4 & pp10) | (pp9 & pp10)) << 1;
  // level 4: 4 -> 3
  wire [21:0] s7 = s5 ^ c5 ^ s6;
  wire [21:0] c7 = ((s5 & c5) | (s5 & s6) | (c5 & s6)) << 1;
  // level 5: 3 -> 2
  wire [21:0] s8 = s7 ^ c7 ^ c6;
  wire [21:0] c8 = ((s7 & c7) | (s7 & c6) | (c7 & c6)) << 1;

  // Kogge-Stone final adder: prod = s8 + c8
  wire [21:0] g0 = s8 & c8;
  wire [21:0] p0 = s8 ^ c8;
  wire [131:0] G, P;   // 6 levels x 22 bits
  assign G[21:0] = g0;
  assign P[21:0] = p0;
  genvar lv, ii;
  generate
    for (lv = 1; lv <= 5; lv = lv + 1) begin : g_ks
      for (ii = 0; ii < 22; ii = ii + 1) begin : g_bit
        if (ii < (1 << (lv-1))) begin : g_pass
          assign G[lv*22+ii] = G[(lv-1)*22+ii];
          assign P[lv*22+ii] = P[(lv-1)*22+ii];
        end else begin : g_blk
          assign G[lv*22+ii] = G[(lv-1)*22+ii] |
                               (P[(lv-1)*22+ii] & G[(lv-1)*22+ii-(1<<(lv-1))]);
          assign P[lv*22+ii] = P[(lv-1)*22+ii] & P[(lv-1)*22+ii-(1<<(lv-1))];
        end
      end
    end
  endgenerate
  wire [21:0] prod;
  assign prod[0] = p0[0];
  generate
    for (ii = 1; ii < 22; ii = ii + 1) begin : g_sum
      assign prod[ii] = p0[ii] ^ G[5*22+ii-1];
    end
  endgenerate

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

  wire [4:0] L = {1'b0, la} + {1'b0, lb};
  wire [4:0] K = 5'd20 - L;

  // ---- exponent skeleton (early) ----
  wire [5:0] expsum = {1'b0, ea} + {1'b0, eb} + {5'b0, eaz} + {5'b0, ebz};
  wire [6:0] E = {1'b0, expsum} - 7'd15 - {2'b0, K};
  wire E_neg  = E[6];
  wire E_zero = ~|E;
  wire E_pos  = ~E_neg & ~E_zero;
  wire E_ge31 = ~E[6] & (E >= 7'd31);
  wire E_eq30 = (E == 7'd30);
  wire E_eq29 = (E == 7'd29);

  wire [6:0] t = 7'd26 - {1'b0, expsum};
  wire [4:0] sh_s = (expsum >= 6'd26) ? 5'd0 :
                    (expsum <= 6'd3)  ? 5'd23 : t[4:0];

  wire [5:0] Ts9 = {1'b0, sh_s} + 6'd9;
  wire [5:0] Tm = E_neg ? Ts9 : (E_zero ? {1'b0, L} : {1'b0, L} - 6'd1);

  wire [31:0] Wfull = PX >> Tm;
  wire [12:0] W = Wfull[12:0];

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

  wire [5:0] si = Tm - 6'd11;
  wire sticky_base = (Tm >= 6'd11) ? below[si[4:0]] : 1'b0;
  wire sticky = sticky_base | (top_sel & W[0]);

  wire rnd = guard & (sticky | m[0]);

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
  wire c11 = rnd & a1[11];

  wire [9:0] frac_r;
  generate
    for (k = 0; k < 10; k = k + 1) begin : g_fr
      assign frac_r[k] = m[k] ^ (rnd & a1[k]);
    end
  endgenerate
  wire c10 = m[10] | (rnd & a1[10]);

  wire sub_sel = E_neg | (E_zero & ~top);
  wire ovf = ~zero_in & (E_ge31 | (E_eq30 & (top | c11)) |
                         (E_eq29 & top & c11));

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
