// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Value = prod * 2^(esum-50), prod = m_a*m_b (22b), esum = ea_eff+eb_eff.
// Q = lz(m_a)+lz(m_b) known from the inputs, so prod's msb index is k = 20-Q+p21
// with p21 = prod[21-Q]; the normalisation shift is computed from the inputs.
module fp_mul_e5f10 (input [15:0] a, input [15:0] b, output [15:0] y);

  // ---------------- unpack / classify ----------------
  wire s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],   f_b = b[9:0];

  wire ez_a = ~|e_a, ez_b = ~|e_b;
  wire em_a = &e_a,  em_b = &e_b;
  wire fz_a = ~|f_a, fz_b = ~|f_b;

  wire zero_a = ez_a & fz_a, zero_b = ez_b & fz_b;
  wire nan_a  = em_a & ~fz_a, nan_b = em_b & ~fz_b;
  wire inf_a  = em_a & fz_a,  inf_b = em_b & fz_b;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  wire [10:0] m_a = {~ez_a, f_a};
  wire [10:0] m_b = {~ez_b, f_b};
  wire [5:0]  ea_e = ez_a ? 6'd1 : {1'b0, e_a};
  wire [5:0]  eb_e = ez_b ? 6'd1 : {1'b0, e_b};
  wire [5:0]  esum = ea_e + eb_e;                    // 2..62

  // ---------------- early: leading-zero counts of the significands ----------------
  wire [15:0] ua = {m_a, 5'b0};
  wire        a3 = ~|ua[15:8];
  wire [7:0]  ua1 = a3 ? ua[7:0] : ua[15:8];
  wire        a2 = ~|ua1[7:4];
  wire [3:0]  ua2 = a2 ? ua1[3:0] : ua1[7:4];
  wire        a1 = ~|ua2[3:2];
  wire [1:0]  ua3 = a1 ? ua2[1:0] : ua2[3:2];
  wire        a0 = ~ua3[1];
  wire [3:0]  lza = {a3, a2, a1, a0};

  wire [15:0] ub = {m_b, 5'b0};
  wire        b3 = ~|ub[15:8];
  wire [7:0]  ub1 = b3 ? ub[7:0] : ub[15:8];
  wire        b2 = ~|ub1[7:4];
  wire [3:0]  ub2 = b2 ? ub1[3:0] : ub1[7:4];
  wire        b1 = ~|ub2[3:2];
  wire [1:0]  ub3 = b1 ? ub2[1:0] : ub2[3:2];
  wire        b0 = ~ub3[1];
  wire [3:0]  lzb = {b3, b2, b1, b0};

  // ---------------- early: shift amount / exponent candidates ----------------
  wire [4:0] Q  = {1'b0, lza} + {1'b0, lzb};                 // 0..20
  wire [6:0] Q7 = {2'b0, Q};
  wire [6:0] es7 = {1'b0, esum};
  wire [6:0] A7 = 7'd10 - Q7;                                // normal shift  k-10
  wire [6:0] B7 = 7'd26 - es7;                               // subnormal shift
  wire [6:0] t0 = es7 - Q7 - 7'd15;                          // exp base
  wire [6:0] t1 = t0 + 7'd1;
  wire [6:0] t2 = t0 + 7'd2;
  wire sub_res = t0[6] | ~(|t0[5:0]);                        // t0 <= 0
  wire [4:0] M0 = sub_res ? B7[4:0] : A7[4:0];

  // overflow flags for the three exponent candidates (t >= 31)
  wire ovf0 = ~t0[6] & (t0[5] | (&t0[4:0]));
  wire ovf1 = ~t1[6] & (t1[5] | (&t1[4:0]));
  wire ovf2 = ~t2[6] & (t2[5] | (&t2[4:0]));

  // ---------------- significand product: 10x10 plus hidden-bit rows ----------------
  wire ha = ~ez_a, hb = ~ez_b;
  wire [19:0] p20 = f_a * f_b;
  wire [21:0] corr1 = {2'b0, (f_b & {10{ha}}), 10'b0};   // ha*f_b at bits 10..19
  wire [21:0] corr2 = {2'b0, (f_a & {10{hb}}), 10'b0};   // hb*f_a at bits 10..19
  wire [21:0] prod = {2'b0, p20} + corr1 + corr2 + {1'b0, (ha & hb), 20'b0};

  // ---------------- right shift with sticky ----------------
  wire [22:0] v0 = {prod, 1'b0};
  wire [22:0] v1 = M0[0] ? {1'b0,  v0[22:1]}  : v0;
  wire [22:0] v2 = M0[1] ? {2'b0,  v1[22:2]}  : v1;
  wire [22:0] v3 = M0[2] ? {4'b0,  v2[22:4]}  : v2;
  wire [22:0] v4 = M0[3] ? {8'b0,  v3[22:8]}  : v3;
  wire [22:0] v5 = M0[4] ? {16'b0, v4[22:16]} : v4;
  wire st = (M0[0] & v0[0]) | (M0[1] & (|v1[1:0])) | (M0[2] & (|v2[3:0])) |
            (M0[3] & (|v3[7:0])) | (M0[4] & (|v4[15:0]));

  wire        p21    = v5[12];
  wire        sel    = p21 & ~sub_res;
  wire [10:0] fld    = sel ? v5[12:2] : v5[11:1];
  wire        guard  = sel ? v5[1] : v5[0];
  wire        sticky = st | (sel & v5[0]);
  wire        rup    = guard & (sticky | fld[0]);

  // ---------------- rounding: prefix increment of the fraction ----------------
  wire [9:0] q0 = fld[9:0];
  wire [9:0] q1, q2, q3, q4;
  genvar gi;
  generate
    for (gi = 0; gi < 10; gi = gi + 1) begin : g_pfx
      assign q1[gi] = (gi >= 1) ? (q0[gi] & q0[gi-1]) : q0[gi];
      assign q2[gi] = (gi >= 2) ? (q1[gi] & q1[gi-2]) : q1[gi];
      assign q3[gi] = (gi >= 4) ? (q2[gi] & q2[gi-4]) : q2[gi];
      assign q4[gi] = (gi >= 8) ? (q3[gi] & q3[gi-8]) : q3[gi];
    end
  endgenerate
  wire       cy   = rup & q4[9];
  wire [9:0] frac = q0 ^ ({q4[8:0], 1'b1} & {10{rup}});

  // ---------------- exponent ----------------
  wire [4:0] e_c   = (p21 & cy) ? t2[4:0] : (p21 | cy) ? t1[4:0] : t0[4:0];
  wire [4:0] e_sub = {4'b0, fld[10]} + {4'b0, cy};
  wire [4:0] e_fin = sub_res ? e_sub : e_c;
  wire       ovf   = ~zero_in & ~sub_res &
                     ((p21 & cy) ? ovf2 : (p21 | cy) ? ovf1 : ovf0);
  wire       spec  = nan_in | inf_in | ovf;
  wire       kill  = spec | zero_in;

  assign y = { nan_in ? 1'b0 : (s_a ^ s_b),
               spec ? 5'h1F : zero_in ? 5'd0 : e_fin,
               nan_in ? 10'h200 : (frac & ~{10{kill}}) };
endmodule
