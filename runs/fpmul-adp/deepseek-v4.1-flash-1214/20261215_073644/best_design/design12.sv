// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Value = prod * 2^(esum-50), prod = m_a*m_b (22b), esum = ea_eff+eb_eff.
// Q = lz(m_a)+lz(m_b) comes straight from the inputs (fast priority encoders on
// {~ez,f}), so prod's msb index is k = 20-Q+p21 with p21 = prod[21-Q]; the
// normalisation shift is therefore known long before the product.
module fp_mul_e5f10 (input [15:0] a, input [15:0] b, output [15:0] y);

  // ---------------- unpack / classify (wide gates split into 2-input trees) ----
  wire s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],   f_b = b[9:0];

  wire ez_a = ~((e_a[4] | e_a[3]) | (e_a[2] | (e_a[1] | e_a[0])));
  wire ez_b = ~((e_b[4] | e_b[3]) | (e_b[2] | (e_b[1] | e_b[0])));
  wire em_a = (e_a[4] & e_a[3]) & (e_a[2] & (e_a[1] & e_a[0]));
  wire em_b = (e_b[4] & e_b[3]) & (e_b[2] & (e_b[1] & e_b[0]));
  wire fz_a = ~((f_a[9] | f_a[8] | f_a[7] | f_a[6] | f_a[5]) |
                (f_a[4] | f_a[3] | f_a[2] | f_a[1] | f_a[0]));
  wire fz_b = ~((f_b[9] | f_b[8] | f_b[7] | f_b[6] | f_b[5]) |
                (f_b[4] | f_b[3] | f_b[2] | f_b[1] | f_b[0]));

  wire zero_a = ez_a & fz_a, zero_b = ez_b & fz_b;
  wire nan_a  = em_a & ~fz_a, nan_b = em_b & ~fz_b;
  wire inf_a  = em_a & fz_a,  inf_b = em_b & fz_b;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  // effective significands / exponents (subnormal: exponent field = 1)
  wire [10:0] m_a = {~ez_a, f_a};
  wire [10:0] m_b = {~ez_b, f_b};
  wire [5:0] ea_e = {1'b0, e_a[4:1], e_a[0] | ez_a};
  wire [5:0] eb_e = {1'b0, e_b[4:1], e_b[0] | ez_b};
  wire [5:0] esum = ea_e + eb_e;                     // 2..62

  // ---------------- fast leading-zero count of m_a, m_b ----------------
  wire [10:0] wa = {~ez_a, f_a};
  wire Ga2 = |wa[10:7];
  wire Ga1 = |wa[6:3];
  wire [1:0] la4 = {~wa[10] & ~wa[9], ~wa[10] & (wa[9] | ~wa[8])};
  wire [1:0] la3 = {~wa[6] & ~wa[5],  ~wa[6] & (wa[5] | ~wa[4])};
  wire [1:0] la2 = {~wa[2] & ~wa[1],  ~wa[2] & (wa[1] | ~wa[0])};
  wire [3:0] lza = Ga2 ? {2'b00, la4} : (Ga1 ? {2'b01, la3} : {2'b10, la2});

  wire [10:0] wb = {~ez_b, f_b};
  wire Gb2 = |wb[10:7];
  wire Gb1 = |wb[6:3];
  wire [1:0] lb4 = {~wb[10] & ~wb[9], ~wb[10] & (wb[9] | ~wb[8])};
  wire [1:0] lb3 = {~wb[6] & ~wb[5],  ~wb[6] & (wb[5] | ~wb[4])};
  wire [1:0] lb2 = {~wb[2] & ~wb[1],  ~wb[2] & (wb[1] | ~wb[0])};
  wire [3:0] lzb = Gb2 ? {2'b00, lb4} : (Gb1 ? {2'b01, lb3} : {2'b10, lb2});

  // ---------------- shift amount / exponent candidates ----------------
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

  wire t_ge31 = ~t0[6] & (t0[5] | (&t0[4:0]));
  wire t_is30 = (t0 == 7'd30);
  wire t_is29 = (t0 == 7'd29);

  // ---------------- significand product ----------------
  wire [21:0] prod = m_a * m_b;

  // ---------------- right shift with sticky (width trimmed to bits 0..12) ------
  wire [22:0] v0 = {prod, 1'b0};
  wire [22:0] v1 = M0[0] ? {1'b0,  v0[22:1]}  : v0;
  wire [22:0] v2 = M0[1] ? {2'b0,  v1[22:2]}  : v1;
  wire [22:0] v3 = M0[2] ? {4'b0,  v2[22:4]}  : v2;
  wire [22:0] v4 = M0[3] ? {8'b0,  v3[22:8]}  : v3;
  wire [12:0] v5 = M0[4] ? {13'b0, v4[22:16]} : v4[12:0];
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
  wire [9:0] frac = q0 ^ ({q4[8:0], 1'b1} & {10{rup}});
  wire       cy   = rup & (&q0);

  // ---------------- outputs precomputed for both rounding-carry cases ----------------
  wire [4:0] e_c0 = p21 ? t1[4:0] : t0[4:0];
  wire [4:0] e_c1 = p21 ? t2[4:0] : t1[4:0];
  wire [4:0] e_s0 = {4'b0, fld[10]};
  wire [4:0] e_s1 = {4'b0, fld[10]} + 5'd1;
  wire [4:0] e_f0 = sub_res ? e_s0 : e_c0;
  wire [4:0] e_f1 = sub_res ? e_s1 : e_c1;

  wire ovf0 = ~zero_in & ~sub_res & (t_ge31 | (t_is30 & p21));
  wire ovf1 = ~zero_in & ~sub_res & (t_ge31 | t_is30 | (t_is29 & p21));
  wire spec0 = nan_in | inf_in | ovf0;
  wire spec1 = nan_in | inf_in | ovf1;

  wire [4:0] exp0 = {5{spec0}} | (e_f0 & {5{~zero_in}});
  wire [4:0] exp1 = {5{spec1}} | (e_f1 & {5{~zero_in}});
  wire [9:0] frac0 = { nan_in | (frac[9] & ~(spec0 | zero_in)),
                       frac[8:0] & {9{~(spec0 | zero_in)}} };
  wire [9:0] frac1 = { nan_in | (frac[9] & ~(spec1 | zero_in)),
                       frac[8:0] & {9{~(spec1 | zero_in)}} };

  assign y = { (s_a ^ s_b) & ~nan_in, cy ? exp1 : exp0, cy ? frac1 : frac0 };
endmodule
