// fp_mul_e5f10 -- IEEE binary16 multiplier (CSA-tree significand multiply).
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
  wire [5:0]  esum = ea_e + eb_e;

  // ---------------- leading-zero counts of the fraction fields ----------------
  wire [15:0] ua = {f_a, 6'b0};
  wire        a3 = ~|ua[15:8];
  wire [7:0]  ua1 = a3 ? ua[7:0] : ua[15:8];
  wire        a2 = ~|ua1[7:4];
  wire [3:0]  ua2 = a2 ? ua1[3:0] : ua1[7:4];
  wire        a1 = ~|ua2[3:2];
  wire [1:0]  ua3 = a1 ? ua2[1:0] : ua2[3:2];
  wire        a0 = ~ua3[1];
  wire [3:0]  lza = ez_a ? ({a3, a2, a1, a0} + 4'd1) : 4'd0;

  wire [15:0] ub = {f_b, 6'b0};
  wire        b3 = ~|ub[15:8];
  wire [7:0]  ub1 = b3 ? ub[7:0] : ub[15:8];
  wire        b2 = ~|ub1[7:4];
  wire [3:0]  ub2 = b2 ? ub1[3:0] : ub1[7:4];
  wire        b1 = ~|ub2[3:2];
  wire [1:0]  ub3 = b1 ? ub2[1:0] : ub2[3:2];
  wire        b0 = ~ub3[1];
  wire [3:0]  lzb = ez_b ? ({b3, b2, b1, b0} + 4'd1) : 4'd0;

  // ---------------- shift amount / exponent candidates ----------------
  wire [4:0] Q  = {1'b0, lza} + {1'b0, lzb};
  wire [6:0] Q7 = {2'b0, Q};
  wire [6:0] es7 = {1'b0, esum};
  wire [6:0] A7 = 7'd10 - Q7;
  wire [6:0] B7 = 7'd26 - es7;
  wire [6:0] t0 = es7 - Q7 - 7'd15;
  wire [6:0] t1 = t0 + 7'd1;
  wire [6:0] t2 = t0 + 7'd2;
  wire sub_res = t0[6] | ~(|t0[5:0]);
  wire [4:0] M0 = sub_res ? B7[4:0] : A7[4:0];

  wire t_ge31 = ~t0[6] & (t0[5] | (&t0[4:0]));
  wire t_is30 = (t0 == 7'd30);
  wire t_is29 = (t0 == 7'd29);

  // ---------------- significand product: CSA tree ----------------
  wire [21:0] pp0  = {11'b0, (m_a & {11{m_b[0]}})};
  wire [21:0] pp1  = {10'b0, (m_a & {11{m_b[1]}}), 1'b0};
  wire [21:0] pp2  = {9'b0,  (m_a & {11{m_b[2]}}), 2'b0};
  wire [21:0] pp3  = {8'b0,  (m_a & {11{m_b[3]}}), 3'b0};
  wire [21:0] pp4  = {7'b0,  (m_a & {11{m_b[4]}}), 4'b0};
  wire [21:0] pp5  = {6'b0,  (m_a & {11{m_b[5]}}), 5'b0};
  wire [21:0] pp6  = {5'b0,  (m_a & {11{m_b[6]}}), 6'b0};
  wire [21:0] pp7  = {4'b0,  (m_a & {11{m_b[7]}}), 7'b0};
  wire [21:0] pp8  = {3'b0,  (m_a & {11{m_b[8]}}), 8'b0};
  wire [21:0] pp9  = {2'b0,  (m_a & {11{m_b[9]}}), 9'b0};
  wire [21:0] pp10 = {1'b0,  (m_a & {11{m_b[10]}}), 10'b0};

  function [21:0] csas;
    input [21:0] x, y2, z;
    begin csas = x ^ y2 ^ z; end
  endfunction
  function [21:0] csac;
    input [21:0] x, y2, z;
    begin csac = {((x & y2) | (x & z) | (y2 & z)), 1'b0}; end
  endfunction

  // 11 rows -> 8 -> 6 -> 4 -> 3 -> 2
  wire [21:0] s1a = csas(pp0, pp1, pp2),  c1a = csac(pp0, pp1, pp2);
  wire [21:0] s1b = csas(pp3, pp4, pp5),  c1b = csac(pp3, pp4, pp5);
  wire [21:0] s1c = csas(pp6, pp7, pp8),  c1c = csac(pp6, pp7, pp8);

  wire [21:0] s2a = csas(s1a, c1a, s1b),  c2a = csac(s1a, c1a, s1b);
  wire [21:0] s2b = csas(c1b, s1c, c1c),  c2b = csac(c1b, s1c, c1c);

  wire [21:0] s3a = csas(s2a, c2a, s2b),  c3a = csac(s2a, c2a, s2b);
  wire [21:0] s3b = csas(c2b, pp9, pp10), c3b = csac(c2b, pp9, pp10);

  wire [21:0] s4a = csas(s3a, c3a, s3b),  c4a = csac(s3a, c3a, s3b);
  wire [21:0] s5a = csas(s4a, c4a, c3b),  c5a = csac(s4a, c4a, c3b);

  wire [21:0] prod = s5a + c5a;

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

  // ---------------- rounding ----------------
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

  // ---------------- outputs for both rounding-carry cases ----------------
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
