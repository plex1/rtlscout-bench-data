// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Value = prod * 2^(esum-50), prod = m_a*m_b (22b), esum = ea_eff+eb_eff.
// Q = lz(m_a)+lz(m_b) comes straight from the inputs, so prod's msb index is
// k = 20-Q+p21 with p21 = prod[21-Q]; the normalisation shift is known early.
// Significand product uses an explicit 5-level CSA tree + Sklansky prefix adder.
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

  // ---------------- significand product: CSA tree + Sklansky adder ----------------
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

  // L1: 11 -> 8 rows
  wire [21:0] s0 = csas(pp0, pp1, pp2), c0 = csac(pp0, pp1, pp2);
  wire [21:0] s1 = csas(pp3, pp4, pp5), c1 = csac(pp3, pp4, pp5);
  wire [21:0] s2 = csas(pp6, pp7, pp8), c2 = csac(pp6, pp7, pp8);
  // L2: 8 -> 6 rows
  wire [21:0] s3 = csas(s0, c0, s1),   c3 = csac(s0, c0, s1);
  wire [21:0] s4 = csas(c1, s2, c2),   c4 = csac(c1, s2, c2);
  // L3: 6 -> 4 rows
  wire [21:0] s5 = csas(s3, c3, s4),   c5 = csac(s3, c3, s4);
  wire [21:0] s6 = csas(c4, pp9, pp10), c6 = csac(c4, pp9, pp10);
  // L4: 4 -> 3 rows
  wire [21:0] s7 = csas(s5, c5, s6),   c7 = csac(s5, c5, s6);
  // L5: 3 -> 2 rows
  wire [21:0] s8 = csas(s7, c7, c6),   c8 = csac(s7, c7, c6);

  // 22-bit Sklansky prefix adder: prod = s8 + c8
  localparam PW = 22;
  wire [PW-1:0] pa = s8, pb = c8;
  wire [6*PW-1:0] pg, ppv;
  assign pg[PW-1:0]  = pa & pb;
  assign ppv[PW-1:0] = pa ^ pb;
  genvar gl, gi;
  generate
    for (gl = 0; gl < 5; gl = gl + 1) begin : g_pl
      for (gi = 0; gi < PW; gi = gi + 1) begin : g_pb
        if ((gi >> gl) & 1) begin : g_comb
          localparam integer pj = (gi & ~((1 << (gl+1)) - 1)) + (1 << gl) - 1;
          assign pg[(gl+1)*PW + gi]  = pg[gl*PW + gi] | (ppv[gl*PW + gi] & pg[gl*PW + pj]);
          assign ppv[(gl+1)*PW + gi] = ppv[gl*PW + gi] & ppv[gl*PW + pj];
        end else begin : g_pass
          assign pg[(gl+1)*PW + gi]  = pg[gl*PW + gi];
          assign ppv[(gl+1)*PW + gi] = ppv[gl*PW + gi];
        end
      end
    end
  endgenerate
  wire [21:0] prod = ppv[PW-1:0] ^ {pg[5*PW + PW-2:5*PW], 1'b0};

  // ---------------- right shift, largest shift first ----------------
  wire [22:0] v0 = {prod, 1'b0};
  wire [22:0] va = M0[4] ? {16'b0, v0[22:16]} : v0;
  wire [19:0] vb = M0[3] ? {5'b0, va[22:8]}   : va[19:0];
  wire [15:0] vc = M0[2] ? vb[19:4]           : vb[15:0];
  wire [13:0] vd = M0[1] ? vc[15:2]           : vc[13:0];
  wire [12:0] ve = M0[0] ? vd[13:1]           : vd[12:0];
  wire st = (M0[4] & (|v0[15:0])) | (M0[3] & (|va[7:0])) | (M0[2] & (|vb[3:0])) |
            (M0[1] & (|vc[1:0]))  | (M0[0] & vd[0]);

  wire        p21    = ve[12];
  wire        sel    = p21 & ~sub_res;
  wire [10:0] fld    = sel ? ve[12:2] : ve[11:1];
  wire        guard  = sel ? ve[1] : ve[0];
  wire        sticky = st | (sel & ve[0]);
  wire        rup    = guard & (sticky | fld[0]);

  // ---------------- rounding: prefix increment of the fraction ----------------
  wire [9:0] q0 = fld[9:0];
  wire [9:0] q1, q2, q3, q4;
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

  // ---------------- carry-select outputs ----------------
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

  wire       kill  = cy ? (spec1 | zero_in) : (spec0 | zero_in);
  wire       spc   = cy ? spec1 : spec0;
  wire [4:0] e_fin = cy ? e_f1 : e_f0;

  assign y = { (s_a ^ s_b) & ~nan_in,
               {5{spc}} | (e_fin & {5{~zero_in}}),
               (frac[9] & ~kill) | nan_in,
               frac[8:0] & {9{~kill}} };
endmodule
