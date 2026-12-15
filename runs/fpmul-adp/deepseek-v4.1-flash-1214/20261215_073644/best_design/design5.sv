// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Explicit CSA-tree significand multiplier + Sklansky prefix adder.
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
  wire [4:0] Q = {1'b0, lza} + {1'b0, lzb};                  // 0..20
  wire [6:0] Q7  = {2'b0, Q};
  wire [6:0] es7 = {1'b0, esum};
  wire [6:0] A7  = 7'd10 - Q7;                               // normal shift  k-10
  wire [6:0] B7  = 7'd26 - es7;                              // subnormal shift
  wire [6:0] t0  = es7 - Q7 - 7'd15;                         // exp base (two's compl)
  wire [6:0] t1  = t0 + 7'd1;
  wire [6:0] t2  = t0 + 7'd2;
  wire sub_res = t0[6] | ~(|t0[5:0]);                        // t0 <= 0
  wire [4:0] M0 = sub_res ? B7[4:0] : A7[4:0];

  // ---------------- significand product: CSA tree ----------------
  // prod = f_a*f_b + 2^10*(ha*f_b + hb*f_a) + 2^20*ha*hb
  wire ha = ~ez_a, hb = ~ez_b;
  wire [21:0] pp0 = {12'b0, (f_a & {10{f_b[0]}})};
  wire [21:0] pp1 = {11'b0, (f_a & {10{f_b[1]}}), 1'b0};
  wire [21:0] pp2 = {10'b0, (f_a & {10{f_b[2]}}), 2'b0};
  wire [21:0] pp3 = {9'b0,  (f_a & {10{f_b[3]}}), 3'b0};
  wire [21:0] pp4 = {8'b0,  (f_a & {10{f_b[4]}}), 4'b0};
  wire [21:0] pp5 = {7'b0,  (f_a & {10{f_b[5]}}), 5'b0};
  wire [21:0] pp6 = {6'b0,  (f_a & {10{f_b[6]}}), 6'b0};
  wire [21:0] pp7 = {5'b0,  (f_a & {10{f_b[7]}}), 7'b0};
  wire [21:0] pp8 = {4'b0,  (f_a & {10{f_b[8]}}), 8'b0};
  wire [21:0] pp9 = {3'b0,  (f_a & {10{f_b[9]}}), 9'b0};
  wire [21:0] pp10 = {2'b0, (f_b & {10{ha}}), 10'b0};
  wire [21:0] pp11 = {2'b0, (f_a & {10{hb}}), 10'b0};
  wire [21:0] pp12 = {1'b0, (ha & hb), 20'b0};

  function [21:0] csas;   // sum of 3 rows
    input [21:0] x, y2, z;
    begin csas = x ^ y2 ^ z; end
  endfunction
  function [21:0] csac;   // carry of 3 rows (shifted)
    input [21:0] x, y2, z;
    begin csac = {((x & y2) | (x & z) | (y2 & z)), 1'b0}; end
  endfunction

  // L1: 13 rows -> 9
  wire [21:0] sa1 = csas(pp0, pp1, pp2),   ca1 = csac(pp0, pp1, pp2);
  wire [21:0] sa2 = csas(pp3, pp4, pp5),   ca2 = csac(pp3, pp4, pp5);
  wire [21:0] sa3 = csas(pp6, pp7, pp8),   ca3 = csac(pp6, pp7, pp8);
  wire [21:0] sa4 = csas(pp9, pp10, pp11), ca4 = csac(pp9, pp10, pp11);
  // L2: 9 rows -> 6
  wire [21:0] sb1 = csas(sa1, ca1, sa2),   cb1 = csac(sa1, ca1, sa2);
  wire [21:0] sb2 = csas(ca2, sa3, ca3),   cb2 = csac(ca2, sa3, ca3);
  wire [21:0] sb3 = csas(sa4, ca4, pp12),  cb3 = csac(sa4, ca4, pp12);
  // L3: 6 rows -> 4
  wire [21:0] sc1 = csas(sb1, cb1, sb2),   cc1 = csac(sb1, cb1, sb2);
  wire [21:0] sc2 = csas(cb2, sb3, cb3),   cc2 = csac(cb2, sb3, cb3);
  // L4: 4 rows -> 3
  wire [21:0] sd1 = csas(sc1, cc1, sc2),   cd1 = csac(sc1, cc1, sc2);
  // L5: 3 rows -> 2
  wire [21:0] u1 = csas(sd1, cd1, cc2),    v1 = csac(sd1, cd1, cc2);

  // ---------------- 22-bit Sklansky prefix adder: prod = u1 + v1 ----------------
  localparam PW = 22;
  wire [PW-1:0] pa = u1, pb = v1;
  wire [6*PW-1:0] pg, pp;
  assign pg[PW-1:0] = pa & pb;
  assign pp[PW-1:0] = pa ^ pb;
  genvar gl, gi;
  generate
    for (gl = 0; gl < 5; gl = gl + 1) begin : g_pl
      for (gi = 0; gi < PW; gi = gi + 1) begin : g_pb
        if ((gi >> gl) & 1) begin : g_comb
          localparam integer pj = (gi & ~((1 << (gl+1)) - 1)) + (1 << gl) - 1;
          assign pg[(gl+1)*PW + gi] = pg[gl*PW + gi] | (pp[gl*PW + gi] & pg[gl*PW + pj]);
          assign pp[(gl+1)*PW + gi] = pp[gl*PW + gi] & pp[gl*PW + pj];
        end else begin : g_pass
          assign pg[(gl+1)*PW + gi] = pg[gl*PW + gi];
          assign pp[(gl+1)*PW + gi] = pp[gl*PW + gi];
        end
      end
    end
  endgenerate
  wire [PW-1:0] psum = pp[PW-1:0] ^ {pg[5*PW + PW-2:5*PW], 1'b0};
  wire [21:0] prod = psum;

  // ---------------- right shift with sticky ----------------
  wire [22:0] v0 = {prod, 1'b0};
  wire [22:0] v1s = M0[0] ? {1'b0,  v0[22:1]}  : v0;
  wire [22:0] v2s = M0[1] ? {2'b0,  v1s[22:2]} : v1s;
  wire [22:0] v3s = M0[2] ? {4'b0,  v2s[22:4]} : v2s;
  wire [22:0] v4s = M0[3] ? {8'b0,  v3s[22:8]} : v3s;
  wire [22:0] v5s = M0[4] ? {16'b0, v4s[22:16]} : v4s;
  wire st = (M0[0] & v0[0]) | (M0[1] & (|v1s[1:0])) | (M0[2] & (|v2s[3:0])) |
            (M0[3] & (|v3s[7:0])) | (M0[4] & (|v4s[15:0]));

  wire        p21  = v5s[12];
  wire        sel  = p21 & ~sub_res;
  wire [10:0] fld  = sel ? v5s[12:2] : v5s[11:1];
  wire        guard  = sel ? v5s[1] : v5s[0];
  wire        sticky = st | (sel & v5s[0]);
  wire        rup    = guard & (sticky | fld[0]);

  // ---------------- rounding: 10-bit fraction increment ----------------
  wire [10:0] fsum = {1'b0, fld[9:0]} + {10'b0, rup};
  wire        cy   = fsum[10];
  wire [9:0]  frac = fsum[9:0];

  // ---------------- exponent ----------------
  wire [6:0] E_norm = (p21 & cy) ? t2 : (p21 | cy) ? t1 : t0;
  wire [6:0] E_sub  = {6'b0, fld[10]} + {6'b0, cy};
  wire [6:0] E_fin  = sub_res ? E_sub : E_norm;
  wire       ovf    = ~zero_in & (E_fin[6] | E_fin[5] | (&E_fin[4:0]));
  wire       spec   = nan_in | inf_in | ovf;

  assign y = { nan_in ? 1'b0 : (s_a ^ s_b),
               spec ? 5'h1F : zero_in ? 5'd0 : E_fin[4:0],
               nan_in ? 10'h200 : (spec | zero_in) ? 10'd0 : frac };
endmodule
