// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Value = prod * 2^(esum-50) where prod = m_a*m_b (22b), esum = ea+eb.
// Q = lz(m_a)+lz(m_b) known from the inputs, so prod's msb index is k = 20-Q+p21
// with p21 = prod[21-Q].  Normalisation shift is computed early from the inputs.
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
  // lz(m) = lz({m,5'b0}) ; 0 for normal inputs, 1..10 for subnormal inputs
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
  wire signed [6:0] Q7  = $signed({2'b0, Q});
  wire signed [6:0] es7 = $signed({1'b0, esum});
  wire signed [6:0] A7  = 7'sd10 - Q7;                       // normal shift  k-10
  wire signed [6:0] B7  = 7'sd26 - es7;                      // subnormal shift
  wire signed [6:0] t0  = es7 - Q7 - 7'sd15;                 // exp base
  wire signed [6:0] t1  = t0 + 7'sd1;
  wire signed [6:0] t2  = t0 + 7'sd2;
  wire sub_res = t0[6] | ~(|t0[5:0]);                        // t0 <= 0
  wire [4:0] M0 = sub_res ? B7[4:0] : A7[4:0];

  // ---------------- significand product ----------------
  wire [21:0] prod = m_a * m_b;

  // ---------------- right shift with sticky ----------------
  wire [22:0] v0 = {prod, 1'b0};
  wire [22:0] v1 = M0[0] ? {1'b0,  v0[22:1]}  : v0;
  wire [22:0] v2 = M0[1] ? {2'b0,  v1[22:2]}  : v1;
  wire [22:0] v3 = M0[2] ? {4'b0,  v2[22:4]}  : v2;
  wire [22:0] v4 = M0[3] ? {8'b0,  v3[22:8]}  : v3;
  wire [22:0] v5 = M0[4] ? {16'b0, v4[22:16]} : v4;
  wire st = (M0[0] & v0[0]) | (M0[1] & (|v1[1:0])) | (M0[2] & (|v2[3:0])) |
            (M0[3] & (|v3[7:0])) | (M0[4] & (|v4[15:0]));

  // v5[j] = prod[j+M0-1].  sel=1: prod msb at 21-Q -> field = prod[21-Q:11-Q]
  wire        p21  = v5[12];
  wire        sel  = p21 & ~sub_res;
  wire [10:0] fld  = sel ? v5[12:2] : v5[11:1];
  wire        guard  = sel ? v5[1] : v5[0];
  wire        sticky = st | (sel & v5[0]);
  wire        rup    = guard & (sticky | fld[0]);

  // ---------------- rounding: 10-bit fraction increment with carry ----------------
  wire [10:0] fsum = {1'b0, fld[9:0]} + {10'b0, rup};
  wire        cy   = fsum[10];
  wire [9:0]  frac = fsum[9:0];

  // ---------------- exponent ----------------
  wire [6:0] E_norm = (p21 & cy) ? t2[6:0] : (p21 | cy) ? t1[6:0] : t0[6:0];
  wire [6:0] E_sub  = {6'b0, fld[10]} + {6'b0, cy};
  wire [6:0] E_fin  = sub_res ? E_sub : E_norm;
  wire       ovf    = ~zero_in & (E_fin[6] | E_fin[5] | (&E_fin[4:0]));
  wire       spec   = nan_in | inf_in | ovf;

  assign y = { nan_in ? 1'b0 : (s_a ^ s_b),
               spec ? 5'h1F : zero_in ? 5'd0 : E_fin[4:0],
               nan_in ? 10'h200 : (spec | zero_in) ? 10'd0 : frac };
endmodule
