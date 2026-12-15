// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Key idea: the normalisation shift amount is computed from the *input* significands
// (their leading-zero counts are known long before the product), so the product only
// passes through one right shifter plus a 1-bit "extra" shift.
//   value = prod * 2^(esum-50),  k = msb index of prod = 21-Q,  Q = lz(m_a)+lz(m_b)
//   normal shift    A = k-10 = 11-Q
//   subnormal shift B = 26-esum
//   biased exp base t = esum-Q-14 = esum+k-35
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

  // ---------------- early: shift amount / exponent base ----------------
  wire [4:0] Q = {1'b0, lza} + {1'b0, lzb};          // 0..20
  wire signed [7:0] A = 8'sd10 - $signed({3'b0, Q});                 // normal shift (k-10)
  wire signed [7:0] B = 8'sd26 - $signed({2'b0, esum});              // subnormal shift
  wire sub_res = (A < B);
  wire signed [7:0] Mx = (A < B) ? B : A;
  wire [4:0] M0 = Mx[4:0];
  wire signed [7:0] t  = $signed({2'b0, esum}) - $signed({3'b0, Q}) - 8'sd15;
  wire [6:0] t0 = t[6:0];
  wire [6:0] t1 = t[6:0] + 7'd1;
  wire [6:0] t2 = t[6:0] + 7'd2;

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

  // prod[21-Q] = v5[11]; if it is 0 one more right shift is needed (normal results only)
  wire        p21   = v5[11];
  wire        extra = ~p21 & ~sub_res;
  wire [10:0] mant  = extra ? v5[12:2] : v5[11:1];
  wire        guard = extra ? v5[1] : v5[0];
  wire        sticky = st | (extra & v5[0]);
  wire        rup   = guard & (sticky | mant[0]);

  // ---------------- rounding increment: prefix AND of mant ----------------
  wire [10:0] pA = mant;
  wire [10:0] pB, pC, pD, pE;
  genvar gi;
  generate
    for (gi = 0; gi < 11; gi = gi + 1) begin : g_pfx
      assign pB[gi] = (gi >= 1) ? (pA[gi] & pA[gi-1]) : pA[gi];
      assign pC[gi] = (gi >= 2) ? (pB[gi] & pB[gi-2]) : pB[gi];
      assign pD[gi] = (gi >= 4) ? (pC[gi] & pC[gi-4]) : pC[gi];
      assign pE[gi] = (gi >= 8) ? (pD[gi] & pD[gi-8]) : pD[gi];
    end
  endgenerate
  wire [10:0] cin  = {pE[9:0], 1'b1};
  wire        cy   = rup & pE[9];                    // carry out of the fraction field
  wire [10:0] msum = mant ^ (cin & {11{rup}});

  // ---------------- exponent / packing ----------------
  wire [6:0] te    = (p21 & cy) ? t2 : (p21 | cy) ? t1 : t0;
  wire [6:0] E_fin = sub_res ? {6'b0, cy} : te;
  wire       ovf   = ~zero_in & (E_fin[6] | E_fin[5] | (&E_fin[4:0]));
  wire       spec  = nan_in | inf_in | ovf;

  assign y = { nan_in ? 1'b0 : (s_a ^ s_b),
               spec ? 5'h1F : zero_in ? 5'd0 : E_fin[4:0],
               nan_in ? 10'h200 : (spec | zero_in) ? 10'd0 : msum[9:0] };
endmodule
