// fp_mul_e5f10 -- binary16 multiplier.
// LZC-normalised inputs, star multiply, prefix incrementer, candidate output mux.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire       s_y = a[15] ^ b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

  wire az = ~(|e_a);
  wire bz = ~(|e_b);
  wire zero_a = az & ~(|f_a);
  wire zero_b = bz & ~(|f_b);
  wire zero_in = zero_a | zero_b;
  wire inf_a  = (&e_a) & ~(|f_a);
  wire inf_b  = (&e_b) & ~(|f_b);
  wire nan_in = ((&e_a) & (|f_a)) | ((&e_b) & (|f_b))
              | (inf_a & zero_b) | (zero_a & inf_b);

  // ---- LZC of fraction, amt = 10 - pa ----
  wire        a3 = |f_a[9:8];
  wire [7:0]  av8 = a3 ? {6'b0, f_a[9:8]} : f_a[7:0];
  wire        a2 = |av8[7:4];
  wire [3:0]  av4 = a2 ? av8[7:4] : av8[3:0];
  wire        a1 = |av4[3:2];
  wire [1:0]  av2 = a1 ? av4[3:2] : av4[1:0];
  wire [3:0]  pa = {a3, a2, a1, av2[1]};

  wire        b3_ = |f_b[9:8];
  wire [7:0]  bv8 = b3_ ? {6'b0, f_b[9:8]} : f_b[7:0];
  wire        b2_ = |bv8[7:4];
  wire [3:0]  bv4 = b2_ ? bv8[7:4] : bv8[3:0];
  wire        b1_ = |bv4[3:2];
  wire [1:0]  bv2 = b1_ ? bv4[3:2] : bv4[1:0];
  wire [3:0]  pb = {b3_, b2_, b1_, bv2[1]};

  wire [3:0] amt_a = az ? (4'd10 - pa) : 4'd0;
  wire [3:0] amt_b = bz ? (4'd10 - pb) : 4'd0;

  wire [10:0] ma0 = {~az, f_a};
  wire [10:0] ma1 = amt_a[0] ? {ma0[9:0], 1'b0} : ma0;
  wire [10:0] ma2 = amt_a[1] ? {ma1[8:0], 2'b0} : ma1;
  wire [10:0] ma4 = amt_a[2] ? {ma2[6:0], 4'b0} : ma2;
  wire [10:0] m_a = amt_a[3] ? {ma4[2:0], 8'b0} : ma4;

  wire [10:0] mb0 = {~bz, f_b};
  wire [10:0] mb1 = amt_b[0] ? {mb0[9:0], 1'b0} : mb0;
  wire [10:0] mb2 = amt_b[1] ? {mb1[8:0], 2'b0} : mb1;
  wire [10:0] mb4 = amt_b[2] ? {mb2[6:0], 4'b0} : mb2;
  wire [10:0] m_b = amt_b[3] ? {mb4[2:0], 8'b0} : mb4;

  // ---- CSA tree multiplier (11 rows -> 2) ----
  wire [21:0] pp0  = m_b[0]  ? {11'b0, m_a}        : 22'b0;
  wire [21:0] pp1  = m_b[1]  ? {10'b0, m_a, 1'b0}  : 22'b0;
  wire [21:0] pp2  = m_b[2]  ? {9'b0,  m_a, 2'b0}  : 22'b0;
  wire [21:0] pp3  = m_b[3]  ? {8'b0,  m_a, 3'b0}  : 22'b0;
  wire [21:0] pp4  = m_b[4]  ? {7'b0,  m_a, 4'b0}  : 22'b0;
  wire [21:0] pp5  = m_b[5]  ? {6'b0,  m_a, 5'b0}  : 22'b0;
  wire [21:0] pp6  = m_b[6]  ? {5'b0,  m_a, 6'b0}  : 22'b0;
  wire [21:0] pp7  = m_b[7]  ? {4'b0,  m_a, 7'b0}  : 22'b0;
  wire [21:0] pp8  = m_b[8]  ? {3'b0,  m_a, 8'b0}  : 22'b0;
  wire [21:0] pp9  = m_b[9]  ? {2'b0,  m_a, 9'b0}  : 22'b0;
  wire [21:0] pp10 = m_b[10] ? {1'b0,  m_a, 10'b0} : 22'b0;

  wire [21:0] s10 = pp0 ^ pp1 ^ pp2;
  wire [21:0] c10 = ((pp0 & pp1) | (pp0 & pp2) | (pp1 & pp2)) << 1;
  wire [21:0] s11 = pp3 ^ pp4 ^ pp5;
  wire [21:0] c11 = ((pp3 & pp4) | (pp3 & pp5) | (pp4 & pp5)) << 1;
  wire [21:0] s12 = pp6 ^ pp7 ^ pp8;
  wire [21:0] c12 = ((pp6 & pp7) | (pp6 & pp8) | (pp7 & pp8)) << 1;
  wire [21:0] s13 = pp9 ^ pp10;
  wire [21:0] c13 = (pp9 & pp10) << 1;
  wire [21:0] s20 = s10 ^ c10 ^ s11;
  wire [21:0] c20 = ((s10 & c10) | (s10 & s11) | (c10 & s11)) << 1;
  wire [21:0] s21 = c11 ^ s12 ^ c12;
  wire [21:0] c21 = ((c11 & s12) | (c11 & c12) | (s12 & c12)) << 1;
  wire [21:0] s22 = s13 ^ c13;
  wire [21:0] c22 = (s13 & c13) << 1;
  wire [21:0] s30 = s20 ^ c20 ^ s21;
  wire [21:0] c30 = ((s20 & c20) | (s20 & s21) | (c20 & s21)) << 1;
  wire [21:0] s31 = c21 ^ s22 ^ c22;
  wire [21:0] c31 = ((c21 & s22) | (c21 & c22) | (s22 & c22)) << 1;
  wire [21:0] s40 = s30 ^ c30 ^ s31;
  wire [21:0] c40 = ((s30 & c30) | (s30 & s31) | (c30 & s31)) << 1;
  wire [21:0] s50 = s40 ^ c40 ^ c31;
  wire [21:0] c50 = ((s40 & c40) | (s40 & c31) | (c40 & c31)) << 1;

  // final adder: low 5 bits ripple (OR + carry), high 17 Sklansky prefix
  wire [5:0] lowsum = {1'b0, s50[4:0]} + {1'b0, c50[4:0]};
  wire       cin5   = lowsum[5];
  wire [16:0] hg = s50[21:5] & c50[21:5];
  wire [16:0] hp = s50[21:5] ^ c50[21:5];
  wire [16:0] g0 = {hg[16:1], hg[0] | (hp[0] & cin5)};
  wire [16:0] p0 = hp;
  wire [16:0] g1, p1, g2, p2, g4, p4, g8, p8, g16;
  genvar j;
  generate
    for (j = 0; j < 17; j = j + 1) begin : L1
      assign g1[j] = (j >= 1) ? (g0[j] | (p0[j] & g0[j-1])) : g0[j];
      assign p1[j] = (j >= 1) ? (p0[j] & p0[j-1]) : p0[j];
    end
    for (j = 0; j < 17; j = j + 1) begin : L2
      assign g2[j] = (j >= 2) ? (g1[j] | (p1[j] & g1[j-2])) : g1[j];
      assign p2[j] = (j >= 2) ? (p1[j] & p1[j-2]) : p1[j];
    end
    for (j = 0; j < 17; j = j + 1) begin : L4
      assign g4[j] = (j >= 4) ? (g2[j] | (p2[j] & g2[j-4])) : g2[j];
      assign p4[j] = (j >= 4) ? (p2[j] & p2[j-4]) : p2[j];
    end
    for (j = 0; j < 17; j = j + 1) begin : L8
      assign g8[j] = (j >= 8) ? (g4[j] | (p4[j] & g4[j-8])) : g4[j];
      assign p8[j] = (j >= 8) ? (p4[j] & p4[j-8]) : p4[j];
    end
    for (j = 0; j < 17; j = j + 1) begin : L16
      assign g16[j] = (j >= 16) ? (g8[j] | (p8[j] & g8[j-16])) : g8[j];
    end
  endgenerate
  wire [16:0] hisum = hp ^ {g16[15:0], cin5};
  wire [21:0] prod = {hisum, lowsum[4:0]};
  wire b21 = hisum[16];

  // ---- effective exponent sum ----
  wire signed [6:0] ea_eff = {2'b00, (az ? 5'd1 : e_a)};
  wire signed [6:0] eb_eff = {2'b00, (bz ? 5'd1 : e_b)};
  wire signed [6:0] Sp = (ea_eff - {3'b000, amt_a}) + (eb_eff - {3'b000, amt_b});

  wire normal = (Sp >= 7'sd16);
  wire [3:0] sub_r = 4'd20 - Sp[3:0];
  wire t3 = ~normal & sub_r[3];
  wire t2 =  normal | sub_r[2];
  wire t1 = ~normal & sub_r[1];
  wire t0 = normal ? b21 : sub_r[0];

  // ---- barrel >>16 then 8,4,2 (early), 1 (late) ----
  wire [32:0] W  = {prod, 11'b0};
  wire [16:0] A  = W[32:16];
  wire        kA = |W[15:0];
  wire [16:0] B  = t3 ? {8'b0, A[16:8]} : A;
  wire        kB = kA | (t3 & (|A[7:0]));
  wire [16:0] C  = t2 ? {4'b0, B[16:4]} : B;
  wire        kC = kB | (t2 & (|B[3:0]));
  wire [16:0] D  = t1 ? {2'b0, C[16:2]} : C;
  wire        kD = kC | (t1 & (|C[1:0]));
  wire [16:0] E  = t0 ? {1'b0, D[16:1]} : D;
  wire        sticky = kD | (t0 & D[0]);

  wire        guard    = E[0];
  wire [10:0] mant_pre = E[11:1];
  wire        round_up = guard & (sticky | mant_pre[0]);

  // ---- prefix-AND incrementer ----
  wire [10:0] h = mant_pre;
  wire [10:0] A1, A2, A4, A8;
  genvar i;
  generate
    for (i = 0; i < 11; i = i + 1) begin : INC
      assign A1[i] = (i >= 1) ? (h[i] & h[i-1]) : h[i];
      assign A2[i] = (i >= 2) ? (A1[i] & A1[i-2]) : A1[i];
      assign A4[i] = (i >= 4) ? (A2[i] & A2[i-4]) : A2[i];
      assign A8[i] = (i >= 8) ? (A4[i] & A4[i-8]) : A4[i];
    end
  endgenerate
  wire [10:0] ic;
  assign ic[0] = round_up;
  generate
    for (i = 1; i < 11; i = i + 1) begin : ICC
      assign ic[i] = round_up & A8[i-1];
    end
  endgenerate
  wire [10:0] mr = h ^ ic;
  wire carry11 = round_up & A8[10];
  wire m10 = mr[10];

  // ---- exponent candidates (early) ----
  wire signed [6:0] c0 = Sp - 7'sd15;
  wire signed [6:0] c1 = Sp - 7'sd14;
  wire signed [6:0] c2 = Sp - 7'sd13;
  wire ov0 = (Sp >= 7'sd46), ov1 = (Sp >= 7'sd45), ov2 = (Sp >= 7'sd44);
  wire po0 = normal,          po1 = (Sp >= 7'sd15), po2 = (Sp >= 7'sd14);

  wire [4:0] ex0 = ov0 ? 5'h1F : po0 ? c0[4:0] : {4'b0, m10};
  wire [4:0] ex1 = ov1 ? 5'h1F : po1 ? c1[4:0] : {4'b0, m10};
  wire [4:0] ex2 = ov2 ? 5'h1F : c2[4:0];

  wire [9:0] fr_nc = mr[9:0];
  wire [9:0] fr_c  = mr[10:1];
  wire [14:0] v00 = {ex0, ov0 ? 10'b0 : fr_nc};
  wire [14:0] v01 = {ex1, ov1 ? 10'b0 : fr_c};
  wire [14:0] v10 = {ex1, ov1 ? 10'b0 : fr_nc};
  wire [14:0] v11 = {ex2, ov2 ? 10'b0 : fr_c};
  wire [14:0] vmain = carry11 ? (b21 ? v11 : v01) : (b21 ? v10 : v00);

  // ---- early overrides ----
  wire tiny    = (Sp <= 7'sd4);
  wire tiny_nz = (Sp == 7'sd4) & b21 & (|prod[20:0]);
  wire ov_en   = nan_in | inf_a | inf_b | tiny | zero_in;
  wire [15:0] ov_val = nan_in ? 16'h7E00
                     : (inf_a | inf_b) ? {s_y, 15'h7C00}
                     : {s_y, 14'b0, tiny_nz};

  assign y = ov_en ? ov_val : {s_y, vmain};
endmodule
