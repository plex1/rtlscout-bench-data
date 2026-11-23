// fp_mul_e5f10 -- binary16 multiplier. Subnormal inputs pre-normalised so the
// product leading one is always bit 20/21; shift amount is exponent-derived
// (early) except one late bit (prod[21]). 4-stage sticky barrel, late stage last.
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

  // ---- leading-one position of fraction (4-bit, 0 when f==0) ----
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

  // left-shift amount to put leading one at bit 10 (only for subnormals)
  wire [3:0] amt_a = az ? (4'd10 - pa) : 4'd0;   // 0..10
  wire [3:0] amt_b = bz ? (4'd10 - pb) : 4'd0;

  // 11-bit left barrels (stages 1,2,4,8)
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

  wire [21:0] prod = m_a * m_b;
  wire b21 = prod[21];

  // ---- effective exponent sum S' = ea_eff - amt_a + eb_eff - amt_b ----
  wire signed [6:0] ea_eff = {2'b00, (az ? 5'd1 : e_a)};
  wire signed [6:0] eb_eff = {2'b00, (bz ? 5'd1 : e_b)};
  wire signed [6:0] Sp = (ea_eff - {3'b000, amt_a}) + (eb_eff - {3'b000, amt_b});

  wire normal = (Sp >= 7'sd16);
  wire [3:0] sub_r = 4'd20 - Sp[3:0];      // (36-S') low 4 bits, valid 5<=S'<=15
  wire t3 = ~normal & sub_r[3];
  wire t2 =  normal | sub_r[2];
  wire t1 = ~normal & sub_r[1];
  wire t0 = normal ? b21 : sub_r[0];       // only late select

  // ---- barrel: fixed >>16 then stages 8,4,2 (early), 1 (late) ----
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
  wire [11:0] mant_round = {1'b0, mant_pre} + {11'b0, round_up};
  wire        carry11  = mant_round[11];
  wire [9:0]  frac     = carry11 ? mant_round[10:1] : mant_round[9:0];

  // ---- exponent: precomputed candidates, late 4:1 select ----
  wire signed [6:0] c0 = Sp - 7'sd15;
  wire signed [6:0] c1 = Sp - 7'sd14;
  wire signed [6:0] c2 = Sp - 7'sd13;
  wire signed [6:0] expc = carry11 ? (b21 ? c2 : c1) : (b21 ? c1 : c0);
  wire ov0 = (Sp >= 7'sd46), ov1 = (Sp >= 7'sd45), ov2 = (Sp >= 7'sd44);
  wire po0 = normal,          po1 = (Sp >= 7'sd15), po2 = (Sp >= 7'sd14);
  wire overflow = carry11 ? (b21 ? ov2 : ov1) : (b21 ? ov1 : ov0);
  wire exp_pos  = carry11 ? (b21 ? po2 : po1) : (b21 ? po1 : po0);
  wire [4:0] expf = zero_in ? 5'd0
                  : exp_pos ? expc[4:0] : {4'b0, mant_round[10]};

  // ---- tiny results: S'<=3 -> 0 ; S'==4 -> 1 ulp iff prod > 2^21 ----
  wire tiny    = (Sp <= 7'sd4);
  wire tiny_nz = (Sp == 7'sd4) & b21 & (|prod[20:0]);

  assign y = nan_in ? 16'h7E00
           : (inf_a | inf_b | overflow) ? {s_y, 15'h7C00}
           : tiny ? {s_y, 14'b0, tiny_nz}
           : {s_y, expf, frac};
endmodule
