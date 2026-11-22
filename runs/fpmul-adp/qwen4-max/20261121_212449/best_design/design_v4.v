// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Raw significand product; shift amount computed from inputs in parallel with
// the multiplier; single 5-stage funnel shifter; 12-bit window + conditional
// 1-bit realign; carry-select rounding.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire       sa = a[15], sb = b[15];
  wire [4:0] ea = a[14:10], eb = b[14:10];
  wire [9:0] fa = a[9:0],  fb = b[9:0];

  wire eaz = ~|ea, ebz = ~|eb;
  wire eao = &ea,  ebo = &eb;
  wire faz = ~|fa, fbz = ~|fb;
  wire za = eaz & faz, zb = ebz & fbz;
  wire ia = eao & faz, ib = ebo & fbz;
  wire nanx = (eao & ~faz) | (ebo & ~fbz) | (ia & zb) | (za & ib);
  wire infx = ia | ib;
  wire zeroin = za | zb;
  wire sy = sa ^ sb;

  // leading-zero counts of fractions (parallel logic; don't-care when 0)
  wire [3:0] lza = { ~|fa[9:2],
                     ~|fa[9:6] & |fa[5:2],
                     (~|fa[9:8] & |fa[7:6]) | (~|fa[9:4] & |fa[3:2]),
                     (~fa[9] & fa[8]) | (~|fa[9:7] & fa[6]) | (~|fa[9:5] & fa[4])
                       | (~|fa[9:3] & fa[2]) | (~|fa[9:1] & fa[0]) };
  wire [3:0] lzb = { ~|fb[9:2],
                     ~|fb[9:6] & |fb[5:2],
                     (~|fb[9:8] & |fb[7:6]) | (~|fb[9:4] & |fb[3:2]),
                     (~fb[9] & fb[8]) | (~|fb[9:7] & fb[6]) | (~|fb[9:5] & fb[4])
                       | (~|fb[9:3] & fb[2]) | (~|fb[9:1] & fb[0]) };
  wire [4:0] la = eaz ? ({1'b0, lza} + 5'd1) : 5'd0;
  wire [4:0] lb = ebz ? ({1'b0, lzb} + 5'd1) : 5'd0;
  wire [4:0] L  = la + lb;                    // 0..20

  wire [5:0] eas = {1'b0, ea} + {5'b0, eaz};  // 1..31
  wire [5:0] ebs = {1'b0, eb} + {5'b0, ebz};
  wire [5:0] esum = eas + ebs;                // 2..62
  wire signed [6:0] E0 = $signed({1'b0, esum}) - $signed({2'b0, L}); // -18..62

  // raw significand product; Pn = P << L is the normalized product
  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [21:0] P = ma * mb;

  // funnel shift u: sub: u = 26-esum (1..24); normal: u = 10-L (0..10)
  wire is_sub = (E0 <= 7'sd15);
  wire [5:0] u_sub  = 6'd26 - esum;
  wire [5:0] u_norm = 6'd10 - {1'b0, L};
  wire [4:0] u = is_sub ? u_sub[4:0] : u_norm[4:0];

  // F[k] = P[k+u-24]; Qp = P>>u (12 bits), gp = P[u-1], stkp = |P[u-2:0]
  wire [45:0] F = {P, 24'b0} >> u;
  wire [11:0] Qp   = F[35:24];
  wire        gp   = F[23];
  wire        stkp = |F[22:0];

  // conditional 1-bit realign when Qp[11] set (normal wide product only)
  wire        r   = Qp[11];
  wire [10:0] Q   = r ? Qp[11:1] : Qp[10:0];
  wire        g   = r ? Qp[0] : gp;
  wire        stk = stkp | (r & gp);

  // round to nearest, ties to even (increment in parallel with sticky tree)
  wire [11:0] Qinc = {1'b0, Q} + 12'd1;
  wire rnd = g & (stk | Q[0]);
  wire [11:0] Qr = rnd ? Qinc : {1'b0, Q};
  wire carry = Qr[11];

  // exponent (normal path): E0 - 15 + r + carry; overflow thresholds early
  wire ovf_hi = (E0 >= 7'sd46);
  wire ovf_45 = (E0 == 7'sd45);
  wire ovf_44 = (E0 == 7'sd44);
  wire ovf = ovf_hi | (ovf_45 & (r | carry)) | (ovf_44 & r & carry);
  wire [5:0] expn = {1'b0, E0[4:0]} - 6'd15 + {5'b0, r} + {5'b0, carry};

  wire [4:0] expc = is_sub ? {3'b0, Qr[11:10]} : (ovf ? 5'd31 : expn[4:0]);
  wire [9:0] fracc = (ovf | carry) ? 10'd0 : Qr[9:0];

  wire isinf = ~nanx & (infx | ovf);
  assign y = nanx ? 16'h7E00 :
             isinf ? {sy, 5'd31, 10'd0} :
             zeroin ? {sy, 15'b0} : {sy, expc, fracc};
endmodule
