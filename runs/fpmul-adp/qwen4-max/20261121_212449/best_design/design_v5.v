// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Raw significand product; shift control via carry-save logic in parallel with
// multiplier; 5-stage funnel with in-shift sticky accumulation; carry-select
// rounding; precomputed exponent candidates.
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
  wire [3:0] la0 = {4{eaz}} & lza;   // masked lz (no +1; folded into constants)
  wire [3:0] lb0 = {4{ebz}} & lzb;

  // D = E0 - 16 = ea + eb - la0 - lb0 - 16  (mod 128, signed 7-bit)
  //   = ea + eb + ~la0 + ~lb0 + 18
  wire [6:0] nla = {3'b0, ~la0};
  wire [6:0] nlb = {3'b0, ~lb0};
  wire [6:0] d_s1 = {2'b0, ea} ^ {2'b0, eb} ^ nla;
  wire [6:0] d_c1 = (({2'b0, ea} & {2'b0, eb}) | ({2'b0, ea} & nla) | ({2'b0, eb} & nla)) << 1;
  wire [6:0] d_s2 = d_s1 ^ d_c1 ^ nlb;
  wire [6:0] d_c2 = ((d_s1 & d_c1) | (d_s1 & nlb) | (d_c1 & nlb)) << 1;
  wire [6:0] d_s3 = d_s2 ^ d_c2 ^ 7'd82;
  wire [6:0] d_c3 = ((d_s2 & d_c2) | (d_s2 & 7'd82) | (d_c2 & 7'd82)) << 1;
  wire [6:0] D = d_s3 + d_c3;
  wire is_sub = D[6];

  // u_sub = 26 - ea - eb - eaz - ebz (mod 32) = ~ea + ~eb + (28-eaz-ebz)
  wire [4:0] cs = 5'd28 - {4'b0, eaz} - {4'b0, ebz};
  wire [4:0] us_s = ~ea ^ ~eb ^ cs;
  wire [4:0] us_c = ((~ea & ~eb) | (~ea & cs) | (~eb & cs)) << 1;
  wire [4:0] u_sub = us_s + us_c;

  // u_norm = 10 - eaz - ebz - la0 - lb0 (mod 32) = ~la0 + ~lb0 + (12-eaz-ebz)
  wire [4:0] cn = 5'd12 - {4'b0, eaz} - {4'b0, ebz};
  wire [4:0] un_s = {1'b0, ~la0} ^ {1'b0, ~lb0} ^ cn;
  wire [4:0] un_c = (({1'b0, ~la0} & {1'b0, ~lb0}) | ({1'b0, ~la0} & cn) | ({1'b0, ~lb0} & cn)) << 1;
  wire [4:0] u_norm = un_s + un_c;

  wire [4:0] u = is_sub ? u_sub : u_norm;

  // raw significand product
  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [21:0] P = ma * mb;

  // funnel shift, large stages first, sticky accumulated in-shift
  wire [45:0] f0 = {P, 24'b0};
  wire [45:0] f1 = u[4] ? (f0 >> 16) : f0;
  wire        a1 = u[4] & (|f0[38:23]);
  wire [45:0] f2 = u[3] ? (f1 >> 8) : f1;
  wire        a2 = a1 | (u[3] & (|f1[30:23]));
  wire [45:0] f3 = u[2] ? (f2 >> 4) : f2;
  wire        a3 = a2 | (u[2] & (|f2[26:23]));
  wire [45:0] f4 = u[1] ? (f3 >> 2) : f3;
  wire        a4 = a3 | (u[1] & (|f3[24:23]));
  wire [45:0] f5 = u[0] ? (f4 >> 1) : f4;
  wire        stkp = a4 | (u[0] & f4[23]);

  wire [11:0] Qp = f5[35:24];
  wire        gp = f5[23];

  // conditional 1-bit realign when Qp[11] set (normal wide product only)
  wire        r   = Qp[11];
  wire [10:0] Q   = r ? Qp[11:1] : Qp[10:0];
  wire        g   = r ? Qp[0] : gp;
  wire        stk = stkp | (r & gp);

  // round to nearest, ties to even
  wire [11:0] Qinc = {1'b0, Q} + 12'd1;
  wire rnd = g & (stk | Q[0]);
  wire [11:0] Qr = rnd ? Qinc : {1'b0, Q};
  wire carry = Qr[11];

  // exponent candidates precomputed; overflow from D
  wire [4:0] D1 = D[4:0] + 5'd1;
  wire [4:0] D2 = D[4:0] + 5'd2;
  wire [4:0] D3 = D[4:0] + 5'd3;
  wire [4:0] expn = carry ? (r ? D3 : D2) : (r ? D2 : D1);
  wire ovf_hi = ~D[6] & (D[5] | (&D[4:1]));
  wire ovf_45 = (D == 7'd29);
  wire ovf_44 = (D == 7'd28);
  wire ovf = ovf_hi | (ovf_45 & (r | carry)) | (ovf_44 & r & carry);

  wire [4:0] expc = is_sub ? {3'b0, Qr[11:10]} : (ovf ? 5'd31 : expn);
  wire [9:0] fracc = (ovf | carry) ? 10'd0 : Qr[9:0];

  wire isinf = ~nanx & (infx | ovf);
  assign y = nanx ? 16'h7E00 :
             isinf ? {sy, 5'd31, 10'd0} :
             zeroin ? {sy, 15'b0} : {sy, expc, fracc};
endmodule
