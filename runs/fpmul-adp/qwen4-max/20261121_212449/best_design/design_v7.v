// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Raw significand product; input-parallel shift control; 4-stage main funnel
// with in-shift sticky; narrow deep-subnormal bypass; shared incrementer.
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
  wire sy = sa ^ sb;
  wire subany = eaz | ebz;
  wire subxor = eaz ^ ebz;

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
  wire [3:0] la0 = {4{eaz}} & lza;
  wire [3:0] lb0 = {4{ebz}} & lzb;

  // D = E0 - 16 = ea + eb + ~la0 + ~lb0 + 82 (mod 128, signed 7-bit)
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

  wire [5:0] eas = {1'b0, ea | {4'b0, eaz}};  // max(ea,1), no adder
  wire [5:0] ebs = {1'b0, eb | {4'b0, ebz}};
  wire [5:0] esum = eas + ebs;                // 2..62
  wire deep = (esum <= 6'd10);                // result exp always 0

  // u_sub = ~ea + ~eb + cs (mod 32), cs = 28-eaz-ebz
  wire [4:0] cs = {2'b11, ~subany, subany, subxor};
  wire [4:0] us_s = ~ea ^ ~eb ^ cs;
  wire [4:0] us_c = ((~ea & ~eb) | (~ea & cs) | (~eb & cs)) << 1;
  wire [4:0] u_sub = us_s + us_c;

  // u_norm = ~la0 + ~lb0 + cn (mod 32), cn = 12-eaz-ebz
  wire [4:0] cn = {2'b01, ~subany, subany, subxor};
  wire [4:0] un_s = {1'b0, ~la0} ^ {1'b0, ~lb0} ^ cn;
  wire [4:0] un_c = (({1'b0, ~la0} & {1'b0, ~lb0}) | ({1'b0, ~la0} & cn) | ({1'b0, ~lb0} & cn)) << 1;
  wire [4:0] u_norm = un_s + un_c;

  wire [3:0] u = is_sub ? u_sub[3:0] : u_norm[3:0];

  // raw significand product
  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [21:0] P = ma * mb;

  // main funnel: 4 stages (8,4,2,1), sticky accumulated in-shift
  wire [45:0] f0 = {P, 24'b0};
  wire [45:0] f1 = u[3] ? (f0 >> 8) : f0;
  wire        a1 = u[3] & (|f0[30:23]);
  wire [45:0] f2 = u[2] ? (f1 >> 4) : f1;
  wire        a2 = a1 | (u[2] & (|f1[26:23]));
  wire [45:0] f3 = u[1] ? (f2 >> 2) : f2;
  wire        a3 = a2 | (u[1] & (|f2[24:23]));
  wire [45:0] f4 = u[0] ? (f3 >> 1) : f3;
  wire        stkp = a3 | (u[0] & f3[23]);

  wire [11:0] Qp = f4[35:24];
  wire        gp = f4[23];

  // shared incrementer; dual rounding (r = Qp[11] selects realign case)
  wire [12:0] Qinc = {1'b0, Qp} + 13'd1;
  wire        r    = Qp[11];
  wire        rnd0 = gp & (stkp | Qp[0]);
  wire        rnd1 = Qp[0] & (stkp | gp | Qp[1]);
  wire [11:0] Qr0  = rnd0 ? Qinc[11:0] : {1'b0, Qp[10:0]};
  wire [11:0] Qr1  = rnd1 ? Qinc[12:1] : {1'b0, Qp[11:1]};
  wire [11:0] Qr   = r ? Qr1 : Qr0;
  wire        carry = Qr[11];
  wire        qnz  = |Qr;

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
  wire [4:0] expc_m = expc & {5{qnz}};
  wire [9:0] fracc = (ovf | carry) ? 10'd0 : Qr[9:0];

  // deep-subnormal bypass: u = 16+ud, ud = 10-esum in 0..8; exp = 0 always
  wire [3:0] ud = 4'd10 - esum[3:0];
  wire [16:0] fd0 = {P[21:15], 10'b0};
  wire [16:0] fd1 = ud[3] ? (fd0 >> 8) : fd0;
  wire        b1  = ud[3] & (|fd0[17:10]);
  wire [16:0] fd2 = ud[2] ? (fd1 >> 4) : fd1;
  wire        b2  = b1 | (ud[2] & (|fd1[13:10]));
  wire [16:0] fd3 = ud[1] ? (fd2 >> 2) : fd2;
  wire        b3  = b2 | (ud[1] & (|fd2[11:10]));
  wire [16:0] fd4 = ud[0] ? (fd3 >> 1) : fd3;
  wire        stkdeep = b3 | (ud[0] & fd3[10]) | (|P[14:0]);
  wire [5:0]  Qd  = fd4[16:11];
  wire        gd  = fd4[10];
  wire        rndd = gd & (stkdeep | Qd[0]);
  wire [6:0]  fracd = {1'b0, Qd} + {6'b0, rndd};

  // balanced output mux (deep and special are mutually exclusive)
  wire isinf = ~nanx & (infx | ovf);
  wire [15:0] y_special = nanx ? 16'h7E00 : {sy, 5'd31, 10'd0};
  wire [15:0] y_fin = deep ? {sy, 8'b0, fracd} : {sy, expc_m, fracc};
  assign y = (nanx | isinf) ? y_special : y_fin;
endmodule
