// fp_mul_e5f10 -- IEEE binary16 multiplier, pre-normalized subnormal inputs,
// single funnel shifter for normal + subnormal results.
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

  // leading-zero count of a 10-bit fraction (don't-care when 0), parallel logic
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
  wire [9:0] shfa = fa << lza;
  wire [9:0] shfb = fb << lzb;

  // normalized significands (hidden bit forced for nonzero subnormals)
  wire [10:0] ma = {~eaz | ~faz, eaz ? {shfa[8:0], 1'b0} : fa};
  wire [10:0] mb = {~ebz | ~fbz, ebz ? {shfb[8:0], 1'b0} : fb};

  // effective exponent sum minus normalization shifts; value = P * 2^(E0-50)
  wire signed [6:0] ca = eaz ? -{3'b0, lza} : {2'b0, ea};
  wire signed [6:0] cb = ebz ? -{3'b0, lzb} : {2'b0, eb};
  wire signed [6:0] E0 = ca + cb;          // -16 .. 62

  wire [21:0] P = ma * mb;
  wire r = P[21];

  // shift so that Q = P>>s lands on normal (bit10) or subnormal grid
  wire signed [6:0] u = 7'sd26 - E0;       // -36 .. 42
  wire [4:0] s = (u >= 7'sd23) ? 5'd23 :
                 (u >= 7'sd11) ? u[4:0]  : (5'd10 + {4'b0, r});

  // funnel shift: F[k] = P[k+s-23]
  wire [44:0] F = {P, 23'b0} >> s;
  wire [10:0] Q    = F[33:23];
  wire        gbit = F[22];
  wire        stk  = |F[21:0];

  wire rnd = gbit & (stk | Q[0]);
  wire [11:0] Qr = {1'b0, Q} + {11'b0, rnd};

  wire signed [6:0] ebase = E0 - 7'sd25 + {2'b0, s};
  wire signed [6:0] efin  = ebase + {6'b0, Qr[11]};
  wire ovf  = (efin >= 7'sd31);
  wire lead = Qr[11] | Qr[10];

  wire [4:0] expc  = lead ? efin[4:0] : 5'd0;
  wire [9:0] fracc = Qr[11] ? 10'd0 : Qr[9:0];

  wire isinf = ~nanx & (infx | ovf);
  assign y = nanx ? 16'h7E00 : isinf ? {sy, 5'd31, 10'd0} : {sy, expc, fracc};
endmodule
