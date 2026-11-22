// fp_mul_e5f10 -- IEEE binary16 multiplier, pre-normalized subnormal inputs,
// single 4-stage funnel shifter, carry-select rounding, early exponent logic.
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

  // normalize: G = {f,0}; G<<lz puts leading 1 at bit 10 (subnormal case)
  wire [3:0] amta = eaz ? lza : 4'd0;
  wire [3:0] amtb = ebz ? lzb : 4'd0;
  wire [10:0] ga = {fa, 1'b0} << amta;
  wire [10:0] gb = {fb, 1'b0} << amtb;
  wire [10:0] ma = eaz ? ga : {1'b1, fa};
  wire [10:0] mb = ebz ? gb : {1'b1, fb};

  // value = P * 2^(E0-50)
  wire signed [6:0] ca = eaz ? -{3'b0, lza} : {2'b0, ea};
  wire signed [6:0] cb = ebz ? -{3'b0, lzb} : {2'b0, eb};
  wire signed [6:0] E0 = ca + cb;          // -18 .. 62

  wire [21:0] P = ma * mb;
  wire r = P[21];

  // s = 10 + t, t in 0..13;  t = max(r, min(16-E0, 13))
  wire signed [6:0] v = 7'sd16 - E0;       // -46 .. 34
  wire [3:0] t = (v >= 7'sd13) ? 4'd13 :
                 (v >= 7'sd1)  ? v[3:0] : {3'b0, r};

  // funnel shift: F[k] = P[k+t-13];  Q = P >> (10+t)
  wire [34:0] F = {P, 13'b0} >> t;
  wire [10:0] Q    = F[33:23];
  wire        gbit = F[22];
  wire        stk  = |F[21:0];

  // carry-select rounding: increment in parallel with sticky OR tree
  wire [11:0] Qinc = {1'b0, Q} + 12'd1;
  wire rnd = gbit & (stk | Q[0]);
  wire [11:0] Qr = rnd ? Qinc : {1'b0, Q};

  // exponent candidates computed early, selected late
  wire signed [6:0] ebase = E0 - 7'sd15 + $signed({3'b0, t});
  wire signed [6:0] ebase1 = ebase + 7'sd1;
  wire ovf_hi = (ebase >= 7'sd31);
  wire ovf_eq = (ebase == 7'sd30);
  wire ovf = ovf_hi | (ovf_eq & Qr[11]);

  wire [4:0] expc = Qr[11] ? ebase1[4:0] : (Qr[10] ? ebase[4:0] : 5'd0);
  wire [9:0] fracc = Qr[11] ? 10'd0 : Qr[9:0];

  wire isinf = ~nanx & (infx | ovf);
  assign y = nanx ? 16'h7E00 : isinf ? {sy, 5'd31, 10'd0} : {sy, expc, fracc};
endmodule
