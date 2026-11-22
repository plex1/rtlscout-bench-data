// fp_mul_e5f10 -- IEEE binary16 multiplier.
// Raw significand product; shift amount from exponent sum only;
// sticky from prefix-OR chain; 4-stage funnel shifter.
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

  // raw significands (hidden bit = normal indicator)
  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};

  // value = P * 2^(E1-25), E1 = ea_eff + eb_eff - 25
  wire [5:0] eas = {1'b0, ea} + {5'b0, eaz};
  wire [5:0] ebs = {1'b0, eb} + {5'b0, ebz};
  wire signed [6:0] E1 = $signed({1'b0, eas}) + $signed({1'b0, ebs}) - 7'sd25;

  wire [21:0] P = ma * mb;
  wire r = P[21];

  // t = clamp(max(r, -9-E1), 0, 14);  Q = P >> (10+t)
  wire signed [6:0] w = -7'sd9 - E1;       // -44 .. 14
  wire [3:0] t = (w >= 7'sd14) ? 4'd14 :
                 (w >= 7'sd1)  ? w[3:0] : {3'b0, r};

  // funnel shift: F[k] = P[k+t-13];  Q = F[33:23], guard = F[22]
  wire [34:0] F = {P, 13'b0} >> t;
  wire [10:0] Q    = F[33:23];
  wire        gbit = F[22];

  // sticky = |P[t+8:0] via prefix-OR chain, selected by t
  wire [21:0] below;
  genvar k;
  generate
    for (k = 0; k < 22; k = k + 1) begin : g_below
      assign below[k] = |P[k:0];
    end
  endgenerate
  wire [22:0] belowx = {below, 1'b0};
  wire [22:0] Bs = belowx >> t;
  wire stk = Bs[9];

  // carry-select rounding
  wire [11:0] Qinc = {1'b0, Q} + 12'd1;
  wire rnd = gbit & (stk | Q[0]);
  wire [11:0] Qr = rnd ? Qinc : {1'b0, Q};

  // exponent
  wire signed [6:0] ebase = E1 + 7'sd10 + $signed({3'b0, t});
  wire signed [6:0] ebase1 = ebase + 7'sd1;
  wire ovf_hi = (ebase >= 7'sd31);
  wire ovf_eq = (ebase == 7'sd30);
  wire ovf = ovf_hi | (ovf_eq & Qr[11]);

  wire [4:0] expc = Qr[11] ? ebase1[4:0] : (Qr[10] ? ebase[4:0] : 5'd0);
  wire [9:0] fracc = Qr[11] ? 10'd0 : Qr[9:0];

  wire isinf = ~nanx & (infx | ovf);
  assign y = nanx ? 16'h7E00 : isinf ? {sy, 5'd31, 10'd0} : {sy, expc, fracc};
endmodule
