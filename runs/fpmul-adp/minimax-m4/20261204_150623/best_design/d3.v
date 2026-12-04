// fp_mul_e5f10 -- binary16 multiplier, architecture v3
//
// leading-one position of the 22-bit product:  p = 20 - (lza+lzb) + delta
//   delta = prod[20-L]  (L = lza+lzb), a single late one-hot AND-OR
// result shift:  R = max(10-L+delta, 26-esum)
//   regime (10-L >= 26-esum  <=>  esum+L >= 16) is known early:
//     normal    : R = 10-L  in [0,10], delta adds one more (1-bit late shift)
//     subnormal : R = 26-esum in [11,24]
// biased exponent: e = esum - L - 15 + delta + carry
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------- unpack / classify ----------------
  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],   fb = b[9:0];
  wire eaz = ~|ea, ebz = ~|eb;
  wire eao = &ea,  ebo = &eb;
  wire faz = ~|fa, fbz = ~|fb;
  wire zero_a = eaz & faz, zero_b = ebz & fbz;
  wire nan_a  = eao & ~faz, nan_b = ebo & ~fbz;
  wire inf_a  = eao & faz,  inf_b = ebo & fbz;
  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire sy = sa ^ sb;

  // ---------------- significands, exponent sum ----------------
  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [5:0]  esum = {1'b0, ea} + {1'b0, eb} + {5'd0, eaz} + {5'd0, ebz};

  wire [21:0] prod = ma * mb;

  // ---------------- leading-zero counts of the operands ----------------
  function automatic [3:0] lzc11(input [10:0] v);
    integer i;
    reg [3:0] r;
    begin
      r = 4'd11;
      for (i = 0; i < 11; i = i + 1)
        if (v[i]) r = 4'd10 - i;
      lzc11 = r;
    end
  endfunction

  wire [3:0] lza = lzc11(ma);
  wire [3:0] lzb = lzc11(mb);
  wire [4:0] L   = {1'b0, lza} + {1'b0, lzb};

  // ---------------- shift amount (early) ----------------
  wire [6:0] el   = {1'b0, esum} + {2'b00, L};          // [2,80]
  wire       nrm  = |el[6:4];                            // esum+L >= 16
  wire [4:0] rn   = 5'd10 - L;                           // normal: 10-L in [0,10]
  wire [4:0] rs   = 5'd26 - esum;                        // subnormal: 26-esum in [11,24]
  wire [4:0] R    = nrm ? rn : rs;

  // ---------------- delta = prod[20-L] ----------------
  wire [22:0] lh;
  genvar g;
  generate
    for (g = 0; g <= 22; g = g + 1) begin : g_lh
      assign lh[g] = (L == g);
    end
  endgenerate
  wire [21:0] pr = {prod[0], prod[1], prod[2], prod[3], prod[4], prod[5],
                    prod[6], prod[7], prod[8], prod[9], prod[10], prod[11],
                    prod[12], prod[13], prod[14], prod[15], prod[16], prod[17],
                    prod[18], prod[19], prod[20], prod[21]};
  wire delta = |(lh[21:0] & pr);

  // ---------------- sticky / guard from a mask (R is early) ----------------
  wire [21:0] msk;
  generate
    for (g = 0; g < 22; g = g + 1) begin : g_msk
      assign msk[g] = (R >= g);
    end
  endgenerate
  wire S0 = |(prod & msk);

  // ---------------- barrel shifter (large shifts first, 13 bits wide) ----------------
  wire [12:0] va = R[4] ? {7'b0000000, prod[21:16]} : prod[12:0];
  wire [12:0] vb = R[3] ? {5'b00000, va[12:8]}       : va;
  wire [12:0] vc = R[2] ? {4'b0000, vb[12:4]}        : vb;
  wire [12:0] vd = R[1] ? {2'b00, vc[12:2]}          : vc;
  wire [12:0] ve = R[0] ? {1'b0, vd[12:1]}           : vd;

  wire [10:0] N  = ve[12:2];
  wire        G0 = ve[1];

  // ---------------- delta: conditional 1-bit shift (normal regime only) ----------------
  wire        dsh = delta & nrm;
  wire [10:0] Nd = dsh ? {1'b0, N[10:1]} : N;
  wire        Gd = dsh ? N[0] : G0;
  wire        Sd = dsh ? (G0 | S0) : S0;

  // ---------------- round to nearest even, parallel-prefix incrementer ----------------
  wire        rup = Gd & (Sd | Nd[0]);

  wire [10:0] p1, p2, p3;
  generate
    for (g = 0; g < 11; g = g + 1) begin : g_pfx
      assign p1[g] = Nd[g] & ((g >= 1) ? Nd[g-1] : 1'b1);
      assign p2[g] = p1[g] & ((g >= 2) ? p1[g-2] : 1'b1);
      assign p3[g] = p2[g] & ((g >= 4) ? p2[g-4] : 1'b1);
    end
  endgenerate
  wire [10:0] p4;
  assign p4[7:0] = p3[7:0];
  assign p4[8]   = p3[8] & p3[0];
  assign p4[9]   = p3[9] & p3[1];
  assign p4[10]  = p3[10] & p3[2];

  wire [10:0] cry = {rup & p4[9:0], rup};
  wire [10:0] mant = Nd ^ cry;
  wire        c = rup & p4[9] & (nrm | Nd[10]);

  // ---------------- exponent ----------------
  wire [7:0] ebase = {2'b00, esum} - {3'b000, L} - 8'd15;
  wire [7:0] eb1   = ebase + 8'd1;
  wire [7:0] eb2   = ebase + 8'd2;
  wire [7:0] e1    = c     ? (delta ? eb2 : eb1) : (delta ? eb1 : ebase);
  wire [4:0] expy  = nrm ? e1[4:0] : {4'd0, c};
  wire       ovf   = nrm & (c ? (delta ? (eb2 >= 8'd31) : (eb1 >= 8'd31))
                              : (delta ? (eb1 >= 8'd31) : (ebase >= 8'd31)));

  // ---------------- pack ----------------
  assign y = nan_in ? 16'h7E00 :
             zero_in ? {sy, 15'd0} :
             (inf_in | ovf) ? {sy, 5'h1F, 10'd0} :
             {sy, expy, mant[9:0]};
endmodule
