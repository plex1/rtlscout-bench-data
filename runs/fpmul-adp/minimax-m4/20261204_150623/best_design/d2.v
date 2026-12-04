// fp_mul_e5f10 -- binary16 multiplier, architecture v2
//
// leading-one position of the 22-bit product:  p = 20 - (lza+lzb) + delta
//   delta = prod[20-L]  (L = lza+lzb), a single late one-hot AND-OR
// result shift:  R = max(10-L+delta, 26-esum)
//   the regime (10-L >= 26-esum) is known early -> R_base = max(10-L,26-esum)
//   and the delta 1-bit shift is applied afterwards only in the normal regime.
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
  wire [7:0] t1 = 8'd10 - {3'b000, L};        // 10-L    in [-12,10]
  wire [7:0] t2 = 8'd26 - {2'b00, esum};      // 26-esum in [-34,24]
  wire [4:0] R  = ($signed(t1) > $signed(t2)) ? t1[4:0] : t2[4:0];   // [0,24]
  wire       nrm = ($signed(t1) >= $signed(t2));   // normal regime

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

  // ---------------- barrel shifter with sticky ----------------
  wire [23:0] v0 = {prod, 2'b00};
  wire [23:0] v1 = R[0] ? {1'b0,  v0[23:1]}  : v0;
  wire [23:0] v2 = R[1] ? {2'b00, v1[23:2]}  : v1;
  wire [23:0] v3 = R[2] ? {4'b0000, v2[23:4]}  : v2;
  wire [23:0] v4 = R[3] ? {8'b0, v3[23:8]}  : v3;
  wire [23:0] v5 = R[4] ? {16'b0, v4[23:16]} : v4;

  wire s1 = R[1] & (|v1[1:0]);
  wire s2 = s1 | (R[2] & (|v2[3:0]));
  wire s3 = s2 | (R[3] & (|v3[7:0]));
  wire s4 = s3 | (R[4] & (|v4[15:0]));

  wire [10:0] N  = v5[12:2];
  wire        G0 = v5[1];
  wire        S0 = s4 | v5[0];

  // ---------------- delta: conditional 1-bit shift (normal regime only) ----------------
  wire        dsh = delta & nrm;
  wire [10:0] Nd = dsh ? {1'b0, N[10:1]} : N;
  wire        Gd = dsh ? N[0] : G0;
  wire        Sd = dsh ? (G0 | S0) : S0;

  // ---------------- round to nearest even ----------------
  wire        rup  = Gd & (Sd | Nd[0]);
  wire [11:0] mant = {1'b0, Nd} + {11'd0, rup};
  wire        c    = mant[11] | (sub & mant[10]);   // normal: bit 11, subnormal: bit 10
  wire [9:0]  frac = mant[9:0];

  // ---------------- exponent ----------------
  wire [7:0] ebase = {2'b00, esum} - {3'b000, L} - 8'd15;
  wire       sub   = ~nrm;                    // subnormal regime (early)
  wire [7:0] e1    = ebase + {7'd0, delta} + {7'd0, c};
  wire [4:0] expy  = sub ? {4'd0, c} : e1[4:0];
  wire       ovf   = ~sub & (e1 >= 8'd31);

  // ---------------- pack ----------------
  wire isnan = nan_in;
  wire isinf = ~isnan & (inf_in | ovf);
  assign y = isnan    ? 16'h7E00 :
             isinf    ? {sy, 5'h1F, 10'd0} :
             zero_in  ? {sy, 15'd0} :
             {sy, expy, frac};
endmodule
