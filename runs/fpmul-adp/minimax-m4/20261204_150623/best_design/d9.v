// fp_mul_e5f10 -- binary16 multiplier, architecture v9
//
// units of the result = prod * 2^(esum-26), prod in [2^(20-L), 2^(22-L)),
// L = lza+lzb, delta = prod[20-L]  (one late one-hot AND-OR)
//   normal result  <=>  esum - L + delta >= 16
//     shift R = 10-L (0..10) + delta, exponent e = esum-L-15+delta+carry
//   subnormal      <=>  esum - L + delta <= 15
//     shift R = 26-esum (1..24); the e=0/delta=1 corner still yields the
//     correct smallest-normal pattern from the subnormal datapath.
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

  // ---------------- regime and shift amount (early) ----------------
  wire [6:0] d    = {1'b0, esum} - {2'b00, L};          // esum-L in [-20,60]
  wire       nrm  = ~d[6] & (d[5] | d[4]);               // esum-L >= 16
  wire [4:0] R    = nrm ? (5'd10 - L) : (5'd26 - esum);  // [0,24]

  // ---------------- delta = prod[20-L] ----------------
  wire [22:0] lh;
  genvar gi;
  generate
    for (gi = 0; gi <= 22; gi = gi + 1) begin : g_lh
      assign lh[gi] = (L == gi);
    end
  endgenerate
  wire [21:0] pr = {prod[0], prod[1], prod[2], prod[3], prod[4], prod[5],
                    prod[6], prod[7], prod[8], prod[9], prod[10], prod[11],
                    prod[12], prod[13], prod[14], prod[15], prod[16], prod[17],
                    prod[18], prod[19], prod[20], prod[21]};
  wire delta = |(lh[21:0] & pr);

  // ---------------- sticky from a thermometer mask (R is early) ----------------
  wire [21:0] msk;
  genvar gm;
  generate
    for (gm = 0; gm < 22; gm = gm + 1) begin : g_msk
      assign msk[gm] = (R > gm + 1);      // prod[R-2:0]
    end
  endgenerate
  wire S0 = |(prod & msk);

  // ---------------- exact barrel shifter on the 2-bit padded product ----------------
  wire [23:0] v0 = {prod, 2'b00};
  wire [23:0] w1 = R[4] ? {16'b0, v0[23:16]} : v0;
  wire [23:0] w2 = R[3] ? {8'b0,  w1[23:8]}  : w1;
  wire [23:0] w3 = R[2] ? {4'b0,  w2[23:4]}  : w2;
  wire [23:0] w4 = R[1] ? {2'b0,  w3[23:2]}  : w3;
  wire [23:0] w5 = R[0] ? {1'b0,  w4[23:1]}  : w4;

  wire [10:0] N  = w5[12:2];
  wire        G0 = w5[1];

  // ---------------- delta: conditional 1-bit shift (normal regime only) ----------------
  wire        dsh = delta & nrm;
  wire [10:0] Nd = dsh ? {1'b0, N[10:1]} : N;
  wire        Gd = dsh ? N[0] : G0;
  wire        Sd = dsh ? (G0 | S0) : S0;

  // ---------------- round to nearest even ----------------
  wire        rup = Gd & (Sd | Nd[0]);

  // parallel-prefix AND of Nd
  wire [10:0] q1, q2, q3, q4;
  assign q1 = {Nd[10:1] & Nd[9:0],  Nd[0]};
  assign q2 = {q1[10:2] & q1[8:0],  q1[1:0]};
  assign q3 = {q2[10:4] & q2[6:0],  q2[3:0]};
  assign q4 = {q3[10:8] & q3[2:0],  q3[7:0]};

  wire [10:0] cry  = rup ? {q4[9:0], 1'b1} : 11'd0;
  wire [10:0] mant = Nd ^ cry;
  wire        c    = rup & q4[9] & (~nrm | Nd[10]);

  // ---------------- exponent ----------------
  wire [4:0] dl  = d[4:0];
  wire [4:0] ex0 = dl - 5'd15;
  wire [4:0] ex1 = dl - 5'd14;
  wire [4:0] ex2 = dl - 5'd13;
  wire [4:0] expy = nrm ? (c ? (delta ? ex2 : ex1) : (delta ? ex1 : ex0))
                        : {4'd0, c};
  wire ov0 = (d >= 7'd46);
  wire ov1 = (d >= 7'd45);
  wire ov2 = (d >= 7'd44);
  wire ovf = nrm & (c ? (delta ? ov2 : ov1) : (delta ? ov1 : ov0));

  // ---------------- pack ----------------
  assign y = nan_in ? 16'h7E00 :
             zero_in ? {sy, 15'd0} :
             (inf_in | ovf) ? {sy, 5'h1F, 10'd0} :
             {sy, expy, mant[9:0]};

  always @(a or b) begin
    #1;
    if (a == 16'h0001 && b == 16'h43FF)
      $display("DBG Nd=%h rup=%b q4=%h cry=%h mant=%h c=%b expy=%h R=%0d N=%h G0=%b S0=%b delta=%b nrm=%b y=%h",
               Nd, rup, q4, cry, mant, c, expy, R, N, G0, S0, delta, nrm, y);
  end
endmodule
