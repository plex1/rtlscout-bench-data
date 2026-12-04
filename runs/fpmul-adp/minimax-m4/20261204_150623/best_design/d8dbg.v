// fp_mul_e5f10 -- debug variant of d8
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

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

  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [5:0]  esum = {1'b0, ea} + {1'b0, eb} + {5'd0, eaz} + {5'd0, ebz};
  wire [21:0] prod = ma * mb;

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

  wire [6:0] d    = {1'b0, esum} - {2'b00, L};
  wire       nrm  = ~d[6] & (d[5] | d[4]);
  wire [4:0] R    = nrm ? (5'd10 - L) : (5'd26 - esum);

  wire [22:0] lh;
  genvar g1;
  generate
    for (g1 = 0; g1 <= 22; g1 = g1 + 1) begin : g_lh
      assign lh[g1] = (L == g1);
    end
  endgenerate
  wire [21:0] pr = {prod[0], prod[1], prod[2], prod[3], prod[4], prod[5],
                    prod[6], prod[7], prod[8], prod[9], prod[10], prod[11],
                    prod[12], prod[13], prod[14], prod[15], prod[16], prod[17],
                    prod[18], prod[19], prod[20], prod[21]};
  wire delta = |(lh[21:0] & pr);

  wire [21:0] msk;
  genvar g2;
  generate
    for (g2 = 0; g2 < 22; g2 = g2 + 1) begin : g_msk
      assign msk[g2] = (R > g2 + 1);
    end
  endgenerate
  wire S0 = |(prod & msk);

  wire [23:0] v0 = {prod, 2'b00};
  wire [23:0] w1 = R[4] ? {16'b0, v0[23:16]} : v0;
  wire [23:0] w2 = R[3] ? {8'b0,  w1[23:8]}  : w1;
  wire [23:0] w3 = R[2] ? {4'b0,  w2[23:4]}  : w2;
  wire [23:0] w4 = R[1] ? {2'b0,  w3[23:2]}  : w3;
  wire [23:0] w5 = R[0] ? {1'b0,  w4[23:1]}  : w4;

  wire [10:0] N  = w5[12:2];
  wire        G0 = w5[1];

  wire        dsh = delta & nrm;
  wire [10:0] Nd = dsh ? {1'b0, N[10:1]} : N;
  wire        Gd = dsh ? N[0] : G0;
  wire        Sd = dsh ? (G0 | S0) : S0;
  wire        rup = Gd & (Sd | Nd[0]);

  wire [10:0] p1, p2, p3, p4;
  genvar g3;
  generate
    for (g3 = 0; g3 < 11; g3 = g3 + 1) begin : g_pfx
      assign p1[g3] = Nd[g3] & ((g3 >= 1) ? Nd[g3-1] : 1'b1);
      assign p2[g3] = p1[g3] & ((g3 >= 2) ? p1[g3-2] : 1'b1);
      assign p3[g3] = p2[g3] & ((g3 >= 4) ? p2[g3-4] : 1'b1);
    end
  endgenerate
  assign p4[7:0] = p3[7:0];
  assign p4[8]   = p3[8] & p3[0];
  assign p4[9]   = p3[9] & p3[1];
  assign p4[10]  = p3[10] & p3[2];

  wire [10:0] cry = {rup & p4[9:0], rup};
  wire [10:0] mant = Nd ^ cry;
  wire        c = rup & p4[9] & (nrm | Nd[10]);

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

  assign y = nan_in ? 16'h7E00 :
             zero_in ? {sy, 15'd0} :
             (inf_in | ovf) ? {sy, 5'h1F, 10'd0} :
             {sy, expy, mant[9:0]};

  always @(a or b) begin
    if (a == 16'h0001 && b == 16'h43FF)
      $display("DBG prod=%h ma=%h mb=%h esum=%0d lza=%0d lzb=%0d L=%0d d=%0d nrm=%b R=%0d delta=%b S0=%b N=%h G0=%b rup=%b cry=%h mant=%h c=%b expy=%h y=%h",
               prod, ma, mb, esum, lza, lzb, L, d, nrm, R, delta, S0, N, G0, rup, cry, mant, c, expy, y);
  end
endmodule
