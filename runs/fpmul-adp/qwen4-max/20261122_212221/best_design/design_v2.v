// fp_mul_e5f10 -- IEEE binary16 multiplier, unified normalize/round datapath.
// v2: tree prefix-OR, parallel carry detection (no adder->mux serial path)
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a, b;
  output [15:0] y;

  wire sa = a[15], sb = b[15];
  wire [4:0] ea = a[14:10], eb = b[14:10];
  wire [9:0] fa = a[9:0],  fb = b[9:0];

  wire eaz = ~|ea, ebz = ~|eb;
  wire faz = ~|fa, fbz = ~|fb;
  wire eam = &ea,  ebm = &eb;
  wire az = eaz & faz, bz = ebz & fbz;
  wire ia = eam & faz, ib = ebm & fbz;
  wire nan = (eam & ~faz) | (ebm & ~fbz) | (ia & bz) | (az & ib);
  wire inf_in = ia | ib;
  wire s = sa ^ sb;

  wire [10:0] ma = {~eaz, fa};
  wire [10:0] mb = {~ebz, fb};
  wire [21:0] prod = ma * mb;

  // leading-one position p (0 when prod == 0), binary search tree
  wire p4 = |prod[21:16];
  wire [15:0] m16 = p4 ? {10'b0, prod[21:16]} : prod[15:0];
  wire p3 = |m16[15:8];
  wire [7:0] m8 = p3 ? m16[15:8] : m16[7:0];
  wire p2 = |m8[7:4];
  wire [3:0] m4 = p2 ? m8[7:4] : m8[3:0];
  wire p1 = |m4[3:2];
  wire [1:0] m2 = p1 ? m4[3:2] : m4[1:0];
  wire p0 = m2[1];
  wire [4:0] p = {p4, p3, p2, p1, p0};

  // effective exponent sum (subnormal inputs count as exponent 1)
  wire [5:0] expsum = {1'b0, ea} + {1'b0, eb} + {5'b0, eaz} + {5'b0, ebz};

  // q = expsum + p ; pre-rounding result exponent field = q - 35
  wire [6:0] q = {2'b0, p} + {1'b0, expsum};
  wire sub_sel = (q <= 7'd35);

  // unified right-shift amount: normal p-10, subnormal 26-expsum clamped [0,23]
  wire [5:0] sh_n = {1'b0, p} - 6'd10;
  wire [6:0] t    = 7'd26 - {1'b0, expsum};
  wire [4:0] sh_s = (expsum >= 6'd26) ? 5'd0 :
                    (expsum <= 6'd3)  ? 5'd23 : t[4:0];
  wire [4:0] sh   = sub_sel ? sh_s : sh_n[4:0];

  wire [21:0] mant_full = prod >> sh;
  wire [10:0] mant = mant_full[10:0];

  // below[k] = |prod[k:0], balanced tree
  wire [21:0] below;
  assign below[0] = prod[0];
  assign below[1] = prod[1] | prod[0];
  genvar k;
  generate
    for (k = 2; k < 22; k = k + 2) begin : g_be
      assign below[k] = prod[k] | below[k-1];
    end
    for (k = 3; k < 22; k = k + 2) begin : g_bo
      assign below[k] = prod[k] | prod[k-1] | below[k-2];
    end
  endgenerate

  wire [31:0] prod_ext = {10'b0, prod};
  wire [4:0] shm1 = sh - 5'd1;
  wire [4:0] shm2 = sh - 5'd2;
  wire guard  = prod_ext[shm1];   // sh==0 selects a padded zero bit
  wire sticky = (sh >= 5'd2) ? below[shm2] : 1'b0;
  wire rnd = guard & (sticky | mant[0]);

  // parallel carry detection: carry into bit k iff all mant[k-1:0] == 1
  wire [10:0] all1;
  assign all1[0] = 1'b1;
  generate
    for (k = 1; k < 11; k = k + 1) begin : g_a1
      assign all1[k] = all1[k-1] & mant[k-1];
    end
  endgenerate
  wire carry_n = rnd & all1[10] & mant[10];
  wire carry_s = rnd & all1[10];

  wire [10:0] mant_inc = mant + 11'd1;
  wire [9:0] frac_n = carry_n ? mant_inc[10:1] :
                      rnd     ? mant_inc[9:0]  : mant[9:0];
  wire [9:0] frac_s = rnd ? mant_inc[9:0] : mant[9:0];

  wire [6:0] e7 = q - 7'd35 + {6'b0, carry_n};
  wire ovf = ~sub_sel & (e7 >= 7'd31);
  wire inf_out  = ~nan & (inf_in | ovf);
  wire zero_out = ~nan & ~inf_out & sub_sel & ~|mant & ~rnd;
  wire is_sub   = ~nan & ~inf_out & sub_sel & ~zero_out;

  wire [4:0] exp_y = (nan | inf_out) ? 5'd31 :
                     zero_out        ? 5'd0  :
                     is_sub          ? {4'b0, carry_s} : e7[4:0];
  wire [9:0] frac_y = nan ? 10'h200 :
                      (inf_out | zero_out) ? 10'd0 :
                      is_sub ? frac_s : frac_n;

  assign y = {nan ? 1'b0 : s, exp_y, frac_y};
endmodule
