// fp_mul_e5f10 -- IEEE binary16 multiplier.
// v3: parallel normal / subnormal datapaths.
//  - normal shift depends only on product (leading-one position p)
//  - subnormal shift depends only on exponent sum
//  they merge only at the final pack mux.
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

  // ---- normal path: window prod[p : p-10] (zero-padded below) ----
  wire [41:0] n_ext = {10'b0, prod, 10'b0};
  wire [10:0] mant_n = n_ext[p +: 11];
  wire [41:0] g_ext = {9'b0, prod, 11'b0};
  wire guard_n = g_ext[p +: 1];              // prod[p-11], 0 if p<11
  wire [43:0] b_ext = {10'b0, below, 12'b0};
  wire sticky_n = b_ext[p +: 1];             // below[p-12], 0 if p<12

  wire rnd_n = guard_n & (sticky_n | mant_n[0]);
  wire carry_n = rnd_n & (&mant_n);
  wire [9:0] frac_n = carry_n ? 10'd0 : (mant_n[9:0] + {9'd0, rnd_n});

  // ---- subnormal path: window prod[sh_s+9 : sh_s] ----
  wire [6:0] t = 7'd26 - {1'b0, expsum};
  wire [4:0] sh_s = (expsum >= 6'd26) ? 5'd0 :
                    (expsum <= 6'd3)  ? 5'd23 : t[4:0];
  wire [35:0] s_ext = {14'b0, prod};
  wire [9:0] mant_s = s_ext[sh_s +: 10];
  wire [31:0] p_ext = {10'b0, prod};
  wire [4:0] shm1 = sh_s - 5'd1;
  wire [4:0] shm2 = sh_s - 5'd2;
  wire guard_s  = p_ext[shm1];               // sh_s==0 selects padded zero
  wire sticky_s = (sh_s >= 5'd2) ? below[shm2] : 1'b0;

  wire rnd_s = guard_s & (sticky_s | mant_s[0]);
  wire carry_s = rnd_s & (&mant_s);
  wire [9:0] frac_s = mant_s[9:0] + {9'd0, rnd_s};
  wire sub_zero = ~|mant_s & ~rnd_s;

  // ---- exponent / pack ----
  wire [6:0] e7 = q - 7'd35 + {6'b0, carry_n};
  wire ovf = ~sub_sel & (e7 >= 7'd31);
  wire inf_out  = ~nan & (inf_in | ovf);
  wire zero_out = ~nan & ~inf_out & sub_sel & sub_zero;
  wire is_sub   = ~nan & ~inf_out & sub_sel & ~sub_zero;

  wire [4:0] exp_y = (nan | inf_out) ? 5'd31 :
                     zero_out        ? 5'd0  :
                     is_sub          ? {4'b0, carry_s} : e7[4:0];
  wire [9:0] frac_y = nan ? 10'h200 :
                      (inf_out | zero_out) ? 10'd0 :
                      is_sub ? frac_s : frac_n;

  assign y = {nan ? 1'b0 : s, exp_y, frac_y};
endmodule
