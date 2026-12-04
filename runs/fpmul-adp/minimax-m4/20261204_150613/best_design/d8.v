// fp_mul_e5f10 -- IEEE binary16 multiplier (1 sign, 5 exponent, 10 fraction bits)
//
// Datapath:  11x11 significand product -> leading-zero count -> two parallel
// right-shift-with-sticky paths (normalisation and subnormal grid) selected by
// the normal/subnormal decision -> single rounding incrementer -> pack.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],   fb = b[9:0];

  wire ea_z = ~|ea, eb_z = ~|eb;
  wire ea_o = &ea,  eb_o = &eb;
  wire fa_z = ~|fa, fb_z = ~|fb;

  wire special = ea_o | eb_o;
  wire nan_in  = (ea_o & (~fa_z | (eb_z & fb_z))) | (eb_o & (~fb_z | (ea_z & fa_z)));

  wire [10:0] ma = {~ea_z, fa};
  wire [10:0] mb = {~eb_z, fb};
  wire [21:0] prod = ma * mb;

  wire [4:0] ea_eff = {ea[4:1], ea[0] | ea_z};
  wire [4:0] eb_eff = {eb[4:1], eb[0] | eb_z};
  wire [5:0] sum    = ea_eff + eb_eff;

  // ---------------- LZC of prod (0..21) ----------------
  wire [31:0] x = {prod, 1'b1, 9'b0};
  wire [15:0] v1, c1;
  wire [7:0]  v2;  wire [15:0] c2;
  wire [3:0]  v3;  wire [11:0] c3;
  wire [1:0]  v4;  wire [7:0]  c4;
  wire [4:0]  lz;
  genvar i;
  generate
    for (i = 0; i < 16; i = i + 1) begin : g1
      assign v1[i] = x[2*i+1] | x[2*i];
      assign c1[i] = ~x[2*i+1];
    end
    for (i = 0; i < 8; i = i + 1) begin : g2
      assign v2[i] = v1[2*i+1] | v1[2*i];
      assign c2[2*i+1:2*i] = v1[2*i+1] ? {1'b0, c1[2*i+1]} : {1'b1, c1[2*i]};
    end
    for (i = 0; i < 4; i = i + 1) begin : g3
      assign v3[i] = v2[2*i+1] | v2[2*i];
      assign c3[3*i+2:3*i] = v2[2*i+1] ? {1'b0, c2[4*i+3:4*i+2]} : {1'b1, c2[4*i+1:4*i]};
    end
    for (i = 0; i < 2; i = i + 1) begin : g4
      assign v4[i] = v3[2*i+1] | v3[2*i];
      assign c4[4*i+3:4*i] = v3[2*i+1] ? {1'b0, c3[6*i+5:6*i+3]} : {1'b1, c3[6*i+2:6*i]};
    end
  endgenerate
  assign lz = v4[1] ? {1'b0, c4[7:4]} : {1'b1, c4[3:0]};

  // ---------------- normal vs subnormal ----------------
  wire [5:0] ss     = 6'd26 - {1'b0, sum};
  wire [5:0] sn     = 6'd11 - {1'b0, lz};
  wire       normal = (sn[5] == ss[5]) ? (sn[4:0] >= ss[4:0]) : ss[5];

  // ---------------- two parallel shift-with-sticky paths ----------------
  // path N: shift by sn (0..11), path S: shift by ss (0..24)
  wire [22:0] lo = {prod, 1'b0};
  function automatic [12:0] sh;   // {sticky, [11:0] value}
    input [22:0] d;
    input [4:0]  n;
    reg   [26:0] t1; reg [18:0] t2; reg [14:0] t3; reg [12:0] t4; reg [11:0] t5;
    begin
      t1 = n[4] ? {20'b0, d[22:16]} : {4'b0, d};
      t2 = n[3] ? t1[26:8] : t1[18:0];
      t3 = n[2] ? t2[18:4] : t2[14:0];
      t4 = n[1] ? t3[14:2] : t3[12:0];
      t5 = n[0] ? t4[12:1] : t4[11:0];
      sh = {(n[4] & |d[15:0]) | (n[3] & |t1[7:0]) | (n[2] & |t2[3:0]) |
            (n[1] & |t3[1:0])  | (n[0] & t4[0]), t5};
    end
  endfunction
  wire [12:0] rn = sh(lo, sn[4:0]);
  wire [12:0] rs = sh(lo, ss[4:0]);
  wire [12:0] r  = normal ? rn : rs;

  wire [10:0] m = r[11:1];
  wire        g = r[0];
  wire        st = r[12];

  // ---------------- round (2-level wide-AND incrementer) ----------------
  wire        ru = g & (st | m[0]);
  wire        ga = &m[3:0];
  wire        gb = &m[7:4];
  wire        gc = &m[10:8];
  wire [10:0] c;
  assign c[0]  = 1'b1;
  assign c[1]  = m[0];
  assign c[2]  = m[0] & m[1];
  assign c[3]  = &m[2:0];
  assign c[4]  = ga;
  assign c[5]  = ga & m[4];
  assign c[6]  = ga & m[4] & m[5];
  assign c[7]  = ga & &m[6:4];
  assign c[8]  = ga & gb;
  assign c[9]  = ga & gb & m[8];
  assign c[10] = ga & gb & m[8] & m[9];
  wire [11:0] cin  = {ga & gb & gc, c} & {12{ru}};
  wire [9:0]  frac = m[9:0] ^ cin[9:0];
  wire        carry_n = cin[11];
  wire        carry_s = cin[10];

  // ---------------- exponent ----------------
  wire [6:0]  E8  = {1'b0, sum} - {2'b0, lz} - 7'd14;
  wire [4:0]  E5  = E8[4:0];
  wire [4:0]  E5p = E5 + 5'd1;
  wire        ovf_a = ~E8[6] & E8[5];
  wire        ovf31 = ~E8[6] & (&E8[4:0]);
  wire        ovf30 = ~E8[6] & (&E8[4:1]) & ~E8[0];
  wire        ovf_e = ovf_a | ovf31;
  wire        ovf   = ovf_e | (ovf30 & carry_n);
  wire        carry_x = carry_s & (m[10] | ~normal);
  wire [4:0]  e_n = normal ? E5  : 5'd0;
  wire [4:0]  e_p = normal ? E5p : 5'd1;
  wire [4:0]  exp_lo = (special | ovf_e) ? 5'h1F : e_n;
  wire [4:0]  exp_hi = (special | ovf)   ? 5'h1F : e_p;

  wire        s_y    = sa ^ sb;
  wire [4:0]  exp_y  = carry_x ? exp_hi : exp_lo;
  wire [9:0]  frac_y = frac & {10{~(special | ovf_e)}};

  assign y = {s_y & ~nan_in, exp_y, frac_y[9] | nan_in, frac_y[8:0]};
endmodule
