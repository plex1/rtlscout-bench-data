// fp_mul_e5f10 -- IEEE binary16 multiplier (1 sign, 5 exponent, 10 fraction bits)
// variant: explicit balanced row-adder tree for the 11x11 significand product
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

  // ---------------- 11x11 product: balanced tree of row adds ----------------
  wire [21:0] r0  = ma[0]  ? {11'b0, mb}        : 22'd0;
  wire [21:0] r1  = ma[1]  ? {10'b0, mb, 1'b0}  : 22'd0;
  wire [21:0] r2  = ma[2]  ? {9'b0,  mb, 2'b0}  : 22'd0;
  wire [21:0] r3  = ma[3]  ? {8'b0,  mb, 3'b0}  : 22'd0;
  wire [21:0] r4  = ma[4]  ? {7'b0,  mb, 4'b0}  : 22'd0;
  wire [21:0] r5  = ma[5]  ? {6'b0,  mb, 5'b0}  : 22'd0;
  wire [21:0] r6  = ma[6]  ? {5'b0,  mb, 6'b0}  : 22'd0;
  wire [21:0] r7  = ma[7]  ? {4'b0,  mb, 7'b0}  : 22'd0;
  wire [21:0] r8  = ma[8]  ? {3'b0,  mb, 8'b0}  : 22'd0;
  wire [21:0] r9  = ma[9]  ? {2'b0,  mb, 9'b0}  : 22'd0;
  wire [21:0] r10 = ma[10] ? {1'b0,  mb, 10'b0} : 22'd0;
  wire [21:0] s01 = r0 + r1,  s23 = r2 + r3,  s45 = r4 + r5;
  wire [21:0] s67 = r6 + r7,  s89 = r8 + r9;
  wire [21:0] s03 = s01 + s23, s47 = s45 + s67, s8A = s89 + r10;
  wire [21:0] s07 = s03 + s47;
  wire [21:0] prod = s07 + s8A;

  wire [4:0] ea_eff = {ea[4:1], ea[0] | ea_z};
  wire [4:0] eb_eff = {eb[4:1], eb[0] | eb_z};
  wire [5:0] sum    = ea_eff + eb_eff;

  // ---------------- lz of prod[21:10] ----------------
  wire [11:0] xn = prod[21:10];
  wire [5:0] p1, q1;
  wire [2:0] p2;  wire [5:0] q2;
  genvar i;
  generate
    for (i = 0; i < 6; i = i + 1) begin : g1
      assign p1[i] = xn[2*i+1] | xn[2*i];
      assign q1[i] = ~xn[2*i+1];
    end
    for (i = 0; i < 3; i = i + 1) begin : g2
      assign p2[i] = p1[2*i+1] | p1[2*i];
      assign q2[2*i+1:2*i] = p1[2*i+1] ? {1'b0, q1[2*i+1]} : {1'b1, q1[2*i]};
    end
  endgenerate
  wire [3:0] lz12 = p2[2] ? {2'b00, q2[5:4]} :
                    p2[1] ? {2'b01, q2[3:2]} :
                    p2[0] ? {2'b10, q2[1:0]} : 4'd12;
  wire       tiny = (lz12 == 4'd12);
  wire [4:0] sn   = 5'd11 - lz12;

  wire [5:0] ss     = 6'd26 - {1'b0, sum};
  wire       normal = ~tiny & (ss[5] | (sn >= ss[4:0]));
  wire [4:0] s      = normal ? sn : ss[4:0];

  wire [22:0] lo = {prod, 1'b0};
  wire [26:0] u1 = s[4] ? {20'b0, lo[22:16]} : {4'b0, lo};
  wire [18:0] u2 = s[3] ? u1[26:8] : u1[18:0];
  wire [14:0] u3 = s[2] ? u2[18:4] : u2[14:0];
  wire [12:0] u4 = s[1] ? u3[14:2] : u3[12:0];
  wire [11:0] u5 = s[0] ? u4[12:1] : u4[11:0];
  wire st = (s[4] & |lo[15:0]) | (s[3] & |u1[7:0]) | (s[2] & |u2[3:0]) |
            (s[1] & |u3[1:0])  | (s[0] & u4[0]);

  wire [10:0] m = u5[11:1];
  wire        g = u5[0];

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

  wire [6:0]  E8  = {1'b0, sum} - {2'b0, lz12} - 7'd14;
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
