// variant: same as d4 but shifter built as a single AND-OR network with
// predecoded one-hot shift selects (12 shift amounts 0..11 plus >=12 handled by
// the normal/subnormal distinction), and a compact sticky via a suffix-OR chain
// on the product computed in parallel with the LZC.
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

  // ---- LZC (tree) ----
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

  // ---- normal / subnormal ----
  wire [6:0] t7     = {1'b0, sum} - 7'd15;
  wire       normal = ~t7[6] & (t7[5] | (lz <= t7[4:0]));
  wire [4:0] s      = normal ? (5'd11 - lz) : (5'd26 - sum);

  // ---- suffix-OR of prod (sticky source), computed off the critical path ----
  wire [22:0] lo = {prod, 1'b0};
  wire [22:0] so;                    // so[i] = |lo[i:0]
  assign so[0] = lo[0];
  generate
    for (i = 1; i < 23; i = i + 1) begin : gso
      assign so[i] = so[i-1] | lo[i];
    end
  endgenerate

  // ---- shifter (descending stages) ----
  wire [26:0] u1 = s[4] ? {20'b0, lo[22:16]} : {4'b0, lo};
  wire [18:0] u2 = s[3] ? u1[26:8] : u1[18:0];
  wire [14:0] u3 = s[2] ? u2[18:4] : u2[14:0];
  wire [12:0] u4 = s[1] ? u3[14:2] : u3[12:0];
  wire [11:0] u5 = s[0] ? u4[12:1] : u4[11:0];
  // sticky = OR of all bits shifted out = so[s-1] (s>=1), else 0
  wire st = (|s) & so[s - 5'd1];

  wire [10:0] m = u5[11:1];
  wire        g = u5[0];

  // ---- round ----
  wire        round_up = g & (st | m[0]);
  wire [11:0] r0 = {m, 1'b1};
  wire [11:0] q1 = r0 & {r0[10:0], 1'b1};
  wire [11:0] q2 = q1 & {q1[9:0], 2'b11};
  wire [11:0] q4 = q2 & {q2[7:0], 4'hF};
  wire [11:0] q8 = q4 & {q4[3:0], 8'hFF};
  wire [11:0] cin  = q8 & {12{round_up}};
  wire [9:0]  frac = m[9:0] ^ cin[9:0];
  wire        carry_n = cin[11];
  wire        carry_s = cin[10];

  // ---- exponent ----
  wire [7:0]  E8  = {2'b0, sum} - 8'd14 - {3'b0, lz};
  wire [4:0]  E5  = E8[4:0];
  wire [4:0]  E5p = E5 + 5'd1;
  wire        ovf_a = ~E8[7] & E8[5];
  wire        ovf31 = ~E8[7] & (&E8[4:0]);
  wire        ovf30 = ~E8[7] & (&E8[4:1]) & ~E8[0];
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
