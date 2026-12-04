// fp_mul_e5f10 -- IEEE binary16 multiplier (1 sign, 5 exponent, 10 fraction bits)
// Unified single-datapath architecture:
//   * 11x11 significand product
//   * leading-one position via LZC tree
//   * ONE right-shift-with-sticky on the zero-extended product; the shift amount
//     covers normalisation (normal result) and the subnormal grid (subnormal result)
//   * single rounding incrementer, exponent from the same comparison
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],   fb = b[9:0];

  // ---------------- classify ----------------
  wire ea_z = ~|ea, eb_z = ~|eb;
  wire ea_o = &ea,  eb_o = &eb;
  wire fa_z = ~|fa, fb_z = ~|fb;

  wire special = ea_o | eb_o;                     // an inf/NaN operand
  wire nan_in  = (ea_o & (~fa_z | (eb_z & fb_z))) | (eb_o & (~fb_z | (ea_z & fa_z)));

  // ---------------- significands / exponent ----------------
  wire [10:0] ma = {~ea_z, fa};
  wire [10:0] mb = {~eb_z, fb};
  wire [21:0] prod = ma * mb;

  wire [4:0] ea_eff = {ea[4:1], ea[0] | ea_z};     // 1..31
  wire [4:0] eb_eff = {eb[4:1], eb[0] | eb_z};
  wire [5:0] sum    = ea_eff + eb_eff;             // 2..62

  // ---------------- leading zero count of prod (0..21) ----------------
  wire [31:0] x = {prod, 1'b1, 9'b0};              // fake 1 at bit 10 -> lz <= 21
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

  // ---------------- normal vs subnormal result ----------------
  // D = sum - lz ; normal result iff D >= 15
  wire signed [6:0] D = {1'b0, sum} - {2'b0, lz};
  wire normal = ~D[6] & (D[5] | D[4] | (&D[3:0]));

  // shift amount on w = {prod,12'b0}:  n = p+1 (normal)  or  37-sum (subnormal)
  wire [5:0] n_norm = 6'd22 - {1'b0, lz};
  wire [5:0] n_sub  = 6'd37 - {1'b0, sum};
  wire [5:0] n      = normal ? n_norm : n_sub;

  // ---------------- shift with sticky ----------------
  wire [33:0] t0 = {prod, 12'b0};
  wire [33:0] t1 = n[0] ? {1'b0, t0[33:1]} : t0;
  wire [33:0] t2 = n[1] ? {2'b0, t1[33:2]} : t1;
  wire [33:0] t3 = n[2] ? {4'b0, t2[33:4]} : t2;
  wire [33:0] t4 = n[3] ? {8'b0, t3[33:8]} : t3;
  wire [33:0] t5 = n[4] ? {16'b0, t4[33:16]} : t4;
  wire [33:0] t6 = n[5] ? {32'b0, t5[33:32]} : t5;
  wire        st = (n[0] & t0[0]) | (n[1] & |t1[1:0]) | (n[2] & |t2[3:0]) |
                   (n[3] & |t3[7:0]) | (n[4] & |t4[15:0]) | (n[5] & |t5[31:0]);

  wire [10:0] mant_pre = t6[11:1];
  wire        guard    = t6[0];
  wire        sticky   = st;

  // ---------------- round ----------------
  wire        round_up = guard & (sticky | mant_pre[0]);
  wire [11:0] rounded  = {1'b0, mant_pre} + {11'b0, round_up};
  wire        carry_n  = rounded[11];   // normal path: mantissa overflow
  wire        carry_s  = rounded[10];   // subnormal path: carry into exponent
  wire [9:0]  frac     = rounded[9:0];

  // ---------------- exponent ----------------
  wire [6:0]  E7  = D - 7'sd14;
  wire [5:0]  X6  = E7[5:0] + {5'b0, carry_n};
  wire        ovf = normal & (X6[5] | (&X6[4:0]));
  wire        big    = special | ovf;
  wire [4:0]  exp_res = normal ? X6[4:0] : {4'b0, carry_s};
  wire [4:0]  exp_y  = big ? 5'h1F : exp_res;
  wire [9:0]  frac_y = big ? 10'd0 : frac;

  wire        s_y    = sa ^ sb;
  assign y = {s_y & ~nan_in, exp_y, frac_y[9] | nan_in, frac_y[8:0]};
endmodule
