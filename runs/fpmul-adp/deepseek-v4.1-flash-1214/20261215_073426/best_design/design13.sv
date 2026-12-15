// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// design13: design12 + restructured pack (exponent precomputed for both rounding
// cases, special-value forcing merged).

module sklansky_add #(parameter W = 22) (
  input  [W-1:0] x,
  input  [W-1:0] y,
  output [W-1:0] s
);
  localparam M = $clog2(W);
  wire [(M+1)*W-1:0] g;
  wire [(M+1)*W-1:0] p;
  assign g[0 +: W] = x & y;
  assign p[0 +: W] = x ^ y;
  genvar l, i;
  generate
    for (l = 0; l < M; l = l + 1) begin : lvl
      for (i = 0; i < W; i = i + 1) begin : b
        if ((i >> l) & 1) begin : black
          localparam integer J = ((i >> l) << l) - 1;
          assign g[(l+1)*W + i] = g[l*W + i] | (p[l*W + i] & g[l*W + J]);
          assign p[(l+1)*W + i] = p[l*W + i] & p[l*W + J];
        end else begin : white
          assign g[(l+1)*W + i] = g[l*W + i];
          assign p[(l+1)*W + i] = p[l*W + i];
        end
      end
    end
  endgenerate
  assign s = p[0 +: W] ^ {g[M*W +: W-1], 1'b0};
endmodule

module lod11 (input [10:0] v, output [3:0] pos);
  wire [10:0] h, k, m, q, lod, lodf;
  genvar i;
  generate
    for (i = 0; i < 11; i = i + 1) begin : g1
      if (i < 10) assign h[i] = v[i] | v[i+1];
      else        assign h[i] = v[i];
    end
    for (i = 0; i < 11; i = i + 1) begin : g2
      if (i < 9)  assign k[i] = h[i] | h[i+2];
      else        assign k[i] = h[i];
    end
    for (i = 0; i < 11; i = i + 1) begin : g3
      if (i < 7)  assign m[i] = k[i] | k[i+4];
      else        assign m[i] = k[i];
    end
    for (i = 0; i < 11; i = i + 1) begin : g4
      if (i < 3)  assign q[i] = m[i] | m[i+8];
      else        assign q[i] = m[i];
    end
    for (i = 0; i < 11; i = i + 1) begin : g5
      if (i < 10) assign lod[i] = v[i] & ~q[i+1];
      else        assign lod[i] = v[i];
    end
  endgenerate
  assign lodf = {lod[10:1], lod[0] | ~q[0]};
  assign pos[3] = lodf[8] | lodf[9] | lodf[10];
  assign pos[2] = lodf[4] | lodf[5] | lodf[6] | lodf[7];
  assign pos[1] = lodf[2] | lodf[3] | lodf[6] | lodf[7] | lodf[10];
  assign pos[0] = lodf[1] | lodf[3] | lodf[5] | lodf[7] | lodf[9];
endmodule

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------- unpack / classify ----------------
  wire       s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],  f_b = b[9:0];

  wire ea_z = (e_a == 5'd0),  eb_z = (e_b == 5'd0);
  wire ea_o = (e_a == 5'd31), eb_o = (e_b == 5'd31);
  wire fa_z = (f_a == 10'd0), fb_z = (f_b == 10'd0);

  wire zero_a = ea_z & fa_z,  zero_b = eb_z & fb_z;
  wire nan_a  = ea_o & ~fa_z, nan_b  = eb_o & ~fb_z;
  wire inf_a  = ea_o & fa_z,  inf_b  = eb_o & fb_z;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  wire [10:0] M_a = {~ea_z, f_a};
  wire [10:0] M_b = {~eb_z, f_b};

  // ---------------- leading-one positions ----------------
  wire [3:0] pa, pb;
  lod11 u_loda (.v(M_a), .pos(pa));
  lod11 u_lodb (.v(M_b), .pos(pb));
  wire [4:0] P = {1'b0, pa} + {1'b0, pb};        // 20 - (lzc_a + lzc_b)

  wire [5:0] ea_eff = ea_z ? 6'd1 : {1'b0, e_a};
  wire [5:0] eb_eff = eb_z ? 6'd1 : {1'b0, e_b};
  wire [5:0] Sp  = ea_eff + eb_eff;              // 2..62
  wire [6:0] Ssp = {2'b0, P} + {1'b0, Sp};       // 20 + Ss

  // ---------------- partial products (flat) ----------------
  wire [11*22-1:0] rf;
  genvar gi;
  generate
    for (gi = 0; gi < 11; gi = gi + 1) begin : g_pp
      assign rf[gi*22 +: 22] = ({22{M_b[gi]}} & {11'b0, M_a}) << gi;
    end
  endgenerate

  // ---------------- CSA tree: 11 -> 2 ----------------
  function [21:0] csum;
    input [21:0] x, y, z;
    csum = x ^ y ^ z;
  endfunction
  function [21:0] ccar;
    input [21:0] x, y, z;
    ccar = ((x & y) | (y & z) | (x & z)) << 1;
  endfunction

  wire [21:0] r0 = rf[0*22 +: 22],  r1 = rf[1*22 +: 22],  r2 = rf[2*22 +: 22];
  wire [21:0] r3 = rf[3*22 +: 22],  r4 = rf[4*22 +: 22],  r5 = rf[5*22 +: 22];
  wire [21:0] r6 = rf[6*22 +: 22],  r7 = rf[7*22 +: 22],  r8 = rf[8*22 +: 22];
  wire [21:0] r9 = rf[9*22 +: 22],  ra = rf[10*22 +: 22];

  wire [21:0] s1a = csum(r0, r1, r2),  c1a = ccar(r0, r1, r2);
  wire [21:0] s1b = csum(r3, r4, r5),  c1b = ccar(r3, r4, r5);
  wire [21:0] s1c = csum(r6, r7, r8),  c1c = ccar(r6, r7, r8);

  wire [21:0] s2a = csum(s1a, c1a, s1b), c2a = ccar(s1a, c1a, s1b);
  wire [21:0] s2b = csum(c1b, s1c, c1c), c2b = ccar(c1b, s1c, c1c);

  wire [21:0] s3a = csum(s2a, c2a, s2b), c3a = ccar(s2a, c2a, s2b);
  wire [21:0] s3b = csum(c2b, r9, ra),   c3b = ccar(c2b, r9, ra);

  wire [21:0] s4a = csum(s3a, c3a, s3b), c4a = ccar(s3a, c3a, s3b);

  wire [21:0] s5a = csum(s4a, c4a, c3b), c5a = ccar(s4a, c4a, c3b);

  wire [21:0] P0;
  sklansky_add #(22) u_cpa (.x(s5a), .y(c5a), .s(P0));

  // ---------------- shift amount (independent of the product) ----------------
  wire [6:0] sB = 7'd35 - {1'b0, Sp};
  wire       subsel = (Sp <= 6'd35) & (Ssp < 7'd35);
  wire [5:0] s  = subsel ? sB[5:0] : {1'b0, P};
  wire [4:0] s5b = s[4:0];
  wire       szr = s[5];

  // ---------------- tapered funnel shifter with sticky ----------------
  wire [32:0] w   = {P0, 11'b0};
  wire        st16 = s5b[4] & (|w[15:0]);
  wire [27:0] t16  = s5b[4] ? {11'b0, w[32:16]} : w[27:0];
  wire        st8  = s5b[3] & (|t16[7:0]);
  wire [19:0] t8   = s5b[3] ? t16[27:8] : t16[19:0];
  wire        st4  = s5b[2] & (|t8[3:0]);
  wire [15:0] t4   = s5b[2] ? t8[19:4] : t8[15:0];
  wire        st2  = s5b[1] & (|t4[1:0]);
  wire [13:0] t2   = s5b[1] ? t4[15:2] : t4[13:0];
  wire        st1  = s5b[0] & t2[0];
  wire [12:0] Z    = s5b[0] ? t2[13:1] : t2[12:0];

  wire S_lost = st16 | st8 | st4 | st2 | st1;

  // ---------------- normalise / round ----------------
  wire        ru_nd = Z[1] & (Z[0] | S_lost | Z[2]);
  wire        ru_d  = Z[0] & (S_lost | Z[1]);
  wire        dlt   = ~Z[12] & (Ssp >= 7'd36);
  wire [10:0] I     = dlt ? Z[11:1] : Z[12:2];
  wire        cin   = dlt ? ru_d : ru_nd;

  wire A0 = &I[3:0];
  wire A1 = &I[7:4];
  wire A9 = &I[9:8];
  wire and_lo = A0 & A1 & A9;

  wire [9:0] c;
  assign c[0] = cin;
  assign c[1] = cin & I[0];
  assign c[2] = cin & (&I[1:0]);
  assign c[3] = cin & (&I[2:0]);
  assign c[4] = cin & A0;
  assign c[5] = cin & A0 & I[4];
  assign c[6] = cin & A0 & (&I[5:4]);
  assign c[7] = cin & A0 & (&I[6:4]);
  assign c[8] = cin & A0 & A1;
  assign c[9] = cin & A0 & A1 & I[8];

  wire c10 = cin & and_lo;
  wire [9:0] Mi_lo = I[9:0] ^ c;
  wire [10:0] Mi = { I[10] ^ c10, Mi_lo };
  wire carry_out = c10 & I[10];

  // ---------------- exponent (precomputed for both rounding cases) ----------
  wire normal = (Ssp >= 7'd36) | ((Ssp == 7'd35) & Z[12]);
  wire [4:0] e_base = Z[12] ? (Ssp - 7'd34) : (Ssp - 7'd35);
  wire [4:0] e_hi   = e_base + 5'd1;
  wire ovf_lo = Z[12] ? (Ssp > 7'd64) : (Ssp > 7'd65);
  wire ovf_hi = Z[12] ? (Ssp > 7'd63) : (Ssp > 7'd64);
  wire [4:0] e_sel = carry_out ? e_hi : e_base;
  wire ovf = normal & (carry_out ? ovf_hi : ovf_lo);

  // ---------------- pack ----------------
  wire is_nan  = nan_in;
  wire special = is_nan | inf_in;               // force +-inf / nan (early)
  wire zero_any = zero_in | szr;
  wire force31 = special | (~zero_any & ovf);

  wire [4:0] e_math = normal ? e_sel : {4'b0, Mi[10]};
  wire [4:0] exp_y  = force31 ? 5'd31 : (zero_any ? 5'd0 : e_math);
  wire [9:0] frac_y = is_nan ? 10'h200 : ((force31 | zero_any) ? 10'd0 : Mi[9:0]);
  wire       sign_y = is_nan ? 1'b0 : (s_a ^ s_b);

  assign y = {sign_y, exp_y, frac_y};
endmodule
