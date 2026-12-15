// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// design10: design9 LOD + design7 exponent/pack tail.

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

module prefix_inc #(parameter W = 11) (
  input  [W-1:0] v,
  input          cin,
  output [W-1:0] s
);
  localparam M = $clog2(W);
  wire [(M+1)*W-1:0] p;
  assign p[0 +: W] = v;
  genvar l, i;
  generate
    for (l = 0; l < M; l = l + 1) begin : lvl
      for (i = 0; i < W; i = i + 1) begin : b
        if ((i >> l) & 1) begin : blk
          localparam integer J = ((i >> l) << l) - 1;
          assign p[(l+1)*W + i] = p[l*W + i] & p[l*W + J];
        end else begin : wht
          assign p[(l+1)*W + i] = p[l*W + i];
        end
      end
    end
  endgenerate
  wire [W-1:0] c = {p[M*W +: W-1] & {(W-1){cin}}, 1'b0} | {{(W-1){1'b0}}, cin};
  assign s = v ^ c;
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

  // ---------------- leading-one positions (10 - lzc) ----------------
  wire [3:0] pa, pb;
  lod11 u_loda (.v(M_a), .pos(pa));
  lod11 u_lodb (.v(M_b), .pos(pb));
  wire [4:0] P = {1'b0, pa} + {1'b0, pb};        // 20 - (lzc_a + lzc_b)

  wire [5:0] ea_eff = ea_z ? 6'd1 : {1'b0, e_a};
  wire [5:0] eb_eff = eb_z ? 6'd1 : {1'b0, e_b};
  wire [5:0] Sp = ea_eff + eb_eff;
  wire [6:0] Ssp = {2'b0, P} + {1'b0, Sp};        // 20 + (Sp - L)  in [2,82]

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

  // ---------------- shift amount ----------------
  wire [6:0] sB = 7'd35 - {1'b0, Sp};
  wire       subsel = (Ssp < 7'd35) & (Sp <= 6'd35);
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
  wire        dlt  = ~Z[12] & (Ssp >= 7'd36);
  wire [10:0] I    = dlt ? Z[11:1] : Z[12:2];
  wire        ru   = dlt ? (Z[0] & (S_lost | Z[1])) : (Z[1] & (Z[0] | S_lost | Z[2]));
  wire [10:0] Mi;
  prefix_inc #(11) u_inc (.v(I), .cin(ru), .s(Mi));
  wire carry_out = ru & (&I);

  // ---------------- exponent ----------------
  wire [6:0] p0 = Ssp - 7'd35;
  wire [6:0] p1 = Ssp - 7'd34;
  wire [6:0] p2 = Ssp - 7'd33;
  wire normal = (Ssp >= 7'd36) | ((Ssp == 7'd35) & Z[12]);
  wire [6:0] ea_ = Z[12] ? p2 : p1;
  wire [6:0] eb_ = Z[12] ? p1 : p0;
  wire [4:0] e_sel = carry_out ? ea_[4:0] : eb_[4:0];
  wire ovf1 = (p1 > 7'sd30), ovf2 = (p2 > 7'sd30), ovf0 = (p0 > 7'sd30);
  wire ovfa = Z[12] ? ovf2 : ovf1;
  wire ovfb = Z[12] ? ovf1 : ovf0;
  wire ovf  = normal & (carry_out ? ovfa : ovfb);

  // ---------------- pack ----------------
  wire is_nan  = nan_in;
  wire is_inf  = ~nan_in & (inf_in | (~zero_in & ovf));
  wire sel_num = ~is_nan & ~is_inf & ~zero_in & ~szr;
  wire sel_31  = is_nan | is_inf;

  wire [4:0] e_fld = normal ? e_sel : {4'b0, Mi[10]};
  wire [4:0] exp_y  = ({5{sel_num}} & e_fld) | {5{sel_31}};
  wire [9:0] frac_y = ({10{sel_num}} & Mi[9:0]) | {is_nan, 9'b0};
  wire       sign_y = is_nan ? 1'b0 : (s_a ^ s_b);

  assign y = {sign_y, exp_y, frac_y};
endmodule
