// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// design5: tapered funnel shifter, late-signal mux restructuring.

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

module prefix_inc #(parameter W = 12) (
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

  // ---------------- leading zero counts (0..10) ----------------
  function [3:0] lzc11;
    input [10:0] v;
    reg [15:0] w;
    reg [7:0]  p;
    reg [3:0]  q;
    reg [1:0]  r;
    reg [3:0]  lz;
    begin
      w     = {5'b0, v};
      lz[3] = (w[15:8] == 8'b0);
      p     = lz[3] ? w[7:0] : w[15:8];
      lz[2] = (p[7:4] == 4'b0);
      q     = lz[2] ? p[3:0] : p[7:4];
      lz[1] = (q[3:2] == 2'b0);
      r     = lz[1] ? q[1:0] : q[3:2];
      lz[0] = ~r[1];
      lzc11 = lz - 4'd5;
    end
  endfunction

  wire [3:0] la = lzc11(M_a);
  wire [3:0] lb = lzc11(M_b);
  wire [4:0] L  = {1'b0, la} + {1'b0, lb};

  wire [4:0] ea_eff = ea_z ? 5'd1 : e_a;
  wire [4:0] eb_eff = eb_z ? 5'd1 : e_b;
  wire [5:0] Sp     = {1'b0, ea_eff} + {1'b0, eb_eff};
  wire signed [6:0] Ss = $signed({1'b0, Sp}) - $signed({2'b0, L});

  // ---------------- partial products (flat) ----------------
  wire [11*22-1:0] rf;
  genvar gi;
  generate
    for (gi = 0; gi < 11; gi = gi + 1) begin : g_pp
      assign rf[gi*22 +: 22] = ({22{M_b[gi]}} & {11'b0, M_a}) << gi;
    end
  endgenerate

  // ---------------- sticky from partial product columns ----------------
  wire [20:0] col_or;
  genvar gc;
  generate
    for (gc = 0; gc < 21; gc = gc + 1) begin : g_col
      assign col_or[gc] = rf[0*22+gc] | rf[1*22+gc] | rf[2*22+gc] | rf[3*22+gc] |
                          rf[4*22+gc] | rf[5*22+gc] | rf[6*22+gc] | rf[7*22+gc] |
                          rf[8*22+gc] | rf[9*22+gc] | rf[10*22+gc];
    end
  endgenerate

  wire [21:0] pref;
  assign pref[0] = 1'b0;
  genvar gm;
  generate
    for (gm = 1; gm < 22; gm = gm + 1) begin : g_pref
      assign pref[gm] = |col_or[gm-1:0];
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

  // ---------------- shift amount (early) ----------------
  wire [6:0] s0  = 7'd20 - {2'b0, L};
  wire       s1v = (Sp <= 6'd35);
  wire [6:0] s1  = 7'd35 - {1'b0, Sp};
  wire [6:0] s   = (s1v && (s1 > s0)) ? s1 : s0;   // 0..33
  wire [4:0] s5b = s[4:0];
  wire       szr = s[5];                            // s >= 32 -> result is zero

  wire [6:0] m7 = s - 7'd11;
  wire [4:0] mi = (s <= 7'd11) ? 5'd0 : (m7 > 7'd21 ? 5'd21 : m7[4:0]);
  wire       S_lost = pref[mi];

  // ---------------- tapered funnel shifter ----------------
  wire [32:0] w = {P0, 11'b0};
  wire [27:0] t16 = s5b[4] ? {11'b0, w[32:16]} : w[27:0];
  wire [19:0] t8  = s5b[3] ? t16[27:8]  : t16[19:0];
  wire [15:0] t4  = s5b[2] ? t8[19:4]   : t8[15:0];
  wire [13:0] t2  = s5b[1] ? t4[15:2]   : t4[13:0];
  wire [12:0] t1  = s5b[0] ? t2[13:1]   : t2[12:0];

  wire [12:0] Z = szr ? 13'b0 : t1;

  // ---------------- normalise / round ----------------
  wire        dlt  = ~Z[12] & (Ss >= 7'sd16);
  wire [10:0] I0   = Z[12:2];
  wire [10:0] I1   = Z[11:1];
  wire        ru0  = Z[1] & (Z[0] | S_lost | Z[2]);
  wire        ru1  = Z[0] & (S_lost | Z[1]);
  wire [10:0] I    = dlt ? I1 : I0;
  wire        ru   = dlt ? ru1 : ru0;
  wire [11:0] M;
  prefix_inc #(12) u_inc (.v({1'b0, I}), .cin(ru), .s(M));

  // ---------------- exponent ----------------
  wire [6:0] p0 = Ss - 7'sd15;
  wire [6:0] p1 = Ss - 7'sd14;
  wire [6:0] p2 = Ss - 7'sd13;
  wire gt16 = (Ss >= 7'sd16);
  wire eq15 = (Ss == 7'sd15);
  wire normal = gt16 | (eq15 & Z[12]);

  wire [6:0] ea_ = Z[12] ? p2 : p1;      // carry case
  wire [6:0] eb_ = Z[12] ? p1 : p0;      // no carry
  wire [6:0] e_sel = M[11] ? ea_ : eb_;
  wire ovf1 = (p1 > 7'sd30), ovf2 = (p2 > 7'sd30), ovf0 = (p0 > 7'sd30);
  wire ovfa = Z[12] ? ovf2 : ovf1;
  wire ovfb = Z[12] ? ovf1 : ovf0;
  wire ovf  = normal & (M[11] ? ovfa : ovfb);

  wire [4:0] E_field = normal ? e_sel[4:0] : {4'b0, M[10]};

  // ---------------- pack ----------------
  wire is_nan = nan_in;
  wire is_inf = ~nan_in & (inf_in | (~zero_in & ovf));
  wire nf     = is_nan | is_inf;
  wire use_e  = ~nf & ~zero_in;
  wire [4:0] ebase = nf ? 5'd31 : 5'd0;
  wire [4:0] exp_y = use_e ? E_field : ebase;

  wire use_m = ~nf & ~zero_in;
  wire [9:0] fbase = is_nan ? 10'h200 : 10'd0;
  wire [9:0] frac_y = use_m ? M[9:0] : fbase;
  wire       sign_y = is_nan ? 1'b0 : (s_a ^ s_b);

  assign y = {sign_y, exp_y, frac_y};
endmodule
