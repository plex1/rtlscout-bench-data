// fp_mul_e5f10 -- IEEE binary16 multiplier, unified single-shifter datapath.
module fp_mul_e5f10 (input [15:0] a, input [15:0] b, output [15:0] y);

  // ---------------- unpack / classify ----------------
  wire s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],   f_b = b[9:0];

  wire ez_a = ~|e_a, ez_b = ~|e_b;
  wire em_a = &e_a,  em_b = &e_b;
  wire fz_a = ~|f_a, fz_b = ~|f_b;

  wire zero_a = ez_a & fz_a;
  wire zero_b = ez_b & fz_b;
  wire nan_a  = em_a & ~fz_a;
  wire nan_b  = em_b & ~fz_b;
  wire inf_a  = em_a & fz_a;
  wire inf_b  = em_b & fz_b;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire s_y     = s_a ^ s_b;

  // ---------------- significands / exponent sum ----------------
  wire [10:0] m_a = {~ez_a, f_a};
  wire [10:0] m_b = {~ez_b, f_b};
  wire [5:0]  ea_e = ez_a ? 6'd1 : {1'b0, e_a};
  wire [5:0]  eb_e = ez_b ? 6'd1 : {1'b0, e_b};
  wire [5:0]  esum = ea_e + eb_e;              // 2 .. 62

  wire [21:0] prod = m_a * m_b;

  // ---------------- leading-zero count of prod (tree) ----------------
  // v = {prod, 10'b0} (32b): lz(v) = 21 - msb_pos(prod)
  wire [31:0] vv = {prod, 10'b0};
  wire        l4 = ~|vv[31:16];
  wire [15:0] w1 = l4 ? vv[15:0] : vv[31:16];
  wire        l3 = ~|w1[15:8];
  wire [7:0]  w2 = l3 ? w1[7:0] : w1[15:8];
  wire        l2 = ~|w2[7:4];
  wire [3:0]  w3 = l2 ? w2[3:0] : w2[7:4];
  wire        l1 = ~|w3[3:2];
  wire [1:0]  w4 = l1 ? w3[1:0] : w3[3:2];
  wire        l0 = ~w4[1];
  wire [4:0]  lz = {l4, l3, l2, l1, l0};
  wire [4:0]  k  = 5'd21 - lz;                 // msb position 0..21

  // ---------------- shift amount & exponent ----------------
  // D = esum + k - 35 ;  D>=1 -> normal (s=k-10, E=D) ; else subnormal (s=26-esum, E=0)
  wire signed [7:0] D = $signed({2'b0, esum}) + $signed({3'b0, k}) - 8'sd35;
  wire        dpos = ~D[7] & (|D[6:0]);        // D >= 1
  wire [5:0]  s_n  = {1'b0, k} - 6'd10;
  wire [5:0]  s_s  = 6'd26 - esum;
  wire [4:0]  s    = dpos ? s_n[4:0] : s_s[4:0];

  // ---------------- 5-stage right shifter with sticky ----------------
  wire [22:0] v0 = {prod, 1'b0};
  wire [22:0] v1 = s[0] ? {1'b0,  v0[22:1]}  : v0;
  wire [22:0] v2 = s[1] ? {2'b0,  v1[22:2]}  : v1;
  wire [22:0] v3 = s[2] ? {4'b0,  v2[22:4]}  : v2;
  wire [22:0] v4 = s[3] ? {8'b0,  v3[22:8]}  : v3;
  wire [22:0] v5 = s[4] ? {16'b0, v4[22:16]} : v4;
  wire [11:0] sh = v5[11:0];

  wire sticky = (s[1] & (|v1[1:0])) | (s[2] & (|v2[3:0])) |
                (s[3] & (|v3[7:0])) | (s[4] & (|v4[15:0]));

  wire [10:0] mant = sh[11:1];
  wire        rup  = sh[0] & (sticky | sh[1]);

  wire [5:0]  ebase = dpos ? D[5:0] : 6'd0;
  wire [16:0] comb  = {ebase, mant} + {16'b0, rup};
  // normal: mant[10] is the hidden bit, so the rounding carry lands in ebase (comb[11])
  // subnormal: mant[10]==0 and a carry into it means "rounded up to smallest normal"
  wire [5:0]  efin  = comb[16:11] + {5'b0, ~dpos & comb[10]};
  wire [9:0]  ffin  = comb[9:0];

  wire ovf  = (efin > 6'd30) & ~zero_in;
  wire spec = nan_in | inf_in | ovf;

  assign y = { nan_in ? 1'b0 : s_y,
               spec   ? 5'h1F : zero_in ? 5'd0 : efin[4:0],
               nan_in ? 10'h200 : (spec | zero_in) ? 10'd0 : ffin };
endmodule
