// fp_mul_e5f10 -- IEEE binary16 multiplier
//  * operand leading-one index found from the input, in parallel with the
//    significand multiply -> shift amount known early
//  * the remaining one-bit uncertainty (delta) selects the result window
//  * sticky from a thermometer mask, balanced OR tree
//  * rounding carry expressed as a single AO level, flat final pack
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a, b;
  output [15:0] y;

  // ---------------- unpack / classify ----------------
  wire       s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],   f_b = b[9:0];

  wire e_a_z = ~|e_a, e_b_z = ~|e_b;
  wire e_a_o = &e_a,  e_b_o = &e_b;
  wire f_a_z = ~|f_a, f_b_z = ~|f_b;

  wire zero_a = e_a_z & f_a_z, zero_b = e_b_z & f_b_z;
  wire inf_a  = e_a_o & f_a_z, inf_b  = e_b_o & f_b_z;
  wire nan_a  = e_a_o & ~f_a_z, nan_b = e_b_o & ~f_b_z;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire s_y     = s_a ^ s_b;

  wire [10:0] m_a = {~e_a_z, f_a};
  wire [10:0] m_b = {~e_b_z, f_b};
  wire [4:0]  ea  = e_a_z ? 5'd1 : e_a;
  wire [4:0]  eb  = e_b_z ? 5'd1 : e_b;

  // ---------------- leading-one index of an 11-bit significand ----------------
  function automatic [3:0] msbi;
    input [10:0] v;
    reg s8, s4, s2;
    reg [7:0] w8;
    reg [3:0] w4;
    reg [1:0] w2;
    begin
      s8 = |v[10:8];
      w8 = s8 ? {5'b0, v[10:8]} : v[7:0];
      s4 = |w8[7:4];
      w4 = s4 ? w8[7:4] : w8[3:0];
      s2 = |w4[3:2];
      w2 = s2 ? w4[3:2] : w4[1:0];
      msbi = {s8, s4, s2, w2[1]};
    end
  endfunction

  wire [3:0] ia = msbi(m_a);
  wire [3:0] ib = msbi(m_b);
  wire [4:0] isum = {1'b0, ia} + {1'b0, ib};      // 0..20

  // ---------------- shift amount ----------------
  wire [6:0] exp_sum = {2'b0, ea} + {2'b0, eb};            // 2..60
  wire signed [6:0] A_s = 7'sd26 - $signed(exp_sum);       // 26 - exp_sum
  wire signed [6:0] B_s = $signed({2'b0, isum}) - 7'sd10;  // isum - 10
  wire        caseA = (B_s >= A_s);
  wire signed [6:0] s0s = caseA ? B_s : A_s;
  wire [4:0]  S0   = s0s[4:0];                             // 0..24
  wire signed [6:0] Ks = 7'sd35 - $signed(exp_sum) - $signed({2'b0, isum});

  // early exponent candidates: E_j = j - Ks  (j = 0,1,2)
  wire signed [6:0] E0s = 7'sd0 - Ks;
  wire signed [6:0] E1s = 7'sd1 - Ks;
  wire signed [6:0] E2s = 7'sd2 - Ks;
  wire [4:0] E0 = E0s[4:0], E1 = E1s[4:0], E2 = E2s[4:0];
  wire O0 = (E0s >= 7'sd31), O1 = (E1s >= 7'sd31), O2 = (E2s >= 7'sd31);

  // ---------------- significand product ----------------
  wire [21:0] P = m_a * m_b;
  wire [23:0] E = {P, 2'b00};

  // ---------------- sticky: OR of P bits below position S0 ----------------
  wire [21:0] mask;
  genvar gi;
  generate
    for (gi = 0; gi < 22; gi = gi + 1) begin : g_mask
      assign mask[gi] = (S0 > (gi + 2));
    end
  endgenerate
  wire [21:0] t  = P & mask;
  wire [5:0]  l1 = {|t[3:0], |t[7:4], |t[11:8], |t[15:12], |t[19:16], |t[21:20]};
  wire [1:0]  l2 = {|l1[2:0], |l1[5:3]};
  wire        stc0 = l2[0] | l2[1];

  // ---------------- right shifter, shrinking width: R = (E >> S0)[13:0] ----------------
  wire [23:0] outA = S0[4] ? {16'b0, E[23:16]} : E;
  wire [20:0] outB = S0[3] ? {5'b0, outA[23:8]} : outA[20:0];
  wire [16:0] outC = S0[2] ? {1'b0, outB[20:4]} : outB[16:0];
  wire [14:0] outD = S0[1] ? {1'b0, outC[16:2]} : outC[14:0];
  wire [13:0] R    = S0[0] ? outD[14:1] : outD[13:0];

  // ---------------- resolve delta, select window ----------------
  wire delta_p = caseA & R[13];
  wire [10:0] M   = delta_p ? R[13:3] : R[12:2];
  wire        g   = delta_p ? R[2]    : R[1];
  wire        st  = stc0 | R[0] | (delta_p & R[1]);
  wire        rup = g & (st | M[0]);

  // prefix-AND of M: p8[k] = &M[k:0]
  wire [9:0] p1, p2, p4, p8;
  assign p1[0] = M[0];
  assign p2[0] = p1[0];
  assign p4[0] = p2[0];
  assign p8[0] = p4[0];
  genvar k;
  generate
    for (k = 1; k < 10; k = k + 1) begin : g_pa
      assign p1[k] = M[k] & M[k-1];
      assign p2[k] = (k >= 2) ? (p1[k] & p1[k-2]) : p1[k];
      assign p4[k] = (k >= 4) ? (p2[k] & p2[k-4]) : p2[k];
      assign p8[k] = (k >= 8) ? (p4[k] & p4[k-8]) : p4[k];
    end
  endgenerate

  wire [9:0] frac_r;
  assign frac_r[0] = M[0] ^ rup;
  generate
    for (k = 1; k < 10; k = k + 1) begin : g_fr
      assign frac_r[k] = M[k] ^ (rup & p8[k-1]);
    end
  endgenerate

  // ---------------- carry / exponent ----------------
  wire sub_d = ~caseA | (Ks >= $signed({6'b0, delta_p}));
  wire W9    = p8[9];                          // &M[9:0]
  wire       A_t = sub_d & M[10];
  wire       B_t = W9 & (sub_d | M[10]);
  wire       carry = A_t | (rup & B_t);

  wire [4:0] ea_j = delta_p ? E1 : E0;
  wire [4:0] eb_j = delta_p ? E2 : E1;
  wire       oa_j = delta_p ? O1 : O0;
  wire       ob_j = delta_p ? O2 : O1;

  wire [4:0] e_c0 = sub_d ? 5'd0 : (oa_j ? 5'h1F : ea_j);
  wire [4:0] e_c1 = sub_d ? 5'd1 : (ob_j ? 5'h1F : eb_j);
  wire       ovf  = carry ? (~sub_d & ob_j) : (~sub_d & oa_j);

  wire [4:0] exp_sel = carry ? e_c1 : e_c0;

  // ---------------- pack ----------------
  wire force_inf = inf_in | ovf;
  wire [4:0] exp_y  = nan_in ? 5'h1F : force_inf ? 5'h1F : zero_in ? 5'h00 : exp_sel;
  wire [9:0] frac_y = nan_in ? 10'h200 : (force_inf | zero_in) ? 10'h000 : frac_r;
  wire       sign_y = nan_in ? 1'b0 : s_y;

  assign y = {sign_y, exp_y, frac_y};
endmodule
