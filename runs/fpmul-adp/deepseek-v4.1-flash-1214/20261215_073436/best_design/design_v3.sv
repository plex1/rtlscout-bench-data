// fp_mul_e5f10 -- IEEE binary16 multiplier
//  * leading-one index of each operand found directly from the input, in
//    parallel with the significand multiply -> shift amount known early
//  * the only remaining uncertainty is one bit (delta), resolved at the end
//  * sticky computed with a thermometer mask in parallel with the shifter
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
  wire signed [6:0] s_sub = 7'sd26 - $signed(exp_sum);     // 26 - exp_sum
  wire signed [6:0] s_nrm = $signed({2'b0, isum}) - 7'sd10;
  wire        caseA = (s_nrm >= s_sub);
  wire signed [6:0] s0s = caseA ? s_nrm : s_sub;
  wire [4:0]  S0   = s0s[4:0];                             // 0..24
  wire signed [6:0] K = 7'sd35 - $signed(exp_sum) - $signed({2'b0, isum});

  // ---------------- significand product ----------------
  wire [21:0] P = m_a * m_b;
  wire [23:0] E = {P, 2'b00};

  // ---------------- sticky: OR of bits strictly below position S0 ----------------
  wire [23:0] mask;
  genvar gi;
  generate
    for (gi = 0; gi < 24; gi = gi + 1) begin : g_mask
      assign mask[gi] = (S0 > gi);
    end
  endgenerate
  wire stc0 = |(E & mask);

  // ---------------- right shifter, shrinking width: R = (E >> S0)[13:0] ----------------
  wire [23:0] outA = S0[4] ? {16'b0, E[23:16]} : E;
  wire [20:0] outB = S0[3] ? {5'b0, outA[23:8]} : outA[20:0];
  wire [16:0] outC = S0[2] ? {1'b0, outB[20:4]} : outB[16:0];
  wire [14:0] outD = S0[1] ? {1'b0, outC[16:2]} : outC[14:0];
  wire [13:0] R    = S0[0] ? outD[14:1] : outD[13:0];

  // ---------------- resolve delta ----------------
  wire delta_raw = caseA ? R[13] : R[12];
  wire delta_p   = caseA & R[13];
  wire subnormal = ~caseA | (K >= $signed({6'b0, R[13]}));

  // ---------------- window select + round ----------------
  wire [10:0] M   = delta_p ? R[13:3] : R[12:2];
  wire        g   = delta_p ? R[2]    : R[1];
  wire        st  = stc0 | R[0] | (delta_p & R[1]);
  wire        rup = g & (st | M[0]);

  wire [11:0] M_r   = {1'b0, M} + {11'b0, rup};
  wire        carry = M_r[11] | (subnormal & M_r[10]);
  wire [9:0]  frac  = M_r[9:0];

  // ---------------- exponent ----------------
  wire signed [6:0] e_pre_s = subnormal ? 7'sd0 : ($signed({6'b0, delta_raw}) - K);
  wire [6:0] e_field  = e_pre_s[6:0] + {6'b0, carry};
  wire       overflow = (e_field >= 7'd31);

  // ---------------- pack ----------------
  assign y = nan_in   ? 16'h7E00 :
             inf_in   ? {s_y, 5'h1F, 10'd0} :
             zero_in  ? {s_y, 5'h00, 10'd0} :
             overflow ? {s_y, 5'h1F, 10'd0} :
                        {s_y, e_field[4:0], frac};
endmodule
