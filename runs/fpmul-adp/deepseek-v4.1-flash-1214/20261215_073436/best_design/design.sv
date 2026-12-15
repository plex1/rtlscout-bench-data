// fp_mul_e5f10 -- IEEE binary16 (1+5+10) floating point multiplier
//
// Architecture notes:
//  * The leading-one index of each operand is found from the raw mantissa
//    bits (normal operands have their hidden bit at position 10), so the
//    shift amount is known in parallel with the significand multiply.
//    S0 = max(26 - exp_sum, isum - 10) is the right shift applied to the
//    22-bit significand product (aligned with 2 extra low bits).
//  * Only a single bit (delta) of the normalisation remains unknown: whether
//    the product's leading one sits at isum or isum+1.  It is resolved at the
//    very end from the shifted result, selecting the mantissa window.
//  * The exponent uses T = exp_sum + isum: three fully folded candidates
//    (delta+carry = 0,1,2, including subnormal / overflow / special cases)
//    are precomputed, so the tail is just a mux.
//  * A 3-stage (4:1 mux) barrel shifter performs the alignment and the sticky
//    bit is accumulated from the bits discarded at each stage.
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

  // ---------------- leading-one index of a 10-bit fraction ----------------
  function automatic [3:0] msbi10;
    input [9:0] v;
    reg s8, s4, s2;
    reg [7:0] w8;
    reg [3:0] w4;
    reg [1:0] w2;
    begin
      s8 = |v[9:8];
      w8 = s8 ? {6'b0, v[9:8]} : v[7:0];
      s4 = |w8[7:4];
      w4 = s4 ? w8[7:4] : w8[3:0];
      s2 = |w4[3:2];
      w2 = s2 ? w4[3:2] : w4[1:0];
      msbi10 = {s8, s4, s2, w2[1]};
    end
  endfunction

  wire [3:0] ia = e_a_z ? msbi10(f_a) : 4'd10;
  wire [3:0] ib = e_b_z ? msbi10(f_b) : 4'd10;
  wire [4:0] isum = {1'b0, ia} + {1'b0, ib};      // 0..20

  // ---------------- shared sum: T = exp_sum + isum ----------------
  wire [5:0] exp_sum = {1'b0, ea} + {1'b0, eb};   // 2..60
  wire [6:0] T   = {1'b0, exp_sum} + {2'b0, isum};
  wire       caseA = (T >= 7'd36);

  // ---------------- shift amount ----------------
  wire [5:0] V6  = 6'd26 - exp_sum;               // 26 - exp_sum
  wire [5:0] U6  = {1'b0, isum} - 6'd10;          // isum - 10
  wire [4:0] S0  = caseA ? U6[4:0] : V6[4:0];     // 0..24

  // ---------------- early exponent candidates (specials folded in) ----------------
  wire       sub0 = (T <= 7'd35);
  wire       sub1 = (T <= 7'd34);
  wire [6:0] V00r = sub0 ? 7'd0  : (T >= 7'd66) ? 7'd31 : (T - 7'd35);
  wire [6:0] V01r = sub1 ? 7'd1  : (T >= 7'd65) ? 7'd31 : (T - 7'd34);
  wire [6:0] V11r = sub1 ? 7'd2  : (T >= 7'd64) ? 7'd31 : (T - 7'd33);
  wire [4:0] V00 = nan_in ? 5'h1F : inf_in ? 5'h1F : zero_in ? 5'h00 : V00r[4:0];
  wire [4:0] V01 = nan_in ? 5'h1F : inf_in ? 5'h1F : zero_in ? 5'h00 : V01r[4:0];
  wire [4:0] V11 = nan_in ? 5'h1F : inf_in ? 5'h1F : zero_in ? 5'h00 : V11r[4:0];

  // ---------------- significand product ----------------
  wire [21:0] P = m_a * m_b;
  wire [23:0] E = {P, 2'b00};

  // ---------------- 3-stage barrel shifter: R = (E >> S0)[13:0] ----------------
  wire [1:0]  k1  = S0[4:3];
  wire [23:0] sA  = (k1 == 2'd0) ? E :
                    (k1 == 2'd1) ? {8'b0, E[23:8]} :
                    (k1 == 2'd2) ? {16'b0, E[23:16]} : 24'b0;
  wire        stA = (k1 == 2'd1) ? (|E[7:0]) :
                    (k1 == 2'd2) ? (|E[15:0]) :
                    (k1 == 2'd3) ? (|E[23:0]) : 1'b0;

  wire [1:0]  k2  = S0[2:1];
  wire [14:0] sB  = (k2 == 2'd0) ? sA[14:0] :
                    (k2 == 2'd1) ? sA[16:2] :
                    (k2 == 2'd2) ? sA[18:4] : sA[20:6];
  wire        stB = (k2 == 2'd1) ? (|sA[1:0]) :
                    (k2 == 2'd2) ? (|sA[3:0]) :
                    (k2 == 2'd3) ? (|sA[5:0]) : 1'b0;

  wire [13:0] R    = S0[0] ? sB[14:1] : sB[13:0];
  wire        stc0 = stA | stB | (S0[0] & sB[0]);

  // ---------------- resolve delta, select window ----------------
  wire delta_p = caseA & R[13];
  wire [10:0] M   = delta_p ? R[13:3] : R[12:2];
  wire        g   = delta_p ? R[2]    : R[1];
  wire        st  = stc0 | R[0] | (delta_p & R[1]);
  wire        rup = g & (st | M[0]);

  // ---------------- rounding increment: &M[k-1:0] via reductions ----------------
  wire [9:0] frac_r;
  assign frac_r[0] = M[0] ^ rup;
  genvar k;
  generate
    for (k = 1; k < 10; k = k + 1) begin : g_fr
      assign frac_r[k] = M[k] ^ (rup & (&M[k-1:0]));
    end
  endgenerate
  wire W9 = &M[9:0];

  // ---------------- carry ----------------
  wire sub_d = delta_p ? sub1 : sub0;
  wire       A_t = sub_d & M[10];
  wire       B_t = W9 & (sub_d | M[10]);
  wire       carry = A_t | (rup & B_t);

  // ---------------- exponent select ----------------
  wire [4:0] exp_sel = delta_p ? (carry ? V11 : V01) : (carry ? V01 : V00);

  // ---------------- pack ----------------
  wire ovf_m = (T >= 7'd66) | (delta_p & (T == 7'd65));
  wire ok_f  = ~(nan_in | inf_in | zero_in | ovf_m);
  wire [9:0] frac_y = (frac_r & {10{ok_f}}) | {nan_in, 9'b0};
  wire       sign_y = nan_in ? 1'b0 : s_y;

  assign y = {sign_y, exp_sel, frac_y};
endmodule
