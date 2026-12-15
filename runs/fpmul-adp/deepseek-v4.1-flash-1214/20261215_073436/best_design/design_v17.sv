// fp_mul_e5f10 -- IEEE binary16 multiplier
//  * leading-one index found from the raw mantissa bits (normal case = 10)
//  * exponent: (exp_sum - 35/34/33) precomputed early, one late adder per
//    candidate; specials folded in so the tail is just a mux
//  * 3-stage (4:1 mux) barrel shifter, sticky from the discarded bits
//  * rounding increment via a prefix-AND tree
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

  // ---------------- early exponent bases ----------------
  wire [5:0] exp_sum = {1'b0, ea} + {1'b0, eb};   // 2..60
  wire [6:0] P35 = {1'b0, exp_sum} - 7'd35;       // signed, early
  wire [6:0] P34 = P35 + 7'd1;
  wire [6:0] P33 = P35 + 7'd2;

  // ---------------- exponent candidates: one late adder each ----------------
  wire [6:0] M0 = P35 + {2'b0, isum};             // T - 35
  wire [6:0] M1 = P34 + {2'b0, isum};             // T - 34
  wire [6:0] M2 = P33 + {2'b0, isum};             // T - 33

  wire sub0 = M0[6] | (~|M0[5:0]);                // T <= 35
  wire sub1 = M0[6];                              // T <= 34
  wire caseA = ~sub0;                             // T >= 36
  wire o0 = ~sub0 & (M0 >= 7'd31);
  wire o1 = ~sub1 & (M1 >= 7'd31);
  wire o2 = ~sub1 & (M2 >= 7'd31);

  wire [4:0] sp_val = (nan_in | inf_in) ? 5'h1F : 5'h00;
  wire       sp_any = nan_in | inf_in | zero_in;
  wire [4:0] V00 = sp_any ? sp_val : sub0 ? 5'd0 : o0 ? 5'h1F : M0[4:0];
  wire [4:0] V01 = sp_any ? sp_val : sub1 ? 5'd1 : o1 ? 5'h1F : M1[4:0];
  wire [4:0] V11 = sp_any ? sp_val : sub1 ? 5'd2 : o2 ? 5'h1F : M2[4:0];

  // ---------------- shift amount ----------------
  wire [5:0] V6  = 6'd26 - exp_sum;               // 26 - exp_sum
  wire [5:0] U6  = {1'b0, isum} - 6'd10;          // isum - 10
  wire [4:0] S0  = caseA ? U6[4:0] : V6[4:0];     // 0..24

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

  // ---------------- carry ----------------
  wire sub_d = delta_p ? sub1 : sub0;
  wire W9    = p8[9];                          // &M[9:0]
  wire       A_t = sub_d & M[10];
  wire       B_t = W9 & (sub_d | M[10]);
  wire       carry = A_t | (rup & B_t);

  // ---------------- exponent / overflow select ----------------
  wire [4:0] exp_sel = delta_p ? (carry ? V11 : V01) : (carry ? V01 : V00);
  wire       ovf_sel = delta_p ? (carry ? o2 : o1) : (carry ? o1 : o0);

  // ---------------- pack ----------------
  wire ok_f  = ~(nan_in | inf_in | zero_in | ovf_sel);
  wire [9:0] frac_y = (frac_r & {10{ok_f}}) | {nan_in, 9'b0};
  wire       sign_y = nan_in ? 1'b0 : s_y;

  assign y = {sign_y, exp_sel, frac_y};
endmodule
