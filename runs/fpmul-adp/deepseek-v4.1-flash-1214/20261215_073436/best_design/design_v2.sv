// fp_mul_e5f10 -- IEEE binary16 multiplier, unified single-shifter implementation
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------- unpack / classify ----------------
  wire       s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],   f_b = b[9:0];

  wire e_a_z = (e_a == 5'd0),  e_b_z = (e_b == 5'd0);
  wire e_a_o = (e_a == 5'h1F), e_b_o = (e_b == 5'h1F);
  wire f_a_z = (f_a == 10'd0), f_b_z = (f_b == 10'd0);

  wire zero_a = e_a_z & f_a_z;
  wire zero_b = e_b_z & f_b_z;
  wire inf_a  = e_a_o & f_a_z;
  wire inf_b  = e_b_o & f_b_z;
  wire nan_a  = e_a_o & ~f_a_z;
  wire nan_b  = e_b_o & ~f_b_z;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire s_y     = s_a ^ s_b;

  // ---------------- significands / exponents ----------------
  wire [10:0] m_a = {~e_a_z, f_a};
  wire [10:0] m_b = {~e_b_z, f_b};
  wire [4:0]  ea  = e_a_z ? 5'd1 : e_a;
  wire [4:0]  eb  = e_b_z ? 5'd1 : e_b;

  wire [21:0] P = m_a * m_b;          // value = P * 2^(exp_sum - 50)

  // ---------------- leading zero count of P ----------------
  wire [15:0] v16 = P[15:0];
  wire s8 = |v16[15:8];
  wire [7:0] w8 = s8 ? v16[15:8] : v16[7:0];
  wire s4 = |w8[7:4];
  wire [3:0] w4 = s4 ? w8[7:4] : w8[3:0];
  wire s2 = |w4[3:2];
  wire [1:0] w2 = s2 ? w4[3:2] : w4[1:0];
  wire s1 = w2[1];
  wire [3:0] lz16 = {~s8, ~s4, ~s2, ~s1};

  wire [7:0] v6 = {P[21:16], 2'b00};
  wire t4 = |v6[7:4];
  wire [3:0] u4 = t4 ? v6[7:4] : v6[3:0];
  wire t2 = |u4[3:2];
  wire [1:0] u2 = t2 ? u4[3:2] : u4[1:0];
  wire t1 = u2[1];
  wire [2:0] lz6 = {~t4, ~t2, ~t1};

  wire hi_any = |P[21:16];
  wire [4:0] lz = hi_any ? {2'b0, lz6} : ({1'b0, lz16} + 5'd6);

  // ---------------- shift amount ----------------
  wire [5:0] exp_sum = {1'b0, ea} + {1'b0, eb};
  wire [5:0] lz15    = {1'b0, lz} + 6'd15;
  wire       subnormal = (exp_sum < lz15);
  wire [5:0] minv    = subnormal ? exp_sum : lz15;
  wire [5:0] s6      = 6'd26 - minv;
  wire [4:0] S       = s6[4:0];

  // ---------------- single right shifter with sticky ----------------
  wire [23:0] V0 = {P, 2'b00};
  wire [23:0] V1 = S[4] ? {16'b0, V0[23:17], |V0[16:0]} : V0;
  wire [23:0] V2 = S[3] ? {8'b0,  V1[23:9],  |V1[8:0]}  : V1;
  wire [23:0] V3 = S[2] ? {4'b0,  V2[23:5],  |V2[4:0]}  : V2;
  wire [23:0] V4 = S[1] ? {2'b0,  V3[23:3],  |V3[2:0]}  : V3;
  wire [23:0] V5 = S[0] ? {1'b0,  V4[23:2],  |V4[1:0]}  : V4;

  // ---------------- round ----------------
  wire [10:0] M      = V5[12:2];
  wire        guard  = V5[1];
  wire        sticky = V5[0];
  wire        round  = guard & (sticky | M[0]);
  wire [11:0] M_r    = {1'b0, M} + {11'b0, round};
  wire        inc    = M_r[11] | (subnormal & M_r[10]);
  wire [9:0]  frac   = M_r[9:0];

  // ---------------- exponent ----------------
  wire [6:0] e_y_pre = {1'b0, exp_sum} - 7'd14 - {2'b0, lz};
  wire [6:0] e_pre   = subnormal ? 7'd0 : e_y_pre;
  wire [6:0] e_field = e_pre + {6'b0, inc};
  wire       overflow = e_field[6] | e_field[5] | (&e_field[4:0]);

  // ---------------- pack ----------------
  assign y = nan_in  ? 16'h7E00 :
             inf_in  ? {s_y, 5'h1F, 10'd0} :
             zero_in ? {s_y, 5'h00, 10'd0} :
             overflow ? {s_y, 5'h1F, 10'd0} :
                        {s_y, e_field[4:0], frac};
endmodule
