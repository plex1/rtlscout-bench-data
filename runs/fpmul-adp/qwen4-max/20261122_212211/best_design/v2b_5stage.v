// fp_mul_e5f10 -- IEEE binary16 multiplier, unified shift, 5-stage barrel.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire       s_y = a[15] ^ b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

  wire az = (e_a == 5'd0);
  wire bz = (e_b == 5'd0);
  wire zero_a = az & ~(|f_a);
  wire zero_b = bz & ~(|f_b);
  wire inf_a  = (e_a == 5'd31) & ~(|f_a);
  wire inf_b  = (e_b == 5'd31) & ~(|f_b);
  wire nan_in = ((e_a == 5'd31) & (|f_a)) | ((e_b == 5'd31) & (|f_b))
              | (inf_a & zero_b) | (zero_a & inf_b);

  wire [10:0] m_a = {~az, f_a};
  wire [10:0] m_b = {~bz, f_b};
  wire [21:0] prod = m_a * m_b;

  // leading-one position p (tree, 0 when prod == 0)
  wire        b4  = |prod[21:16];
  wire [15:0] v16 = b4 ? {10'b0, prod[21:16]} : prod[15:0];
  wire        b3  = |v16[15:8];
  wire [7:0]  v8  = b3 ? v16[15:8] : v16[7:0];
  wire        b2  = |v8[7:4];
  wire [3:0]  v4  = b2 ? v8[7:4] : v8[3:0];
  wire        b1  = |v4[3:2];
  wire [1:0]  v2  = b1 ? v4[3:2] : v4[1:0];
  wire        b0  = v2[1];
  wire [4:0]  p   = {b4, b3, b2, b1, b0};

  // early exponent arithmetic (in parallel with multiplier)
  wire [5:0] E   = {1'b0, (az ? 5'd1 : e_a)} + {1'b0, (bz ? 5'd1 : e_b)};
  wire signed [6:0] Sp = {1'b0, E} - 7'sd36;          // E - 36
  wire        e_le4 = (E <= 6'd4);
  wire [5:0]  d6   = 6'd36 - E;
  wire [4:0]  D    = e_le4 ? 5'd31 : d6[4:0];         // clamped 36-E

  // after p: single add then mux
  wire signed [6:0] diff = {2'b00, p} + Sp;           // p + E - 36
  wire [4:0]  t   = diff[6] ? D : p;                  // max(p, D), 0..31
  wire signed [6:0] ec0 = diff + 7'sd1;
  wire signed [6:0] ec1 = diff + 7'sd2;

  // 33-bit right barrel shifter (5 stages) with per-stage sticky capture
  wire [32:0] w0  = {prod, 11'b0};
  wire [32:0] s1  = t[0] ? {1'b0,  w0[32:1]}  : w0;
  wire        k1  = t[0] & w0[0];
  wire [32:0] s2  = t[1] ? {2'b0,  s1[32:2]}  : s1;
  wire        k2  = k1 | (t[1] & (|s1[1:0]));
  wire [32:0] s4  = t[2] ? {4'b0,  s2[32:4]}  : s2;
  wire        k4  = k2 | (t[2] & (|s2[3:0]));
  wire [32:0] s8  = t[3] ? {8'b0,  s4[32:8]}  : s4;
  wire        k8  = k4 | (t[3] & (|s4[7:0]));
  wire [32:0] s16 = t[4] ? {16'b0, s8[32:16]} : s8;
  wire        sticky = k8 | (t[4] & (|s8[15:0]));

  wire        guard    = s16[0];
  wire [10:0] mant_pre = s16[11:1];
  wire        round_up = guard & (sticky | mant_pre[0]);
  wire [11:0] mant_round = {1'b0, mant_pre} + {11'b0, round_up};
  wire        carry11  = mant_round[11];

  wire signed [6:0] expc = carry11 ? ec1 : ec0;
  wire overflow = (expc >= 7'sd31);
  wire exp_pos  = (expc >= 7'sd1);
  wire [4:0] expf  = exp_pos ? expc[4:0] : {4'b0, mant_round[10]};
  wire [9:0] frac  = carry11 ? mant_round[10:1] : mant_round[9:0];

  // E<=4 special case: result is 0, or 1-ulp only when E==4
  wire tiny = (E == 6'd4) & prod[21] & (|prod[20:0]);
  wire [15:0] y_tiny = {s_y, 14'b0, tiny};

  wire [15:0] y_main = nan_in ? 16'h7E00
                     : (inf_a | inf_b | overflow) ? {s_y, 15'h7C00}
                     : {s_y, expf, frac};

  assign y = (e_le4 & ~nan_in & ~inf_a & ~inf_b) ? y_tiny : y_main;
endmodule
