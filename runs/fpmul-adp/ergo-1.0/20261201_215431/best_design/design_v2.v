// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// Architecture: raw 11x11 product, tree leading-bit detect, single right-shift
// align/round path.  Both-subnormal products always round to zero.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // unpack
  wire       s_a = a[15];
  wire       s_b = b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

  wire e_a_zero = (e_a == 5'd0);
  wire e_b_zero = (e_b == 5'd0);
  wire e_a_ones = (e_a == 5'd31);
  wire e_b_ones = (e_b == 5'd31);
  wire f_a_zero = (f_a == 10'd0);
  wire f_b_zero = (f_b == 10'd0);

  wire zero_a = e_a_zero & f_a_zero;
  wire zero_b = e_b_zero & f_b_zero;
  wire inf_a  = e_a_ones & f_a_zero;
  wire inf_b  = e_b_ones & f_b_zero;
  wire nan_a  = e_a_ones & ~f_a_zero;
  wire nan_b  = e_b_ones & ~f_b_zero;

  wire nan_out  = nan_a | nan_b | (inf_a & zero_b) | (inf_b & zero_a);
  wire inf_out  = (inf_a | inf_b) & ~nan_out;
  wire zero_in  = zero_a | zero_b;
  wire s_y      = s_a ^ s_b;

  // significands and effective exponents (subnormal: exponent 1, no hidden bit)
  wire [10:0] m_a = {~e_a_zero, f_a};
  wire [10:0] m_b = {~e_b_zero, f_b};
  wire [5:0]  e_sum = (e_a_zero ? 6'd1 : {1'b0, e_a})
                    + (e_b_zero ? 6'd1 : {1'b0, e_b});

  wire [21:0] prod = m_a * m_b;

  // ---- tree leading-bit position (msb index 0..21) ----
  wire [5:0] gn;
  assign gn[5] = |prod[21:20];
  assign gn[4] = |prod[19:16];
  assign gn[3] = |prod[15:12];
  assign gn[2] = |prod[11:8];
  assign gn[1] = |prod[7:4];
  assign gn[0] = |prod[3:0];

  reg [2:0] grp;
  reg [3:0] nib;
  always @* begin
    if      (gn[5]) begin grp = 3'd5; nib = {2'b0, prod[21:20]}; end
    else if (gn[4]) begin grp = 3'd4; nib = prod[19:16]; end
    else if (gn[3]) begin grp = 3'd3; nib = prod[15:12]; end
    else if (gn[2]) begin grp = 3'd2; nib = prod[11:8]; end
    else if (gn[1]) begin grp = 3'd1; nib = prod[7:4]; end
    else            begin grp = 3'd0; nib = prod[3:0]; end
  end
  wire [1:0] off = {nib[2] | nib[3], nib[3] | (~nib[2] & nib[1])};
  wire [4:0] msb = {grp, 2'b00} + {3'd0, off};

  // normal-path shift: put leading one at bit 10 of an 11-bit mantissa
  wire signed [7:0] e_sum_s = $signed({2'b0, e_sum});
  wire signed [7:0] r_n     = $signed({3'b0, msb}) - 8'sd10;
  wire signed [7:0] e_n     = e_sum_s + r_n - 8'sd25;
  wire              normal_path = (e_n > 0);

  // subnormal-path shift: value = prod * 2^(e_sum-50); frac = value * 2^24
  wire signed [7:0] r_sub_w = 8'sd26 - e_sum_s;
  wire              sub_too_small = (r_sub_w >= 8'sd23);
  wire        [4:0] r_sub = (r_sub_w < 0) ? 5'd0 :
                            (r_sub_w > 22) ? 5'd22 : r_sub_w[4:0];
  wire        [4:0] r_norm = r_n[4:0];
  wire        [4:0] sh = normal_path ? r_norm : r_sub;

  // single right shifter; appended zeros preserve shifted-out bits exactly
  wire [43:0] q = {prod, 22'b0} >> sh;
  wire [10:0] mant = q[32:22];
  wire        guard  = q[21];
  wire        sticky = |q[20:0];

  // normal rounding
  wire        rnd_n   = guard & (sticky | mant[0]);
  wire [11:0] mant_r  = {1'b0, mant} + {11'd0, rnd_n};
  wire        carry_n = mant_r[11];
  wire [9:0]  frac_n  = carry_n ? mant_r[10:1] : mant_r[9:0];
  wire signed [7:0] exp_n = e_n + {7'd0, carry_n};

  // subnormal rounding
  wire        rnd_s   = guard & (sticky | mant[0]);
  wire [10:0] frac_r  = {1'b0, mant[9:0]} + {10'd0, rnd_s};
  wire        carry_s = frac_r[10];
  wire [9:0]  frac_s  = frac_r[9:0];

  // result selection
  wire both_sub = e_a_zero & e_b_zero;
  wire overflow = normal_path & (exp_n >= 8'sd31);
  wire res_inf  = ~nan_out & (inf_out | (overflow & ~zero_in & ~both_sub));
  wire res_zero = ~nan_out & ~inf_out & (zero_in | both_sub |
                  (~normal_path & (sub_too_small | ((frac_r == 11'd0)))));

  wire [4:0] exp_y = nan_out ? 5'd31 :
                     res_inf ? 5'd31 :
                     res_zero ? 5'd0 :
                     normal_path ? exp_n[4:0] : {4'd0, carry_s};
  wire [9:0] frac_y = nan_out ? 10'h200 :
                      (res_inf | res_zero) ? 10'd0 :
                      normal_path ? frac_n : frac_s;
  wire sign_y = nan_out ? 1'b0 : s_y;

  assign y = {sign_y, exp_y, frac_y};
endmodule
