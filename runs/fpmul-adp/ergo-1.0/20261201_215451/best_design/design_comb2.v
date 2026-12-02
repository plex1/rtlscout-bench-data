// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// Architecture: staged-shifter normalization of each operand, 11x11 multiply,
// 10-bit increment rounding, subnormal shift derived from the product base
// exponent (shared with the normal path).

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  localparam MAX_E        = 31;
  localparam MAX_FINITE_E = 30;
  localparam PROD_W       = 22;

  // 1. unpack
  wire       s_a = a[15];
  wire       s_b = b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

  // 2. classify
  wire e_a_zero = (e_a == 5'd0);
  wire e_b_zero = (e_b == 5'd0);
  wire e_a_ones = (e_a == MAX_E);
  wire e_b_ones = (e_b == MAX_E);
  wire zero_a   = e_a_zero & (f_a == 10'd0);
  wire zero_b   = e_b_zero & (f_b == 10'd0);
  wire nan_a    = e_a_ones & (f_a != 10'd0);
  wire nan_b    = e_b_ones & (f_b != 10'd0);
  wire inf_a    = e_a_ones & (f_a == 10'd0);
  wire inf_b    = e_b_ones & (f_b == 10'd0);

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;
  wire s_y     = s_a ^ s_b;

  // 3. normalize subnormal operands with a staged shifter.  For a normal the
  //    biased exponent field is e; for a subnormal it is -lz (lz = leading zeros
  //    of the 10-bit fraction), so the effective unbiased exponent is field-15.
  wire        sa8 = ~|f_a[9:2];
  wire [9:0]  fa1 = sa8 ? {f_a[1:0], 8'b0} : f_a;
  wire [3:0]  la1 = sa8 ? 4'd8 : 4'd0;
  wire        sa4 = ~|fa1[9:6];
  wire [9:0]  fa2 = sa4 ? {fa1[5:0], 4'b0} : fa1;
  wire [3:0]  la2 = la1 + (sa4 ? 4'd4 : 4'd0);
  wire        sa2 = ~|fa2[9:8];
  wire [9:0]  fa3 = sa2 ? {fa2[7:0], 2'b0} : fa2;
  wire [3:0]  la3 = la2 + (sa2 ? 4'd2 : 4'd0);
  wire        sa1 = ~fa3[9];
  wire [9:0]  fa4 = sa1 ? {fa3[8:0], 1'b0} : fa3;
  wire [3:0]  lz_a = la3 + (sa1 ? 4'd1 : 4'd0);

  wire        sb8 = ~|f_b[9:2];
  wire [9:0]  fb1 = sb8 ? {f_b[1:0], 8'b0} : f_b;
  wire [3:0]  lb1 = sb8 ? 4'd8 : 4'd0;
  wire        sb4 = ~|fb1[9:6];
  wire [9:0]  fb2 = sb4 ? {fb1[5:0], 4'b0} : fb1;
  wire [3:0]  lb2 = lb1 + (sb4 ? 4'd4 : 4'd0);
  wire        sb2 = ~|fb2[9:8];
  wire [9:0]  fb3 = sb2 ? {fb2[7:0], 2'b0} : fb2;
  wire [3:0]  lb3 = lb2 + (sb2 ? 4'd2 : 4'd0);
  wire        sb1 = ~fb3[9];
  wire [9:0]  fb4 = sb1 ? {fb3[8:0], 1'b0} : fb3;
  wire [3:0]  lz_b = lb3 + (sb1 ? 4'd1 : 4'd0);

  wire [10:0] m_a = e_a_zero ? {fa4, 1'b0} : {1'b1, f_a};
  wire [10:0] m_b = e_b_zero ? {fb4, 1'b0} : {1'b1, f_b};

  wire signed [5:0] ef_a = e_a_zero ? -$signed({2'b00, lz_a}) : $signed({1'b0, e_a});
  wire signed [5:0] ef_b = e_b_zero ? -$signed({2'b00, lz_b}) : $signed({1'b0, e_b});
  wire signed [6:0] exp_sum = ef_a + ef_b;

  // 4. significand product: leading one at bit 21 or 20 for nonzero operands
  wire [PROD_W-1:0] prod = m_a * m_b;
  wire prod_hi = prod[21];

  // 5. normal result: align, round to nearest even with a 10-bit incrementer
  wire [10:0] mant_pre = prod_hi ? prod[21:11] : prod[20:10];
  wire        guard    = prod_hi ? prod[10]    : prod[9];
  wire        sticky   = prod_hi ? (|prod[9:0]) : (|prod[8:0]);
  wire        round_up = guard & (sticky | mant_pre[0]);

  wire [9:0] frac_norm = mant_pre[9:0] + {9'd0, round_up};
  wire       carry     = round_up & (&mant_pre[9:0]);

  // 6. exponent of a normal result (biased field, signed)
  wire signed [7:0] base   = {exp_sum[6], exp_sum} - 8'sd15 + (prod_hi ? 8'sd1 : 8'sd0);
  wire signed [8:0] e_norm = {base[7], base} + $signed({8'd0, carry});
  wire underflow = (e_norm <= 9'sd0);    // subnormal (or zero) result
  wire overflow  = (e_norm >  9'sd30);   // past the largest finite number
  wire [4:0] exp_norm = e_norm[4:0];

  // 7. subnormal result: shift the raw product onto the 2^-24 grid, round once.
  //    total_shift = 11 + (1-base) when the product's leading bit is at 21,
  //    one less when it is at bit 20.
  wire [PROD_W-1:0] below;
  genvar k;
  generate
    for (k = 0; k < PROD_W; k = k + 1) begin : g_below
      assign below[k] = |prod[k:0];
    end
  endgenerate

  function bit_at;   // v[idx], 0 outside the vector
    input [PROD_W-1:0] v;
    input integer      idx;
    begin
      bit_at = (idx >= 0 && idx < PROD_W) ? v[idx] : 1'b0;
    end
  endfunction

  integer           total_shift;
  reg [PROD_W-1:0]  sub_shifted;
  always @* begin
    total_shift = (prod_hi ? 12 : 11) + 8'sd1 - base;
    sub_shifted = (total_shift >= 0 && total_shift < PROD_W) ? (prod >> total_shift) : {PROD_W{1'b0}};
  end
  wire [9:0] frac_trunc = sub_shifted[9:0];
  wire       guard_s    = bit_at(prod,  total_shift - 1);
  wire       sticky_s   = bit_at(below, total_shift - 2);
  wire       round_s    = guard_s & (sticky_s | frac_trunc[0]);
  wire [9:0] frac_sub   = frac_trunc + {9'd0, round_s};
  wire       carry_s    = round_s & (&frac_trunc);
  wire [4:0] exp_sub    = {4'd0, carry_s};

  // 8. pack
  wire is_nan      = nan_in;
  wire is_inf      = ~is_nan & (inf_in | (overflow & ~zero_in));
  wire is_sub      = ~is_nan & ~is_inf & underflow;
  wire sub_is_zero = is_sub & (exp_sub == 5'd0) & (frac_sub == 10'd0);
  wire is_zero     = ~is_nan & ~is_inf & (zero_in | sub_is_zero);

  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'd31 : is_zero ? 5'd0 : is_sub ? exp_sub : exp_norm;
  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | is_zero) ? 10'd0 : is_sub ? frac_sub : frac_norm;
  wire       sign_y = is_nan ? 1'b0 : s_y;

  assign y = {sign_y, exp_y, frac_y};
endmodule