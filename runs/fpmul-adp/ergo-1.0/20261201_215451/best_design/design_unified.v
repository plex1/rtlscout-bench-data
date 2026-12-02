// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// Architecture: normalize each operand, multiply, then a single unified
// funnel shift aligns both normal and subnormal results; guard/sticky are
// extracted from the same shift, followed by one 10-bit rounding incrementer.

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

  // 3. normalize operands: leading one at bit 10.  For a subnormal the biased
  //    exponent field is -lz (lz = leading zeros of the 10-bit fraction).
  function [3:0] lz10;
    input [9:0] v;
    integer j;
    begin
      lz10 = 4'd0;
      for (j = 0; j < 10; j = j + 1)
        if (v[j]) lz10 = 4'd9 - j[3:0];
    end
  endfunction

  wire [3:0] lz_a = lz10(f_a);
  wire [3:0] lz_b = lz10(f_b);

  wire [10:0] m_a = e_a_zero ? ({f_a, 1'b0} << lz_a) : {1'b1, f_a};
  wire [10:0] m_b = e_b_zero ? ({f_b, 1'b0} << lz_b) : {1'b1, f_b};

  wire signed [5:0] ef_a = e_a_zero ? -$signed({2'b00, lz_a}) : $signed({1'b0, e_a});
  wire signed [5:0] ef_b = e_b_zero ? -$signed({2'b00, lz_b}) : $signed({1'b0, e_b});
  wire signed [6:0] exp_sum = ef_a + ef_b;

  // 4. significand product: leading one at bit 21 or 20 for nonzero operands
  wire [PROD_W-1:0] prod = m_a * m_b;
  wire prod_hi = prod[21];

  // 5. unified alignment.  base is the biased exponent of the product's
  //    leading bit; sh is the right shift that puts the result fraction on the
  //    10-bit output grid (normal: 10/11; subnormal: larger, until zero).
  wire signed [7:0] base = {exp_sum[6], exp_sum} - 8'sd15 + (prod_hi ? 8'sd1 : 8'sd0);
  wire              underflow = (base <= 8'sd0);
  wire        [5:0] extra = underflow ? (6'd1 - base[5:0]) : 6'd0;
  wire        [5:0] sh    = (prod_hi ? 6'd11 : 6'd10) + extra;

  wire [PROD_W:0] shifted_full = {prod, 1'b0} >> sh;   // [11:1] = P>>sh, [0] = guard
  wire [10:0]     shifted      = shifted_full[11:1];
  wire            guard        = shifted_full[0];

  // sticky = OR of product bits below the guard position
  wire [PROD_W-1:0] below;
  genvar k;
  generate
    for (k = 0; k < PROD_W; k = k + 1) begin : g_below
      assign below[k] = |prod[k:0];
    end
  endgenerate
  wire sticky = (sh >= 6'd2 && sh <= 6'd23) ? below[sh - 6'd2] : 1'b0;

  // 6. round to nearest, ties to even; 10-bit incrementer
  wire [9:0] frac_pre   = shifted[9:0];
  wire       round_up   = guard & (sticky | frac_pre[0]);
  wire [9:0] frac_round = frac_pre + {9'd0, round_up};
  wire       carry      = round_up & (&frac_pre);

  // 7. exponent: normal results use base+carry; subnormal results use carry
  //    (rounding a subnormal can carry into the smallest normal exponent).
  wire signed [8:0] e_norm = {base[7], base} + $signed({8'd0, carry});
  wire       overflow = ~underflow & (e_norm > 9'sd30);
  wire [4:0] exp_norm = underflow ? {4'd0, carry} : e_norm[4:0];

  // 8. pack
  wire is_nan      = nan_in;
  wire is_inf      = ~is_nan & (inf_in | (overflow & ~zero_in));
  wire is_sub      = ~is_nan & ~is_inf & underflow;
  wire sub_is_zero = is_sub & (exp_norm == 5'd0) & (frac_round == 10'd0);
  wire is_zero     = ~is_nan & ~is_inf & (zero_in | sub_is_zero);

  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'd31 : is_zero ? 5'd0 : is_sub ? exp_norm : e_norm[4:0];
  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | is_zero) ? 10'd0 : frac_round;
  wire       sign_y = is_nan ? 1'b0 : s_y;

  assign y = {sign_y, exp_y, frac_y};
endmodule