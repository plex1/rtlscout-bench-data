// fp_mul_e5f10 -- binary16 (1+5+10) multiplier, subnormal-capable, RNE.
// Single 11x11 multiply + 5-stage barrel shifter (guard/sticky ride along) +
// prefix-AND rounding increment (no ripple adder on the critical path).
module fp_mul_e5f10 (input [15:0] a, input [15:0] b, output [15:0] y);

  function [3:0] msb4(input [3:0] v);
    msb4 = v[3] ? 4'd3 : v[2] ? 4'd2 : v[1] ? 4'd1 : 4'd0;
  endfunction
  function [3:0] msb8(input [7:0] v);
    msb8 = (|v[7:4]) ? (4'd4 + msb4(v[7:4])) : msb4(v[3:0]);
  endfunction

  // ---- unpack & classify ----
  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],   fb = b[9:0];

  wire eaz = (ea == 5'd0),  ebz = (eb == 5'd0);
  wire eam = (ea == 5'd31), ebm = (eb == 5'd31);
  wire faz = (fa == 10'd0), fbz = (fb == 10'd0);
  wire za  = eaz & faz,     zb  = ebz & fbz;   // zero inputs
  wire na  = eam & ~faz,    nb  = ebm & ~fbz;  // NaN inputs
  wire ia  = eam & faz,     ib  = ebm & fbz;   // inf inputs

  wire nan_in  = na | nb | (ia & zb) | (za & ib);
  wire inf_in  = ia | ib;
  wire zero_in = za | zb;
  wire s_y     = sa ^ sb;

  // ---- effective significands and biased-exponent sum ----
  wire [10:0] ma   = {~eaz, fa};
  wire [10:0] mb   = {~ebz, fb};
  wire [5:0]  esum = (eaz ? 6'd1 : {1'b0, ea}) + (ebz ? 6'd1 : {1'b0, eb});

  wire [21:0] prod = ma * mb;

  // ---- index of most significant set bit of prod ----
  wire [23:0] pr = {2'b00, prod};
  wire [4:0]  p  = |pr[23:16] ? (5'd16 + {1'b0, msb8(pr[23:16])}) :
                    |pr[15:8]  ? (5'd8  + {1'b0, msb8(pr[15:8])})  :
                                 {1'b0, msb8(pr[7:0])};

  // result exponent (biased) of a normal result = esum + p - 35
  wire [6:0] q      = {1'b0, esum} + {2'b00, p};
  wire       normal = (q >= 7'd36);
  // right shift that puts the leading one on bit 10 (normal) or aligns to the
  // subnormal grid (26-esum); in the subnormal case esum<=26 so r>=0.
  wire [5:0] r6 = normal ? ({1'b0, p} - 6'd10) : (6'd26 - esum);
  wire [4:0] r  = r6[4:0];
  wire [4:0] s  = r - 5'd1;      // shifter removes bits [r-2:0], keeps guard at W[0]

  // ---- barrel shifter (MSB stage first) ----
  wire [21:0] t16 = s[4] ? {16'd0, prod[21:16]} : prod;
  wire [19:0] t8  = s[3] ? {6'd0,  t16[21:8]}   : t16[19:0];
  wire [15:0] t4  = s[2] ? t8[19:4]             : t8[15:0];
  wire [13:0] t2  = s[1] ? t4[15:2]             : t4[13:0];
  wire [12:0] t1  = s[0] ? t2[13:1]             : t2[12:0];

  // bits shifted out by each stage, ORed together = sticky
  wire sticky = (s[4] & (|prod[15:0])) | (s[3] & (|t16[7:0])) |
                (s[2] & (|t8[3:0]))   | (s[1] & (|t4[1:0]))  | (s[0] & t2[0]);
  wire guard  = t1[0];

  // ---- round to nearest, ties to even ----
  wire [10:0] mant11    = (r == 5'd0) ? prod[10:0] : t1[12:1];
  wire        round_up  = guard & (sticky | mant11[0]);

  // mant_r = mant11 + round_up, computed as mant11 ^ (round_up & trail),
  // trail[i] = &mant11[i-1:0] via parallel prefix (4 AND levels, left shifts)
  wire [11:0] r0 = {mant11, 1'b1};
  wire [11:0] r1 = r0 & {r0[10:0], 1'b1};
  wire [11:0] r2 = r1 & {r1[9:0], 2'b11};
  wire [11:0] r4 = r2 & {r2[7:0], 4'hF};
  wire [11:0] r8 = r4 & {r4[3:0], 8'hFF};
  wire [10:0] mr = mant11 ^ ({11{round_up}} & r8[10:0]);
  wire        carry = round_up & r8[11];   // mr + carry is the 12-bit result

  // ---- exponent / special cases / pack ----
  wire [6:0] e0       = q - 7'd35;                 // pre-rounding exponent
  wire [6:0] exp_n    = carry ? (e0 + 7'd1) : e0;  // normal-result exponent
  wire       overflow = normal & ((e0 >= 7'd31) | ((e0 == 7'd30) & carry));
  wire       is_nan   = nan_in;
  wire       is_inf   = ~is_nan & (inf_in | (overflow & ~zero_in));

  wire [4:0] exp_y = (is_nan | is_inf) ? 5'd31 :
                     zero_in            ? 5'd0 :
                     normal             ? exp_n[4:0] : {4'd0, mr[10]};
  wire [9:0] frac_y = is_nan              ? 10'h200 :
                      (is_inf | zero_in)  ? 10'd0    : mr[9:0];

  assign y = {is_nan ? 1'b0 : s_y, exp_y, frac_y};
endmodule
