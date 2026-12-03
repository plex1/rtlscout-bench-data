// fp_mul_e5f10 -- binary16 multiplier. v6: v5 with dedicated {data,guard,sticky}
// extraction muxes (no generic shifters); the two sub paths collapse into a
// single mux tree; single 11-bit increment with exact carry prediction.
module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---- unpack & classify ----
  wire       s_y  = a[15] ^ b[15];
  wire [4:0] e_a = a[14:10];
  wire [4:0] e_b = b[14:10];
  wire [9:0] f_a = a[9:0];
  wire [9:0] f_b = b[9:0];

  wire e_a_zero = ~|e_a;
  wire e_b_zero = ~|e_b;
  wire e_a_ones = &e_a;
  wire e_b_ones = &e_b;

  wire zero_a = e_a_zero & ~|f_a;
  wire zero_b = e_b_zero & ~|f_b;
  wire nan_a  = e_a_ones & |f_a;
  wire nan_b  = e_b_ones & |f_b;
  wire inf_a  = e_a_ones & ~|f_a;
  wire inf_b  = e_b_ones & ~|f_b;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  // ---- effective significands / exponent ----
  wire [10:0] m_a = {~e_a_zero, f_a};
  wire [10:0] m_b = {~e_b_zero, f_b};
  wire [4:0] ea_eff = e_a_zero ? 5'd1 : e_a;
  wire [4:0] eb_eff = e_b_zero ? 5'd1 : e_b;
  wire [5:0] E = {1'b0, ea_eff} + {1'b0, eb_eff};   // 2..62

  // ---- product & leading-zero count ----
  wire [21:0] prod = m_a * m_b;

  function [4:0] lzc22;
    input [21:0] p;
    integer i;
    begin
      lzc22 = 5'd0;
      for (i = 0; i < 22; i = i + 1)
        if (p[i]) lzc22 = 5'd21 - i[4:0];
    end
  endfunction
  wire [4:0] lz = lzc22(prod);
  wire [6:0] B  = {1'b0, E} - {2'd0, lz};            // value exponent (7-bit, signed)

  // ---- subnormal-grid extraction (right shift s_s = 25-E, guard kept) ----
  wire [6:0] ss_raw = 7'd25 - {1'b0, E};
  wire       ss_big = ss_raw[6];                     // >= 64 -> everything lost
  wire [4:0] s_s = ss_big ? 5'd0 : ss_raw[4:0];      // 0..23 (0 used when nothing survives)

  // dedicated muxes: bit k of shifted data = OR over j of (sel==j & p[j+k])
  function ds_bit;   // data bit k (k=0..10) of prod >> s
    input [21:0] p;
    input [4:0]  k;
    input [4:0]  s;
    begin
      ds_bit =
        (s==5'd0  & p[k])      | (s==5'd1  & (k<=9 ? p[k+1] : 1'b0)) |
        (s==5'd2  & (k<=8 ? p[k+2] : 1'b0)) | (s==5'd3  & (k<=8 ? p[k+3] : 1'b0)) |
        (s==5'd4  & (k<=7 ? p[k+4] : 1'b0)) | (s==5'd5  & (k<=7 ? p[k+5] : 1'b0)) |
        (s==5'd6  & (k<=6 ? p[k+6] : 1'b0)) | (s==5'd7  & (k<=6 ? p[k+7] : 1'b0)) |
        (s==5'd8  & (k<=5 ? p[k+8] : 1'b0)) | (s==5'd9  & (k<=5 ? p[k+9] : 1'b0)) |
        (s==5'd10 & (k<=4 ? p[k+10]: 1'b0)) | (s==5'd11 & (k<=4 ? p[k+11]: 1'b0)) |
        (s==5'd12 & (k<=3 ? p[k+12]: 1'b0)) | (s==5'd13 & (k<=3 ? p[k+13]: 1'b0)) |
        (s==5'd14 & (k<=2 ? p[k+14]: 1'b0)) | (s==5'd15 & (k<=2 ? p[k+15]: 1'b0)) |
        (s==5'd16 & (k<=1 ? p[k+16]: 1'b0)) | (s==5'd17 & (k<=1 ? p[k+17]: 1'b0)) |
        (s==5'd18 & (k<=0 ? p[k+18]: 1'b0)) | (s==5'd19 & (k<=0 ? p[k+19]: 1'b0)) |
        (s==5'd20 & (k<=0 ? p[k+20]: 1'b0)) | (s==5'd21 & (k<=0 ? p[k+21]: 1'b0));
    end
  endfunction

  function gs_bit;   // guard bit of prod >> s
    input [21:0] p;
    input [4:0]  s;
    begin
      gs_bit =
        (s==5'd0  & p[0])  | (s==5'd1  & p[1])  | (s==5'd2  & p[2])  | (s==5'd3  & p[3])  |
        (s==5'd4  & p[4])  | (s==5'd5  & p[5])  | (s==5'd6  & p[6])  | (s==5'd7  & p[7])  |
        (s==5'd8  & p[8])  | (s==5'd9  & p[9])  | (s==5'd10 & p[10]) | (s==5'd11 & p[11]) |
        (s==5'd12 & p[12]) | (s==5'd13 & p[13]) | (s==5'd14 & p[14]) | (s==5'd15 & p[15]) |
        (s==5'd16 & p[16]) | (s==5'd17 & p[17]) | (s==5'd18 & p[18]) | (s==5'd19 & p[19]) |
        (s==5'd20 & p[20]) | (s==5'd21 & p[21]);
    end
  endfunction

  // sticky: any bit strictly below the guard
  function st_or;   // OR of p[0..s-1] for s < 21 (bit selection by s)
    input [21:0] p;
    input [4:0]  s;
    begin
      st_or =
        (s==5'd0  ? 1'b0 : s==5'd1  ? 1'b0 : s==5'd2  ? p[0] :
         s==5'd3  ? |p[1:0] : s==5'd4  ? |p[2:0] : s==5'd5  ? |p[3:0] :
         s==5'd6  ? |p[4:0] : s==5'd7  ? |p[5:0] : s==5'd8  ? |p[6:0] :
         s==5'd9  ? |p[7:0] : s==5'd10 ? |p[8:0] : s==5'd11 ? |p[9:0] :
         s==5'd12 ? |p[10:0]: s==5'd13 ? |p[11:0]: s==5'd14 ? |p[12:0]:
         s==5'd15 ? |p[13:0]: s==5'd16 ? |p[14:0]: s==5'd17 ? |p[15:0]:
         s==5'd18 ? |p[16:0]: s==5'd19 ? |p[17:0]: s==5'd20 ? |p[18:0]:
         s==5'd21 ? |p[19:0]: |p[20:0]);
    end
  endfunction

  wire [12:0] rv_s = {st_or(prod, s_s), gs_bit(prod, s_s), ds_bit(prod, 5'd10, s_s), ds_bit(prod, 5'd9, s_s),
                      ds_bit(prod, 5'd8, s_s), ds_bit(prod, 5'd7, s_s), ds_bit(prod, 5'd6, s_s),
                      ds_bit(prod, 5'd5, s_s), ds_bit(prod, 5'd4, s_s), ds_bit(prod, 5'd3, s_s),
                      ds_bit(prod, 5'd2, s_s), ds_bit(prod, 5'd1, s_s), ds_bit(prod, 5'd0, s_s)};

  // ---- normal alignment: s_n = 11 - lz ----
  wire [3:0] s_n = 4'd11 - lz[3:0];                  // 0..11
  wire [12:0] rv_n = {st_or(prod, {1'b0, s_n}), gs_bit(prod, {1'b0, s_n}), ds_bit(prod, 5'd10, {1'b0, s_n}),
                      ds_bit(prod, 5'd9, {1'b0, s_n}), ds_bit(prod, 5'd8, {1'b0, s_n}),
                      ds_bit(prod, 5'd7, {1'b0, s_n}), ds_bit(prod, 5'd6, {1'b0, s_n}),
                      ds_bit(prod, 5'd5, {1'b0, s_n}), ds_bit(prod, 5'd4, {1'b0, s_n}),
                      ds_bit(prod, 5'd3, {1'b0, s_n}), ds_bit(prod, 5'd2, {1'b0, s_n}),
                      ds_bit(prod, 5'd1, {1'b0, s_n}), ds_bit(prod, 5'd0, {1'b0, s_n})};

  // ---- select & round ----
  wire [7:0] Bm15 = {B[6], B} - 8'd15;
  wire rsel = Bm15[7] | zero_in;                     // subnormal-grid extraction when B <= 14
  wire [12:0] rv = rsel ? rv_s : rv_n;

  wire [10:0] trunc = rv[10:0];
  wire round_up = rv[11] & (rv[12] | trunc[0]);
  wire [11:0] rsum = {1'b0, trunc} + {11'd0, round_up};
  wire [9:0]  frac = rsum[9:0];
  wire carry = round_up & &trunc[9:0] & (trunc[10] | rsel);

  // ---- exponent / flags ----
  wire [7:0] Bm14 = {B[6], B} - 8'd14;
  wire [4:0] e0 = Bm14[4:0];
  wire [4:0] exp_norm = carry ? (e0 + 5'd1) : e0;
  wire [7:0] Bm45 = {B[6], B} - 8'd45;
  wire b_ge45 = ~Bm45[7];
  wire b_eq44 = (B == 7'd44);
  wire overflow = b_ge45 | (b_eq44 & carry);

  wire is_nan = nan_in;
  wire is_inf = ~is_nan & (inf_in | (overflow & ~zero_in));
  wire is_sub = ~is_nan & ~is_inf & rsel;

  wire [4:0] ey = (is_nan | is_inf) ? 5'd31 : is_sub ? {4'd0, carry} : exp_norm;
  wire [9:0] fy = is_nan ? 10'h200 : is_inf ? 10'd0 : frac;

  assign y = {is_nan ? 1'b0 : s_y, ey, fy};
endmodule
