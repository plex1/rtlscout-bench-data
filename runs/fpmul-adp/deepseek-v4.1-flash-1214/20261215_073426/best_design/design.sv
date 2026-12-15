// fp_mul_e5f10 -- IEEE binary16 multiplier with subnormal support.
// Strategy: pre-normalise both 11-bit significands (small LZC + small left shifter),
// so the 11x11 product always has its leading one at bit 21 or 20.  The final
// rounding right-shift amount is then derived from the (early) exponents plus a
// single product bit, and a single 4-stage right shifter with jammed sticky
// produces the rounded significand.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  // ---------------- unpack ----------------
  wire       s_a = a[15], s_b = b[15];
  wire [4:0] e_a = a[14:10], e_b = b[14:10];
  wire [9:0] f_a = a[9:0],  f_b = b[9:0];

  wire ea_z = (e_a == 5'd0),  eb_z = (e_b == 5'd0);
  wire ea_o = (e_a == 5'd31), eb_o = (e_b == 5'd31);
  wire fa_z = (f_a == 10'd0), fb_z = (f_b == 10'd0);

  wire zero_a = ea_z & fa_z;
  wire zero_b = eb_z & fb_z;
  wire nan_a  = ea_o & ~fa_z;
  wire nan_b  = eb_o & ~fb_z;
  wire inf_a  = ea_o & fa_z;
  wire inf_b  = eb_o & fb_z;

  wire nan_in  = nan_a | nan_b | (inf_a & zero_b) | (zero_a & inf_b);
  wire inf_in  = inf_a | inf_b;
  wire zero_in = zero_a | zero_b;

  // ---------------- significands ----------------
  wire [10:0] M_a = {~ea_z, f_a};
  wire [10:0] M_b = {~eb_z, f_b};

  // leading-zero count of an 11-bit value, 0..10 (v==0 -> 10, harmless)
  function [3:0] lzc11;
    input [10:0] v;
    reg [15:0] w;
    reg [7:0]  p;
    reg [3:0]  q;
    reg [1:0]  r;
    reg [3:0]  lz;
    begin
      w     = {5'b0, v};
      lz[3] = (w[15:8] == 8'b0);
      p     = lz[3] ? w[7:0] : w[15:8];
      lz[2] = (p[7:4] == 4'b0);
      q     = lz[2] ? p[3:0] : p[7:4];
      lz[1] = (q[3:2] == 2'b0);
      r     = lz[1] ? q[1:0] : q[3:2];
      lz[0] = ~r[1];
      lzc11 = lz - 4'd5;
    end
  endfunction

  wire [3:0]  la = lzc11(M_a);
  wire [3:0]  lb = lzc11(M_b);
  wire [10:0] A  = M_a << la;   // A[10] = 1 unless M_a == 0
  wire [10:0] B  = M_b << lb;

  // ---------------- product ----------------
  wire [21:0] P     = A * B;          // in [2^20, 2^22)
  wire        delta = ~P[21];         // leading one at bit 20 when delta=1

  // ---------------- exponent ----------------
  wire [4:0] ea_eff = ea_z ? 5'd1 : e_a;
  wire [4:0] eb_eff = eb_z ? 5'd1 : e_b;
  wire [5:0] ESUM   = {1'b0, ea_eff} + {1'b0, eb_eff};
  wire [4:0] LSUM   = {1'b0, la} + {1'b0, lb};
  wire signed [6:0] S = $signed({1'b0, ESUM}) - $signed({2'b0, LSUM});

  wire signed [6:0] E0 = S - 7'sd14 - {6'b0, delta};   // exponent if normal
  wire              normal = (E0 > 7'sd0);

  wire signed [6:0] r_sub  = 7'sd26 - S;               // subnormal right shift
  wire signed [6:0] r_norm = 7'sd11 - {6'b0, delta};   // normal right shift (10 or 11)
  wire signed [6:0] r_raw  = normal ? r_norm : r_sub;
  wire        [4:0] r      = (r_raw > 7'sd23) ? 5'd23 : r_raw[4:0];  // 10..23
  wire        [3:0] k      = r[3:0] - 4'd8;                          // 2..15

  // ---------------- right shift with jammed sticky ----------------
  reg [13:0] v;
  reg        guard, sticky;
  always @* begin
    v      = P[21:8];
    sticky = |P[7:0];
    guard  = 1'b0;
    if (k[0]) begin sticky = sticky | guard;             guard = v[0]; v = v >> 1; end
    if (k[1]) begin sticky = sticky | guard | v[0];      guard = v[1]; v = v >> 2; end
    if (k[2]) begin sticky = sticky | guard | (|v[2:0]); guard = v[3]; v = v >> 4; end
    if (k[3]) begin sticky = sticky | guard | (|v[6:0]); guard = v[7]; v = v >> 8; end
  end

  wire [10:0] I        = v[10:0];
  wire        round_up = guard & (sticky | I[0]);
  wire [11:0] M        = {1'b0, I} + {11'd0, round_up};

  // ---------------- pack ----------------
  wire signed [6:0] E_fin = E0 + {6'b0, M[11]};
  wire [4:0] E_field = normal ? E_fin[4:0] : {4'b0, M[10]};
  wire       overflow = normal & (E_fin > 7'sd30);

  wire is_nan = nan_in;
  wire is_inf = ~nan_in & (inf_in | (~zero_in & overflow));

  wire [4:0] exp_y  = (is_nan | is_inf) ? 5'd31 : zero_in ? 5'd0 : E_field;
  wire [9:0] frac_y = is_nan ? 10'h200 : (is_inf | zero_in) ? 10'd0 : M[9:0];
  wire       sign_y = is_nan ? 1'b0 : (s_a ^ s_b);

  assign y = {sign_y, exp_y, frac_y};
endmodule
