// fp_mul_e5f10 -- binary16 multiplier. v5:
//  - subnormal extraction barrel is controlled by E = ea_eff+eb_eff (ready before
//    the multiplier), guard retained at w[0], sticky folded (plain OR)
//  - normal-path barrel controlled by lz with guard/sticky tracking
//  - one shared rounder (11-bit trunc + guard + sticky), carry computed exactly
//    without waiting for the adder (carry = round_up & trunc==0x7FF)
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
  wire [6:0] B  = {1'b0, E} - {2'd0, lz};            // value exponent

  // ---- normal barrel: shift prod right by (11-lz), guard = top lost bit ----
  function [12:0] bshift_n;                          // {sticky, guard, data}
    input [21:0] p;
    input [3:0]  s;
    reg [21:0] w;
    reg g, st, started;
    begin
      w = p; g = 1'b0; st = 1'b0; started = 1'b0;
      if (s[3]) begin
        st = |w[6:0]; g = w[7]; started = 1'b1;
        w = {8'b0, w[21:8]};
      end
      if (s[2]) begin
        if (started) st = st | g | |w[2:0];
        else st = |w[2:0];
        g = w[3]; started = 1'b1;
        w = {4'b0, w[21:4]};
      end
      if (s[1]) begin
        if (started) st = st | g | w[0];
        else st = w[0];
        g = w[1]; started = 1'b1;
        w = {2'b0, w[21:2]};
      end
      if (s[0]) begin
        if (started) st = st | g;
        g = w[0]; started = 1'b1;
        w = {1'b0, w[21:1]};
      end
      bshift_n = {st, g, w[10:0]};
    end
  endfunction

  // ---- subnormal barrel: shift prod right by (25-E), guard retained at w[0] ----
  function [12:0] bshift_s;                          // {sticky, guard, data}
    input [21:0] p;
    input [4:0]  s;
    reg [21:0] w;
    reg st;
    begin
      w = p; st = 1'b0;
      if (s[4]) begin st = st | |w[15:0]; w = {16'b0, w[21:16]}; end
      if (s[3]) begin st = st | |w[7:0];  w = {8'b0,  w[21:8]};  end
      if (s[2]) begin st = st | |w[3:0];  w = {4'b0,  w[21:4]};  end
      if (s[1]) begin st = st | |w[1:0];  w = {2'b0,  w[21:2]};  end
      if (s[0]) begin st = st | w[0];     w = {1'b0,  w[21:1]};  end
      bshift_s = {st, w[0], w[11:1]};               // w[0]=guard, w[11:1]=data
    end
  endfunction

  wire [3:0] s_n = 4'd11 - lz[3:0];                  // normal shift (0..11 when used)
  wire [6:0] ss_raw = 7'd25 - {1'b0, E};
  wire [4:0] s_s = ss_raw[6] ? 5'd0 : ss_raw[4:0];   // subnormal shift (0..23)

  wire [12:0] rv_n = bshift_n(prod, s_n);
  wire [12:0] rv_s = bshift_s(prod, s_s);

  // ---- shared rounder ----
  wire [7:0] Bm15 = {B[6], B} - 8'd15;
  wire b_le14 = Bm15[7];                             // B <= 14
  wire rsel   = b_le14 | zero_in;                    // use subnormal-grid extraction
  wire [12:0] rv = rsel ? rv_s : rv_n;
  wire [10:0] trunc = rv[10:0];
  wire round_up = rv[11] & (rv[12] | trunc[0]);
  wire [11:0] rsum = {1'b0, trunc} + {11'd0, round_up};
  wire [9:0]  frac = rsum[9:0];
  wire carry = round_up & (&trunc[9:0]) & (trunc[10] | rsel);  // 2047 (norm) / 1023 (sub) rollover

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
