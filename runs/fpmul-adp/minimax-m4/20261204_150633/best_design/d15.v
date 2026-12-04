// fp_mul_e5f10 -- binary16 multiplier, optimised architecture (v15).
//
//  * subnormal inputs are pre-normalised (10-bit LZC + small left shift) so that
//    the 11x11 product always has its leading one in bit 21 or 20.
//  * the output barrel shifter and the rounding sticky bit are computed for the
//    two possible product-MSB values in parallel (their shift amounts are known
//    from the early exponent sum), and the late product MSB only selects between
//    the two already-computed results.
//  * all four {rounding-carry, product-MSB} exponent results are precomputed
//    from the (early) exponent sum, so the late signals only drive a 4:1 mux.

module fp_mul_e5f10 (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;

  wire        sa = a[15], sb = b[15];
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],  fb = b[9:0];
  wire        ea0  = ~|ea, eb0  = ~|eb;
  wire        ea31 =  &ea, eb31 =  &eb;
  wire        fa0  = ~|fa, fb0  = ~|fb;

  function [3:0] lzc10(input [9:0] f);
    begin
      if      (f[9]) lzc10 = 4'd0;
      else if (f[8]) lzc10 = 4'd1;
      else if (f[7]) lzc10 = 4'd2;
      else if (f[6]) lzc10 = 4'd3;
      else if (f[5]) lzc10 = 4'd4;
      else if (f[4]) lzc10 = 4'd5;
      else if (f[3]) lzc10 = 4'd6;
      else if (f[2]) lzc10 = 4'd7;
      else if (f[1]) lzc10 = 4'd8;
      else           lzc10 = 4'd9;
    end
  endfunction

  wire [3:0] lza = lzc10(fa);
  wire [3:0] lzb = lzc10(fb);

  // ------------------------------------------- subnormal input normalising
  wire [10:0] a0 = {fa, 1'b0};
  wire [10:0] a1 = lza[0] ? {a0[9:0], 1'b0} : a0;
  wire [10:0] a2 = lza[1] ? {a1[8:0], 2'b0} : a1;
  wire [10:0] a3 = lza[2] ? {a2[6:0], 4'b0} : a2;
  wire [10:0] a4 = lza[3] ? {a3[2:0], 8'b0} : a3;
  wire [10:0] ma = ea0 ? a4 : {1'b1, fa};

  wire [10:0] b0 = {fb, 1'b0};
  wire [10:0] b1 = lzb[0] ? {b0[9:0], 1'b0} : b0;
  wire [10:0] b2 = lzb[1] ? {b1[8:0], 2'b0} : b1;
  wire [10:0] b3 = lzb[2] ? {b2[6:0], 4'b0} : b2;
  wire [10:0] b4 = lzb[3] ? {b3[2:0], 8'b0} : b3;
  wire [10:0] mb = eb0 ? b4 : {1'b1, fb};

  // ------------------------------------------------------------- exponents
  wire signed [6:0] ean  = ea0 ? -$signed({3'b000, lza}) : $signed({2'b00, ea});
  wire signed [6:0] ebn  = eb0 ? -$signed({3'b000, lzb}) : $signed({2'b00, eb});
  wire signed [6:0] esum = ean + ebn;            // [-18, 60]
  wire signed [6:0] ebr  = esum - 7'sd15;        // [-33, 45]

  // --------------------------------------------------------------- product
  wire [21:0] P  = ma * mb;
  wire        nz = P[21];

  // ------------------------------------- shift amounts for the output shifter
  wire        t_le0  = (ebr >= 7'sd1);
  wire        t_ge13 = (ebr <= -7'sd12);
  wire        clamp  = t_le0 | t_ge13;
  wire [3:0]  c0     = t_le0 ? 4'd0 : t_ge13 ? 4'd12 : (4'd1 - ebr[3:0]);
  wire [3:0]  c1     = clamp ? (c0 + 4'd1) : c0;   // shift amount when nz=1

  // ------------------------------------------------- two parallel shifters
  wire [21:0] q0a = c0[0] ? {1'b0, P[21:1]}  : P;
  wire [21:0] q0b = c0[1] ? {2'b0, q0a[21:2]} : q0a;
  wire [21:0] q0c = c0[2] ? {4'b0, q0b[21:4]} : q0b;
  wire [21:0] q0d = c0[3] ? {8'b0, q0c[21:8]} : q0c;

  wire [21:0] q1a = c1[0] ? {1'b0, P[21:1]}  : P;
  wire [21:0] q1b = c1[1] ? {2'b0, q1a[21:2]} : q1a;
  wire [21:0] q1c = c1[2] ? {4'b0, q1b[21:4]} : q1b;
  wire [21:0] q1d = c1[3] ? {8'b0, q1c[21:8]} : q1c;

  // ------------------------------------------------- two parallel stickies
  wire [11:0] mk0, mk1;
  genvar gi;
  generate
    for (gi = 0; gi < 12; gi = gi + 1) begin : g_mk
      assign mk0[gi] = (c0 >= (gi + 1));
      assign mk1[gi] = (c1 >= (gi + 1));
    end
  endgenerate
  wire stk0 = (|P[8:0]) | (|(P[20:9] & mk0));
  wire stk1 = (|P[8:0]) | (|(P[20:9] & mk1));

  // -------------------------------------------- select on the product MSB
  wire [9:0] frac   = nz ? q1d[19:10] : q0d[19:10];
  wire       guard  = nz ? q1d[9]     : q0d[9];
  wire       sticky = nz ? stk1       : stk0;
  wire       rup    = guard & (sticky | frac[0]);

  wire [9:0]  pc;                        // pc[i] = &frac[i-1:0]
  assign pc[0] = 1'b1;
  assign pc[1] = frac[0];
  assign pc[2] = &frac[1:0];
  assign pc[3] = &frac[2:0];
  assign pc[4] = &frac[3:0];
  assign pc[5] = &frac[4:0];
  assign pc[6] = &frac[5:0];
  assign pc[7] = &frac[6:0];
  assign pc[8] = &frac[7:0];
  assign pc[9] = &frac[8:0];
  wire [9:0]  frac_inc = frac ^ pc;
  wire [9:0]  frac_r   = rup ? frac_inc : frac;
  wire        carry    = guard & (&frac);

  // ------------------------------------------------------------- exponent
  wire ge30 = (ebr >= 7'sd30);
  wire ge31 = (ebr >= 7'sd31);
  wire le0  = (ebr <= 7'sd0);
  wire lt0  = (ebr <  7'sd0);

  wire [4:0] eA0 = ge31 ? 5'h1f : le0 ? 5'd1 : (ebr[4:0] + 5'd1);
  wire [4:0] eB0 = ge31 ? 5'h1f : le0 ? 5'd0 : ebr[4:0];
  wire [4:0] eA1 = ge30 ? 5'h1f : lt0 ? 5'd1 : (ebr[4:0] + 5'd2);
  wire [4:0] eB1 = ge30 ? 5'h1f : lt0 ? 5'd0 : (ebr[4:0] + 5'd1);

  // --------------------------------------------------------- special cases
  wire zero_in = (ea0 & fa0) | (eb0 & fb0);
  wire spec    = ea31 | eb31;
  wire is_nan  = ea31 ? (~fa0 | (eb0 & fb0)) : (eb31 & (~fb0 | (ea0 & fa0)));
  wire ovf     = ge31 | (nz & ge30);
  wire kill    = spec | ovf | zero_in;

  wire [4:0] eA0s = spec ? 5'h1f : zero_in ? 5'd0 : eA0;
  wire [4:0] eB0s = spec ? 5'h1f : zero_in ? 5'd0 : eB0;
  wire [4:0] eA1s = spec ? 5'h1f : zero_in ? 5'd0 : eA1;
  wire [4:0] eB1s = spec ? 5'h1f : zero_in ? 5'd0 : eB1;

  wire [4:0] exp_y  = carry ? (nz ? eA1s : eA0s) : (nz ? eB1s : eB0s);
  wire [9:0] frac_y = {is_nan | (frac_r[9] & ~kill), frac_r[8:0] & {9{~kill}}};
  wire       sign_y = ~is_nan & (sa ^ sb);

  assign y = {sign_y, exp_y, frac_y};
endmodule
