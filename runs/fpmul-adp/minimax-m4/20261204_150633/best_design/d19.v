// fp_mul_e5f10 -- binary16 multiplier, optimised architecture (v19).
//
//  * subnormal inputs are pre-normalised so that the 11x11 product always has
//    its leading one in bit 21 or 20.  The normaliser is a 3-way carry-select:
//    two small shifters (2-stage and 3-stage) run in parallel and the very early
//    "upper 6 bits all zero" test selects between them, so only one mux level
//    follows the longest shifter.
//  * one output barrel shifter handles both the 1-bit product normalisation and
//    the right shift needed for a subnormal (underflowing) result.
//  * the rounding sticky bit is |P[amt+8:0]; it is formed with a thermometer
//    mask on the raw product so that it is evaluated in parallel with the
//    barrel shifter instead of after it.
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

  // --------------------------------------- leading zeros of subnormal inputs
  function [2:0] lzc8(input [7:0] f);
    begin
      if      (f[7]) lzc8 = 3'd0;
      else if (f[6]) lzc8 = 3'd1;
      else if (f[5]) lzc8 = 3'd2;
      else if (f[4]) lzc8 = 3'd3;
      else if (f[3]) lzc8 = 3'd4;
      else if (f[2]) lzc8 = 3'd5;
      else if (f[1]) lzc8 = 3'd6;
      else           lzc8 = 3'd7;
    end
  endfunction

  wire       to8a = |fa[9:2];
  wire       to8b = |fb[9:2];
  wire       to6a = |fa[9:4];
  wire       to6b = |fb[9:4];
  wire [2:0] l8a  = lzc8(fa[9:2]);
  wire [2:0] l8b  = lzc8(fb[9:2]);
  wire [3:0] lza  = fa[9] ? 4'd0 : fa[8] ? 4'd1 : fa[7] ? 4'd2 : fa[6] ? 4'd3 :
                    fa[5] ? 4'd4 : fa[4] ? 4'd5 : fa[3] ? 4'd6 : fa[2] ? 4'd7 :
                    fa[1] ? 4'd8 : 4'd9;
  wire [3:0] lzb  = fb[9] ? 4'd0 : fb[8] ? 4'd1 : fb[7] ? 4'd2 : fb[6] ? 4'd3 :
                    fb[5] ? 4'd4 : fb[4] ? 4'd5 : fb[3] ? 4'd6 : fb[2] ? 4'd7 :
                    fb[1] ? 4'd8 : 4'd9;

  // ------------------------------------------- subnormal input normalising
  //  fast path: fa[9:4] != 0, leading zero <= 5
  wire [10:0] ma0 = {fa, 1'b0};
  wire [10:0] ma1 = lza[0] ? {ma0[9:0], 1'b0} : ma0;
  wire [10:0] ma2 = lza[1] ? {ma1[8:0], 2'b0} : ma1;
  wire [10:0] ma3 = lza[2] ? {ma2[6:0], 4'b0} : ma2;
  wire [10:0] maA = to6a ? ma3 : (lza[3] ? {ma3[2:0], 8'b0} : ma3);
  wire [10:0] sa1 = l8a[0] ? {ma0[9:0], 1'b0} : ma0;
  wire [10:0] sa2 = l8a[1] ? {sa1[8:0], 2'b0} : sa1;
  wire [10:0] sa3 = l8a[2] ? {sa2[6:0], 4'b0} : sa2;
  wire [10:0] maB = to8a ? sa3 : {|fa[1:0], fa[1] & fa[0], 9'b0};
  wire [10:0] ma  = ea0 ? (to6a ? maA : maB) : {1'b1, fa};

  wire [10:0] mb0 = {fb, 1'b0};
  wire [10:0] mb1 = lzb[0] ? {mb0[9:0], 1'b0} : mb0;
  wire [10:0] mb2 = lzb[1] ? {mb1[8:0], 2'b0} : mb1;
  wire [10:0] mb3 = lzb[2] ? {mb2[6:0], 4'b0} : mb2;
  wire [10:0] mbA = to6b ? mb3 : (lzb[3] ? {mb3[2:0], 8'b0} : mb3);
  wire [10:0] sb1 = l8b[0] ? {mb0[9:0], 1'b0} : mb0;
  wire [10:0] sb2 = l8b[1] ? {sb1[8:0], 2'b0} : sb1;
  wire [10:0] sb3 = l8b[2] ? {sb2[6:0], 4'b0} : sb2;
  wire [10:0] mbB = to8b ? sb3 : {|fb[1:0], fb[1] & fb[0], 9'b0};
  wire [10:0] mb  = eb0 ? (to6b ? mbA : mbB) : {1'b1, fb};

  // ------------------------------------------------------------- exponents
  wire signed [6:0] ean  = ea0 ? -$signed({3'b000, lza}) : $signed({2'b00, ea});
  wire signed [6:0] ebn  = eb0 ? -$signed({3'b000, lzb}) : $signed({2'b00, eb});
  wire signed [6:0] esum = ean + ebn;            // [-18, 60]
  wire signed [6:0] ebr  = esum - 7'sd15;        // [-33, 45]

  // --------------------------------------------------------------- product
  wire [21:0] P  = ma * mb;
  wire        nz = P[21];

  // ------------------------------------- shift amount for the output shifter
  wire        t_le0  = (ebr >= 7'sd1);
  wire        t_ge13 = (ebr <= -7'sd12);
  wire        clamp  = t_le0 | t_ge13;
  wire [3:0]  c0     = t_le0 ? 4'd0 : t_ge13 ? 4'd12 : (4'd1 - ebr[3:0]);
  wire [3:0]  c1     = c0 + 4'd1;
  wire [3:0]  amt    = (nz & clamp) ? c1 : c0;

  wire [21:0] p1 = amt[0] ? {1'b0, P[21:1]}  : P;
  wire [21:0] p2 = amt[1] ? {2'b0, p1[21:2]} : p1;
  wire [21:0] p3 = amt[2] ? {4'b0, p2[21:4]} : p2;
  wire [21:0] p4 = amt[3] ? {8'b0, p3[21:8]} : p3;

  // ---------------------------------------------------------------- sticky
  wire [11:0] mk;
  genvar gi;
  generate
    for (gi = 0; gi < 12; gi = gi + 1) begin : g_mk
      assign mk[gi] = (amt >= (gi + 1));
    end
  endgenerate
  wire sticky = (|P[8:0]) | (|(P[20:9] & mk));

  // ----------------------------------------------------------------- round
  wire [9:0]  frac  = p4[19:10];
  wire        guard = p4[9];
  wire        rup   = guard & (sticky | frac[0]);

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
