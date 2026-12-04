// Pipelined 16-lane posit(8,2) dot-product-accumulate -> posit(16,2)
// 5 register ranks (pipe1..pipe5), reset-less.
//
// Stage map (retimed vs. the upstream cut points):
//   S1 : decode a/b/acc, exponent add, mantissa multiply
//   S2 : max-exponent tree, per-item shift amounts, sign popcount
//   S3 : alignment shift, conditional complement, CSA tree -> 2 rows
//   S4 : final carry-propagate add
//   S5 : abs, leading-zero count, normalize, exponent adjust
//   out: posit(16,2) encode

// ------------------------------------------------------------------
// posit(8,2) decoder
// ------------------------------------------------------------------
module p8_dec (
  input  logic [7:0] op,
  output logic       sign_o,
  output logic [5:0] exp_o,
  output logic [3:0] mant_o
);
  logic [6:0] val, lzi, nr;
  logic       regS, empty;
  logic [2:0] cnt, run, rbits;
  logic [3:0] k;

  assign val  = op[7] ? (~op[6:0] + 7'd1) : op[6:0];
  assign regS = val[6];
  assign lzi  = regS ? ~val : val;

  always_comb begin
    empty = 1'b1;
    cnt   = 3'd0;
    for (int i = 0; i < 7; i++)
      if (lzi[i]) begin empty = 1'b0; cnt = 6 - i; end
  end

  assign run   = empty ? 3'd7 : cnt;
  assign rbits = empty ? 3'd7 : (cnt + 3'd1);
  assign nr    = val << rbits;
  assign k     = regS ? {1'b0, run - 3'd1} : {1'b1, ~run + 3'd1};

  assign sign_o = op[7];
  assign exp_o  = {k, nr[6:5]};
  assign mant_o = {|op[6:0], nr[4:2]};
endmodule

// ------------------------------------------------------------------
// posit(16,2) decoder
// ------------------------------------------------------------------
module p16_dec (
  input  logic [15:0] op,
  output logic        sign_o,
  output logic [6:0]  exp_o,
  output logic [11:0] mant_o
);
  logic [14:0] val, lzi, nr;
  logic        regS, empty;
  logic [3:0]  cnt, run, rbits;
  logic [4:0]  k;

  assign val  = op[15] ? (~op[14:0] + 15'd1) : op[14:0];
  assign regS = val[14];
  assign lzi  = regS ? ~val : val;

  always_comb begin
    empty = 1'b1;
    cnt   = 4'd0;
    for (int i = 0; i < 15; i++)
      if (lzi[i]) begin empty = 1'b0; cnt = 14 - i; end
  end

  assign run   = empty ? 4'd15 : cnt;
  assign rbits = empty ? 4'd15 : (cnt + 4'd1);
  assign nr    = val << rbits;
  assign k     = regS ? {1'b0, run - 4'd1} : {1'b1, ~run + 4'd1};

  assign sign_o = op[15];
  assign exp_o  = {k, nr[14:13]};
  assign mant_o = {|op[14:0], nr[12:2]};
endmodule

// ------------------------------------------------------------------
// signed max tree
// ------------------------------------------------------------------
module max_tree #(
  parameter int N = 17,
  parameter int W = 7
)(
  input  logic [N*W-1:0] in_i,
  output logic [W-1:0]   max_o
);
  generate
    if (N == 1) begin : g_one
      assign max_o = in_i;
    end else if (N == 2) begin : g_two
      logic [W-1:0] a, b;
      assign a = in_i[W-1:0];
      assign b = in_i[2*W-1:W];
      assign max_o = ($signed(a) > $signed(b)) ? a : b;
    end else begin : g_split
      localparam int NA = N / 2;
      localparam int NB = N - NA;
      logic [W-1:0] ma, mb;
      max_tree #(.N(NA), .W(W)) ua (.in_i(in_i[0 +: NA*W]), .max_o(ma));
      max_tree #(.N(NB), .W(W)) ub (.in_i(in_i[NA*W +: NB*W]), .max_o(mb));
      assign max_o = ($signed(ma) > $signed(mb)) ? ma : mb;
    end
  endgenerate
endmodule

// ------------------------------------------------------------------
// popcount (adder tree)
// ------------------------------------------------------------------
module popcount #(
  parameter int N = 17,
  parameter int W = 5
)(
  input  logic [N-1:0] in_i,
  output logic [W-1:0] out_o
);
  generate
    if (N == 1) begin : g_one
      assign out_o = in_i[0];
    end else begin : g_split
      localparam int NA = N / 2;
      localparam int NB = N - NA;
      logic [W-1:0] a, b;
      popcount #(.N(NA), .W(W)) ua (.in_i(in_i[0 +: NA]), .out_o(a));
      popcount #(.N(NB), .W(W)) ub (.in_i(in_i[NA +: NB]), .out_o(b));
      assign out_o = a + b;
    end
  endgenerate
endmodule

// ------------------------------------------------------------------
// carry-save reduction of N rows -> 2 rows
// ------------------------------------------------------------------
module csa_reduce #(
  parameter int N = 18,
  parameter int W = 20
)(
  input  logic [N*W-1:0] rows_i,
  output logic [W-1:0]   sum_o,
  output logic [W-1:0]   carry_o
);
  generate
    if (N == 1) begin : g_one
      assign sum_o   = rows_i[0 +: W];
      assign carry_o = '0;
    end else if (N == 2) begin : g_two
      assign sum_o   = rows_i[0 +: W];
      assign carry_o = rows_i[W +: W];
    end else if (N == 3) begin : g_three
      logic [W-1:0] x, y, z, s, c;
      assign x = rows_i[0 +: W];
      assign y = rows_i[W +: W];
      assign z = rows_i[2*W +: W];
      assign s = x ^ y ^ z;
      assign c = (x & y) | (x & z) | (y & z);
      assign sum_o   = s;
      assign carry_o = {c[W-2:0], 1'b0};
    end else begin : g_split
      localparam int G = N / 3;
      localparam int R = N - 3*G;
      localparam int M = 2*G + R;
      logic [M*W-1:0] mid;
      for (genvar g = 0; g < G; g++) begin : g_fa
        logic [W-1:0] x, y, z, s, c;
        assign x = rows_i[(3*g  )*W +: W];
        assign y = rows_i[(3*g+1)*W +: W];
        assign z = rows_i[(3*g+2)*W +: W];
        assign s = x ^ y ^ z;
        assign c = (x & y) | (x & z) | (y & z);
        assign mid[(2*g  )*W +: W] = s;
        assign mid[(2*g+1)*W +: W] = {c[W-2:0], 1'b0};
      end
      for (genvar r = 0; r < R; r++) begin : g_rest
        assign mid[(2*G+r)*W +: W] = rows_i[(3*G+r)*W +: W];
      end
      csa_reduce #(.N(M), .W(W)) u_next (.rows_i(mid), .sum_o(sum_o), .carry_o(carry_o));
    end
  endgenerate
endmodule

// ------------------------------------------------------------------
// top
// ------------------------------------------------------------------
module pdpu_top_pipelined (
  input  logic         clk,
  input  logic [127:0] operands_a,
  input  logic [127:0] operands_b,
  input  logic [15:0]  acc,
  output logic [15:0]  result_o
);
  localparam int N  = 16;
  localparam int AW = 14;   // ALIGN_WIDTH
  localparam int SW = 19;   // SUM_WIDTH
  localparam int RW = 20;   // row width = SUM_WIDTH+1

  // ============ S1 : decode, exponent add, multiply =============
  logic [N-1:0]   s_a, s_b;
  logic [N*6-1:0] e_a, e_b;
  logic [N*4-1:0] m_a, m_b;
  logic           s_acc;
  logic [6:0]     e_acc;
  logic [11:0]    m_acc;

  generate
    for (genvar i = 0; i < N; i++) begin : g_dec
      p8_dec ua (.op(operands_a[i*8 +: 8]), .sign_o(s_a[i]), .exp_o(e_a[i*6 +: 6]), .mant_o(m_a[i*4 +: 4]));
      p8_dec ub (.op(operands_b[i*8 +: 8]), .sign_o(s_b[i]), .exp_o(e_b[i*6 +: 6]), .mant_o(m_b[i*4 +: 4]));
    end
  endgenerate

  p16_dec uc (.op(acc), .sign_o(s_acc), .exp_o(e_acc), .mant_o(m_acc));

  logic [N-1:0]   s_c;
  logic [N*7-1:0] e_c;
  logic [N*8-1:0] prd;
  generate
    for (genvar i = 0; i < N; i++) begin : g_mul
      assign s_c[i]        = s_a[i] ^ s_b[i];
      assign e_c[i*7 +: 7] = $signed(e_a[i*6 +: 6]) + $signed(e_b[i*6 +: 6]);
      assign prd[i*8 +: 8] = m_a[i*4 +: 4] * m_b[i*4 +: 4];
    end
  endgenerate

  // ---- pipe1 ----
  logic [N:0]     p1_signs;
  logic [N*7-1:0] p1_ec;
  logic [N*8-1:0] p1_prd;
  logic [6:0]     p1_eacc;
  logic [11:0]    p1_macc;

  always_ff @(posedge clk) begin
    p1_signs <= {s_acc, s_c};
    p1_ec    <= e_c;
    p1_prd   <= prd;
    p1_eacc  <= e_acc;
    p1_macc  <= m_acc;
  end

  // ============ S2 : max exponent, shift amounts =============
  logic [(N+1)*7-1:0] exps;
  generate
    for (genvar i = 0; i < N; i++) begin : g_ei
      assign exps[i*7 +: 7] = p1_ec[i*7 +: 7];
    end
  endgenerate
  assign exps[N*7 +: 7] = p1_eacc;

  logic [6:0] emax;
  max_tree #(.N(N+1), .W(7)) u_max (.in_i(exps), .max_o(emax));

  logic [(N+1)*4-1:0] shamt;
  generate
    for (genvar i = 0; i < N+1; i++) begin : g_sh
      logic [6:0] d;
      assign d = emax - exps[i*7 +: 7];
      assign shamt[i*4 +: 4] = (|d[6:4]) ? 4'd14 : d[3:0];
    end
  endgenerate

  logic [4:0] pop;
  popcount #(.N(N+1), .W(5)) u_pop (.in_i(p1_signs), .out_o(pop));

  // ---- pipe2 ----
  logic [N:0]         p2_signs;
  logic [(N+1)*4-1:0] p2_shamt;
  logic [N*8-1:0]     p2_prd;
  logic [11:0]        p2_macc;
  logic [6:0]         p2_emax;
  logic [4:0]         p2_pop;

  always_ff @(posedge clk) begin
    p2_signs <= p1_signs;
    p2_shamt <= shamt;
    p2_prd   <= p1_prd;
    p2_macc  <= p1_macc;
    p2_emax  <= emax;
    p2_pop   <= pop;
  end

  // ============ S3 : align, complement, CSA tree =============
  logic [(N+1)*AW-1:0] post;
  generate
    for (genvar i = 0; i < N; i++) begin : g_al
      logic [AW-1:0] pre;
      assign pre  = {p2_prd[i*8 +: 8], 6'b0};
      assign post[i*AW +: AW] = pre >> p2_shamt[i*4 +: 4];
    end
  endgenerate
  logic [AW-1:0] pre_acc;
  assign pre_acc = {1'b0, p2_macc, 1'b0};
  assign post[N*AW +: AW] = pre_acc >> p2_shamt[N*4 +: 4];

  logic [(N+2)*RW-1:0] rows;
  generate
    for (genvar i = 0; i < N+1; i++) begin : g_row
      assign rows[i*RW +: RW] = {6'b0, post[i*AW +: AW] ^ {AW{p2_signs[i]}}};
    end
  endgenerate
  assign rows[(N+1)*RW +: RW] = {15'b0, p2_pop};

  logic [RW-1:0] csa_s, csa_c;
  csa_reduce #(.N(N+2), .W(RW)) u_csa (.rows_i(rows), .sum_o(csa_s), .carry_o(csa_c));

  // ---- pipe3 ----
  logic [RW-1:0] p3_s, p3_c;
  logic [6:0]    p3_emax;

  always_ff @(posedge clk) begin
    p3_s    <= csa_s;
    p3_c    <= csa_c;
    p3_emax <= p2_emax;
  end

  // ============ S4 : final addition =============
  logic [RW-1:0] total;
  assign total = p3_s + p3_c;

  // ---- pipe4 ----
  logic [RW-1:0] p4_total;
  logic [6:0]    p4_emax;

  always_ff @(posedge clk) begin
    p4_total <= total;
    p4_emax  <= p3_emax;
  end

  // ============ S5 : normalization =============
  logic          fsign;
  logic [SW-1:0] sumc;
  logic [SW-1:0] sumn;
  logic [4:0]    lz;
  logic          lz_e;
  logic [6:0]    eadj, fexp;
  logic [13:0]   fmant;

  assign fsign = p4_total[SW];
  assign sumc  = fsign ? (~p4_total[SW-1:0] + 19'd1) : p4_total[SW-1:0];

  always_comb begin
    lz_e = 1'b1;
    lz   = 5'd0;
    for (int i = 0; i < 19; i++)
      if (sumc[i]) begin lz_e = 1'b0; lz = 18 - i; end
  end

  assign sumn  = sumc << lz;
  assign eadj  = lz_e ? 7'd0 : (7'd6 - {2'b0, lz});
  assign fexp  = p4_emax + eadj;
  assign fmant = {sumn[18:6], |sumn[5:0]};

  // ---- pipe5 ----
  logic        p5_sign;
  logic [6:0]  p5_exp;
  logic [13:0] p5_mant;

  always_ff @(posedge clk) begin
    p5_sign <= fsign;
    p5_exp  <= fexp;
    p5_mant <= fmant;
  end

  // ============ posit(16,2) encoder =============
  // TEMP_WIDTH = 15+2+13 = 30, MAX_SHIFT_AMOUNT = 13+2+1 = 16
  logic        nz;
  logic [4:0]  k;
  logic [1:0]  ex;
  logic        sk;
  logic [14:0] rg;
  logic [4:0]  rb;
  logic [29:0] rem;
  logic [4:0]  sa;
  logic [45:0] vbs, vas;
  logic [14:0] vbr, vrnd;
  logic        rbit, stky, rval;
  logic [15:0] nres;

  assign nz  = p5_mant[13];
  assign k   = p5_exp[6:2];
  assign ex  = p5_exp[1:0];
  assign sk  = p5_exp[6];
  assign rg  = sk ? 15'h0001 : 15'h7FFE;
  assign rb  = sk ? (~k + 5'd2) : (k + 5'd2);
  assign rem = {rg, ex, p5_mant[12:0]};
  assign sa  = rb[4] ? 5'd16 : rb;
  assign vbs = {rem, 16'b0};
  assign vas = vbs >> sa;
  assign vbr = vas[30:16];
  assign rbit = vas[15];
  assign stky = |vas[14:0];
  assign rval = rbit & (stky | vbr[0]);
  assign vrnd = vbr + {14'b0, rval};
  assign nres = p5_sign ? {1'b1, ~vrnd + 15'd1} : {1'b0, vrnd};
  assign result_o = nz ? nres : 16'h0000;

endmodule
