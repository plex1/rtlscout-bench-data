// v3: v2 + direct AND-XOR partial product generation (no mux, no negate).
// pp_r[t] = (d_r & w[t]) ^ neg_r  -- bits of |d|*w with a uniform XOR mask;
// neg carries (sum neg_r<<2r) added separately in the reduction tree.

module tpu_pe_v3
  #(parameter DW = 8,
    parameter PW = 16,
    parameter PIW = 16)
   (
    input                 clk,
    input                 ld,
    input                 en,
    input  [DW-1:0]       w_north,
    input  [DW-1:0]       a_west,
    input  [PIW-1:0]      psum_north,
    output [DW-1:0]       w_south,
    output reg [DW-1:0]   a_east,
    output reg [PW-1:0]   psum_south
    );

   localparam EW = PW + 1;  // guard-bit extended width

   reg [DW-1:0] w;
   assign w_south = w;

   // ---- radix-4 Booth recoding of activation a_west ----
   wire [2:0] sel0 = {a_west[1], a_west[0], 1'b0};
   wire [2:0] sel1 = {a_west[3], a_west[2], a_west[1]};
   wire [2:0] sel2 = {a_west[5], a_west[4], a_west[3]};
   wire [2:0] sel3 = {a_west[7], a_west[6], a_west[5]};

   wire one0 = sel0[0] ^ sel0[1];
   wire one1 = sel1[0] ^ sel1[1];
   wire one2 = sel2[0] ^ sel2[1];
   wire one3 = sel3[0] ^ sel3[1];
   wire two0 = (sel0 == 3'b011) | (sel0 == 3'b100);
   wire two1 = (sel1 == 3'b011) | (sel1 == 3'b100);
   wire two2 = (sel2 == 3'b011) | (sel2 == 3'b100);
   wire two3 = (sel3 == 3'b011) | (sel3 == 3'b100);

   // m_r = |d_r| * w (signed w, 10-bit exact), built as AND-OR per bit
   wire [9:0] wone = {{2{w[7]}}, w};
   wire [9:0] wtwo = {w[7], w, 1'b0};
   wire [9:0] m0 = (wone & {10{one0}}) | (wtwo & {10{two0}});
   wire [9:0] m1 = (wone & {10{one1}}) | (wtwo & {10{two1}});
   wire [9:0] m2 = (wone & {10{one2}}) | (wtwo & {10{two2}});
   wire [9:0] m3 = (wone & {10{one3}}) | (wtwo & {10{two3}});

   wire n0 = sel0[2];
   wire n1 = sel1[2];
   wire n2 = sel2[2];
   wire n3 = sel3[2];

   // xor-masked partial products, sign extended to EW (mod EW exact):
   // pp_r = (m_r ^ {10{n_r}}), value = d_r*w + n_r (correction added below)
   wire [9:0] q0 = m0 ^ {10{n0}};
   wire [9:0] q1 = m1 ^ {10{n1}};
   wire [9:0] q2 = m2 ^ {10{n2}};
   wire [9:0] q3 = m3 ^ {10{n3}};

   wire [EW-1:0] e0 = {{(EW-10){q0[9]}}, q0};
   wire [EW-1:0] e1 = {{(EW-12){q1[9]}}, q1, 2'b00};
   wire [EW-1:0] e2 = {{(EW-14){q2[9]}}, q2, 4'b0000};
   wire [EW-1:0] e3 = {{(EW-16){q3[9]}}, q3, 6'b000000};

   // negation carries: sum n_r << 2r
   wire [EW-1:0] corr = {{(EW-7){1'b0}}, n3, 1'b0, n2, 1'b0, n1, 1'b0, n0};

   wire [EW-1:0] sA = e0 + e1;
   wire [EW-1:0] sB = e2 + e3 + corr;
   wire [EW-1:0] pe = {{(EW-PIW){psum_north[PIW-1]}}, psum_north};
   wire [EW-1:0] total = sA + sB + pe;

   always @(posedge clk) begin
      if (ld) w <= w_north;
      if (en) begin
         a_east     <= a_west;
         psum_south <= total[PW-1:0];
      end
   end
endmodule

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input               clk,
    input               rst,
    input               w_valid,
    input  [N*DW-1:0]   w_data,
    input               a_valid,
    input  [N*DW-1:0]   a_data,
    output              c_valid,
    output [N*ACCW-1:0] c_data
    );

   localparam LAT = 2*N - 1;

   wire ld = w_valid;
   wire en = ~w_valid;

   // ---------------- input skew ----------------
   wire [N*DW-1:0] a_left;
   genvar i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g0
            assign a_left[i*DW +: DW] = din;
         end else begin : gn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1) sr[k] <= sr[k-1];
               end
            end
            assign a_left[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   // ---------------- array ----------------
   wire [DW-1:0]   a_h [0:N-1][0:N];
   wire [DW-1:0]   w_v [0:N][0:N-1];
   wire [15:0] p0 [0:N-1];
   wire [16:0] p1 [0:N-1];
   wire [17:0] p2 [0:N-1];
   wire [17:0] p3 [0:N-1];
   wire [17:0] p4 [0:N-1];
   wire [17:0] p5 [0:N-1];
   wire [17:0] p6 [0:N-1];
   wire [18:0] p7 [0:N-1];

   generate
      for (j = 0; j < N; j = j + 1) begin : g_col
         assign w_v[0][j] = w_data[j*DW +: DW];
         for (i = 0; i < N; i = i + 1) begin : g_row
            assign a_h[i][0] = a_left[i*DW +: DW];
         end
         tpu_pe_v3 #(.DW(DW), .PW(16), .PIW(1)) u0
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[0][j]),
            .a_west(a_h[0][j]), .psum_north(1'b0),
            .w_south(w_v[1][j]), .a_east(a_h[0][j+1]), .psum_south(p0[j]));
         tpu_pe_v3 #(.DW(DW), .PW(17), .PIW(16)) u1
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[1][j]),
            .a_west(a_h[1][j]), .psum_north(p0[j]),
            .w_south(w_v[2][j]), .a_east(a_h[1][j+1]), .psum_south(p1[j]));
         tpu_pe_v3 #(.DW(DW), .PW(18), .PIW(17)) u2
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[2][j]),
            .a_west(a_h[2][j]), .psum_north(p1[j]),
            .w_south(w_v[3][j]), .a_east(a_h[2][j+1]), .psum_south(p2[j]));
         tpu_pe_v3 #(.DW(DW), .PW(18), .PIW(18)) u3
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[3][j]),
            .a_west(a_h[3][j]), .psum_north(p2[j]),
            .w_south(w_v[4][j]), .a_east(a_h[3][j+1]), .psum_south(p3[j]));
         tpu_pe_v3 #(.DW(DW), .PW(18), .PIW(18)) u4
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[4][j]),
            .a_west(a_h[4][j]), .psum_north(p3[j]),
            .w_south(w_v[5][j]), .a_east(a_h[4][j+1]), .psum_south(p4[j]));
         tpu_pe_v3 #(.DW(DW), .PW(18), .PIW(18)) u5
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[5][j]),
            .a_west(a_h[5][j]), .psum_north(p4[j]),
            .w_south(w_v[6][j]), .a_east(a_h[5][j+1]), .psum_south(p5[j]));
         tpu_pe_v3 #(.DW(DW), .PW(18), .PIW(18)) u6
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[6][j]),
            .a_west(a_h[6][j]), .psum_north(p5[j]),
            .w_south(w_v[7][j]), .a_east(a_h[6][j+1]), .psum_south(p6[j]));
         tpu_pe_v3 #(.DW(DW), .PW(19), .PIW(18)) u7
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[7][j]),
            .a_west(a_h[7][j]), .psum_north(p6[j]),
            .w_south(w_v[8][j]), .a_east(a_h[7][j+1]), .psum_south(p7[j]));
      end
   endgenerate

   // ---------------- output de-skew (19-bit) ----------------
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [18:0] cin = p7[j];
         if (D == 0) begin : g0
            assign c_data[j*ACCW +: ACCW] = {{(ACCW-19){cin[18]}}, cin};
         end else begin : gn
            reg [18:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1) dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] =
              {{(ACCW-19){dr[D-1][18]}}, dr[D-1]};
         end
      end
   endgenerate

   // ---------------- valid pipeline ----------------
   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
