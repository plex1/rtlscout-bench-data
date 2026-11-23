// v5: Booth decode of activations precomputed in the skew chain; the 12-bit
// decode shifts east through the array. PE per-cycle logic: AND/OR mask of
// registered weight -> XOR neg -> balanced reduction -> accumulate.

module tpu_pe_v5
  #(parameter DW = 8,
    parameter PW = 16,
    parameter PIW = 16)
   (
    input                 clk,
    input                 ld,
    input                 en,
    input  [DW-1:0]       w_north,
    input  [11:0]         dec_west,
    input  [PIW-1:0]      psum_north,
    output [DW-1:0]       w_south,
    output reg [11:0]     dec_east,
    output reg [PW-1:0]   psum_south
    );

   localparam EW = PW + 1;

   reg [DW-1:0] w;
   assign w_south = w;

   wire [3:0] one = dec_west[3:0];
   wire [3:0] two = dec_west[7:4];
   wire [3:0] neg = dec_west[11:8];

   wire [9:0] w1 = {{2{w[7]}}, w};
   wire [9:0] w2 = {w[7], w, 1'b0};

   wire [9:0] m0 = (w1 & {10{one[0]}}) | (w2 & {10{two[0]}});
   wire [9:0] m1 = (w1 & {10{one[1]}}) | (w2 & {10{two[1]}});
   wire [9:0] m2 = (w1 & {10{one[2]}}) | (w2 & {10{two[2]}});
   wire [9:0] m3 = (w1 & {10{one[3]}}) | (w2 & {10{two[3]}});

   wire [9:0] q0 = m0 ^ {10{neg[0]}};
   wire [9:0] q1 = m1 ^ {10{neg[1]}};
   wire [9:0] q2 = m2 ^ {10{neg[2]}};
   wire [9:0] q3 = m3 ^ {10{neg[3]}};

   wire [EW-1:0] e0 = {{(EW-10){q0[9]}}, q0};
   wire [EW-1:0] e1 = {{(EW-12){q1[9]}}, q1, 2'b00};
   wire [EW-1:0] e2 = {{(EW-14){q2[9]}}, q2, 4'b0000};
   wire [EW-1:0] e3 = {{(EW-16){q3[9]}}, q3, 6'b000000};
   wire [EW-1:0] corr = {{(EW-7){1'b0}}, neg[3], 1'b0, neg[2], 1'b0,
                         neg[1], 1'b0, neg[0]};
   wire [EW-1:0] pe = {{(EW-PIW){psum_north[PIW-1]}}, psum_north};

   wire [EW-1:0] sA = e0 + e1;
   wire [EW-1:0] sB = e2 + e3 + corr;
   wire [EW-1:0] total = sA + sB + pe;

   always @(posedge clk) begin
      if (ld) w <= w_north;
      if (en) begin
         dec_east   <= dec_west;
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

   // Booth decode of one signed byte: {neg[3:0], two[3:0], one[3:0]}
   function [11:0] bdec(input [7:0] x);
      reg [2:0] s0, s1, s2, s3;
      begin
         s0 = {x[1], x[0], 1'b0};
         s1 = {x[3], x[2], x[1]};
         s2 = {x[5], x[4], x[3]};
         s3 = {x[7], x[6], x[5]};
         bdec = {s3[2], s2[2], s1[2], s0[2],
                 (s3 == 3'b011) | (s3 == 3'b100),
                 (s2 == 3'b011) | (s2 == 3'b100),
                 (s1 == 3'b011) | (s1 == 3'b100),
                 (s0 == 3'b011) | (s0 == 3'b100),
                 s3[0] ^ s3[1], s2[0] ^ s2[1],
                 s1[0] ^ s1[1], s0[0] ^ s0[1]};
      end
   endfunction

   // ---------------- input skew (carries decode) ----------------
   wire [N*12-1:0] dec_left;
   genvar i, j;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [11:0] din = a_valid ? bdec(a_data[i*DW +: DW]) : 12'b0;
         if (i == 0) begin : g0
            assign dec_left[i*12 +: 12] = din;
         end else begin : gn
            reg [11:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1) sr[k] <= sr[k-1];
               end
            end
            assign dec_left[i*12 +: 12] = sr[i-1];
         end
      end
   endgenerate

   // ---------------- array ----------------
   wire [11:0]   d_h [0:N-1][0:N];
   wire [DW-1:0] w_v [0:N][0:N-1];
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
            assign d_h[i][0] = dec_left[i*12 +: 12];
         end
         tpu_pe_v5 #(.DW(DW), .PW(16), .PIW(1)) u0
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[0][j]),
            .dec_west(d_h[0][j]), .psum_north(1'b0),
            .w_south(w_v[1][j]), .dec_east(d_h[0][j+1]), .psum_south(p0[j]));
         tpu_pe_v5 #(.DW(DW), .PW(17), .PIW(16)) u1
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[1][j]),
            .dec_west(d_h[1][j]), .psum_north(p0[j]),
            .w_south(w_v[2][j]), .dec_east(d_h[1][j+1]), .psum_south(p1[j]));
         tpu_pe_v5 #(.DW(DW), .PW(18), .PIW(17)) u2
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[2][j]),
            .dec_west(d_h[2][j]), .psum_north(p1[j]),
            .w_south(w_v[3][j]), .dec_east(d_h[2][j+1]), .psum_south(p2[j]));
         tpu_pe_v5 #(.DW(DW), .PW(18), .PIW(18)) u3
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[3][j]),
            .dec_west(d_h[3][j]), .psum_north(p2[j]),
            .w_south(w_v[4][j]), .dec_east(d_h[3][j+1]), .psum_south(p3[j]));
         tpu_pe_v5 #(.DW(DW), .PW(18), .PIW(18)) u4
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[4][j]),
            .dec_west(d_h[4][j]), .psum_north(p3[j]),
            .w_south(w_v[5][j]), .dec_east(d_h[4][j+1]), .psum_south(p4[j]));
         tpu_pe_v5 #(.DW(DW), .PW(18), .PIW(18)) u5
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[5][j]),
            .dec_west(d_h[5][j]), .psum_north(p4[j]),
            .w_south(w_v[6][j]), .dec_east(d_h[5][j+1]), .psum_south(p5[j]));
         tpu_pe_v5 #(.DW(DW), .PW(18), .PIW(18)) u6
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[6][j]),
            .dec_west(d_h[6][j]), .psum_north(p5[j]),
            .w_south(w_v[7][j]), .dec_east(d_h[6][j+1]), .psum_south(p6[j]));
         tpu_pe_v5 #(.DW(DW), .PW(19), .PIW(18)) u7
           (.clk(clk), .ld(ld), .en(en), .w_north(w_v[7][j]),
            .dec_west(d_h[7][j]), .psum_north(p6[j]),
            .w_south(w_v[8][j]), .dec_east(d_h[7][j+1]), .psum_south(p7[j]));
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
