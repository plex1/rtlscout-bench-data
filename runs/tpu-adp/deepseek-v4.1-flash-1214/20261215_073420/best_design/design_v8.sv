//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// v5 pipeline (product register + aligned accumulate chain + output de-skew)
// with a hand-built radix-4 Booth 8x8 signed multiplier: 4 partial products
// reduced by a 3-level carry-save tree and a Kogge-Stone prefix final adder.
//#############################################################################
module tpu
  (
   input  wire         clk,
   input  wire         rst,
   input  wire         w_valid,
   input  wire [63:0]  w_data,
   input  wire         a_valid,
   input  wire [63:0]  a_data,
   output wire         c_valid,
   output wire [255:0] c_data
   );

   wire ld = w_valid;
   wire en = ~w_valid;

   genvar gi, gj, gk;
   integer i, j;

   //--------------------------------------------------------------------------
   // Kogge-Stone prefix adder (17 bit)
   //--------------------------------------------------------------------------
   function automatic [16:0] ks17 (input [16:0] x, input [16:0] y);
      reg [16:0] g0, p0, g1, p1, g2, p2, g3, p3, g4, p4;
      begin
         p0 = x ^ y;
         g0 = x & y;
         g1 = g0 | (p0 & {g0[15:0], 1'b0});
         p1 = p0 & {p0[15:0], 1'b0};
         g2 = g1 | (p1 & {g1[14:0], 2'b0});
         p2 = p1 & {p1[14:0], 2'b0};
         g3 = g2 | (p2 & {g2[12:0], 4'b0});
         p3 = p2 & {p2[12:0], 4'b0};
         g4 = g3 | (p3 & {g3[8:0], 8'b0});
         p4 = p3 & {p3[8:0], 8'b0};
         ks17 = p0 ^ {g4[15:0], 1'b0};
      end
   endfunction

   //--------------------------------------------------------------------------
   // 3:2 compressor on 17-bit rows
   //--------------------------------------------------------------------------
   function automatic [33:0] csa17 (input [16:0] x, input [16:0] y, input [16:0] z);
      reg [16:0] s, c;
      begin
         s = x ^ y ^ z;
         c = ((x & y) | (x & z) | (y & z)) << 1;
         csa17 = {s, c};
      end
   endfunction

   //--------------------------------------------------------------------------
   // byte unpacking
   //--------------------------------------------------------------------------
   wire [7:0] wd [0:7];
   wire [7:0] ad [0:7];
   assign wd[0] = w_data[7:0];    assign ad[0] = a_data[7:0];
   assign wd[1] = w_data[15:8];   assign ad[1] = a_data[15:8];
   assign wd[2] = w_data[23:16];  assign ad[2] = a_data[23:16];
   assign wd[3] = w_data[31:24];  assign ad[3] = a_data[31:24];
   assign wd[4] = w_data[39:32];  assign ad[4] = a_data[39:32];
   assign wd[5] = w_data[47:40];  assign ad[5] = a_data[47:40];
   assign wd[6] = w_data[55:48];  assign ad[6] = a_data[55:48];
   assign wd[7] = w_data[63:56];  assign ad[7] = a_data[63:56];

   //--------------------------------------------------------------------------
   // weights: 8x8, shift south one row per ld cycle
   //--------------------------------------------------------------------------
   reg [7:0] w [0:7][0:7];
   always @(posedge clk) begin
      if (rst) begin
         for (i = 0; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             w[i][j] <= 8'd0;
      end
      else if (ld) begin
         for (j = 0; j < 8; j = j + 1) w[0][j] <= wd[j];
         for (i = 1; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             w[i][j] <= w[i-1][j];
      end
   end

   //--------------------------------------------------------------------------
   // activation gating + row skew (i regs) + column delay chain (j regs)
   //--------------------------------------------------------------------------
   wire [7:0] ain [0:7];
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_gate
         assign ain[gi] = a_valid ? ad[gi] : 8'd0;
      end
   endgenerate

   wire [7:0] sk [0:7];
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_skew
         if (gi == 0) begin : g_s0
            assign sk[0] = ain[0];
         end
         else begin : g_sn
            reg [7:0] sr [0:gi-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < gi; k = k + 1) sr[k] <= 8'd0;
               end
               else if (en) begin
                  sr[0] <= ain[gi];
                  for (k = 1; k < gi; k = k + 1) sr[k] <= sr[k-1];
               end
            end
            assign sk[gi] = sr[gi-1];
         end
      end
   endgenerate

   wire [7:0] aw [0:7][0:7];
   generate
      for (gi = 0; gi < 8; gi = gi + 1) begin : g_arow
         assign aw[gi][0] = sk[gi];
         for (gj = 0; gj < 7; gj = gj + 1) begin : g_acol
            reg [7:0] aer;
            always @(posedge clk) begin
               if (rst)     aer <= 8'd0;
               else if (en) aer <= aw[gi][gj];
            end
            assign aw[gi][gj+1] = aer;
         end
      end
   endgenerate

   //--------------------------------------------------------------------------
   // per column: Booth products + aligned accumulate chain + de-skew
   //--------------------------------------------------------------------------
   wire [18:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         reg signed [15:0] q [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_mul
            wire [7:0] av = aw[gi][gj];
            wire [7:0] wv = w[gi][gj];
            wire [16:0] a17 = {{9{av[7]}}, av};
            wire [16:0] a2  = {a17[15:0], 1'b0};

            wire [16:0] r [0:3];
            wire [3:0]  nv;
            for (gk = 0; gk < 4; gk = gk + 1) begin : g_booth
               wire lo, mid, hi, one, two;
               if (gk == 0) begin : g_lo0
                  assign lo = 1'b0;
               end
               else begin : g_lon
                  assign lo = wv[2*gk-1];
               end
               assign mid = wv[2*gk];
               assign hi  = wv[2*gk+1];
               assign one = mid ^ lo;
               assign two = ~(mid ^ lo) & (hi ^ mid);
               assign nv[gk] = hi;
               wire [16:0] ppk = (({17{one}} & a17) | ({17{two}} & a2))
                                 ^ {17{hi}};
               if (gk == 0) begin : g_r0
                  assign r[0] = ppk;
               end
               else begin : g_rn
                  assign r[gk] = ppk << (2*gk);
               end
            end

            wire [16:0] rc = {10'd0, nv[3], 1'b0, nv[2], 1'b0, nv[1], 1'b0, nv[0]};

            wire [33:0] t1 = csa17(r[0], r[1], r[2]);
            wire [33:0] t2 = csa17(t1[33:17], t1[16:0], r[3]);
            wire [33:0] t3 = csa17(t2[33:17], t2[16:0], rc);
            wire [16:0] pr = ks17(t3[33:17], t3[16:0]);

            always @(posedge clk) begin
               if (rst)     q[gi] <= 16'sd0;
               else if (en) q[gi] <= pr[15:0];
            end
         end

         reg signed [15:0] q0d;
         reg signed [16:0] s1a, s2a;
         reg signed [17:0] s3a, s4a, s5a, s6a;
         always @(posedge clk) begin
            if (rst) begin
               q0d <= 16'sd0;
               s1a <= 17'sd0; s2a <= 17'sd0;
               s3a <= 18'sd0; s4a <= 18'sd0; s5a <= 18'sd0; s6a <= 18'sd0;
            end
            else if (en) begin
               q0d <= q[0];
               s1a <= {q0d[15], q0d}   + {q[1][15], q[1]};
               s2a <= {s1a[16], s1a}   + {{2{q[2][15]}}, q[2]};
               s3a <= {s2a[16], s2a}   + {{2{q[3][15]}}, q[3]};
               s4a <= {s3a[17], s3a}   + {{2{q[4][15]}}, q[4]};
               s5a <= {s4a[17], s4a}   + {{2{q[5][15]}}, q[5]};
               s6a <= {s5a[17], s5a}   + {{2{q[6][15]}}, q[6]};
            end
         end

         wire signed [18:0] psum = {s6a[17], s6a} + {{3{q[7][15]}}, q[7]};

         if (gj == 7) begin : g_d0
            assign ccol[7] = psum;
         end
         else begin : g_dn
            reg [18:0] dr [0:6-gj];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k <= 6 - gj; k = k + 1) dr[k] <= 19'd0;
               end
               else if (en) begin
                  dr[0] <= psum;
                  for (k = 1; k <= 6 - gj; k = k + 1) dr[k] <= dr[k-1];
               end
            end
            assign ccol[gj] = dr[6-gj];
         end
      end
   endgenerate

   //--------------------------------------------------------------------------
   // sign extend to 32 bits
   //--------------------------------------------------------------------------
   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_out
         assign c_data[gj*32 +: 32] = {{13{ccol[gj][18]}}, ccol[gj]};
      end
   endgenerate

   //--------------------------------------------------------------------------
   // valid pipeline
   //--------------------------------------------------------------------------
   reg [14:0] vpipe;
   always @(posedge clk) begin
      if (rst)     vpipe <= 15'd0;
      else if (en) vpipe <= {vpipe[13:0], a_valid};
   end
   assign c_valid = vpipe[14];

endmodule
