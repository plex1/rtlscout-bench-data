// ===========================================================================
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// v20: like v19 (Booth carry-save product registers at 17 bits, so the pair
// sums exactly to the signed product), but the whole accumulate chain is kept
// in carry-save form: each stage merges the running pair with the next
// product's pair using two 3:2 compressors, and there is a single
// carry-propagate adder at the very end.
// ===========================================================================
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
   // 3:2 compressors
   //--------------------------------------------------------------------------
   function automatic [33:0] csa17 (input [16:0] x, input [16:0] y,
                                    input [16:0] z);
      reg [16:0] s, c;
      begin
         s = x ^ y ^ z;
         c = ((x & y) | (x & z) | (y & z)) << 1;
         csa17 = {s, c};
      end
   endfunction

   function automatic [37:0] csa19 (input [18:0] x, input [18:0] y,
                                    input [18:0] z);
      reg [18:0] s, c;
      begin
         s = x ^ y ^ z;
         c = ((x & y) | (x & z) | (y & z)) << 1;
         csa19 = {s, c};
      end
   endfunction

   //--------------------------------------------------------------------------
   // Kogge-Stone prefix adder (19 bit)
   //--------------------------------------------------------------------------
   function automatic [18:0] ks19 (input [18:0] x, input [18:0] y);
      reg [18:0] g0, p0, g1, p1, g2, p2, g3, p3, g4, p4, g5;
      begin
         p0 = x ^ y;
         g0 = x & y;
         g1 = g0 | (p0 & {g0[17:0], 1'b0});
         p1 = p0 & {p0[17:0], 1'b0};
         g2 = g1 | (p1 & {g1[16:0], 2'b0});
         p2 = p1 & {p1[16:0], 2'b0};
         g3 = g2 | (p2 & {g2[14:0], 4'b0});
         p3 = p2 & {p2[14:0], 4'b0};
         g4 = g3 | (p3 & {g3[10:0], 8'b0});
         p4 = p3 & {p3[10:0], 8'b0};
         g5 = g4 | (p4 & {g4[2:0], 16'b0});
         ks19 = p0 ^ {g5[17:0], 1'b0};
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
   // Booth encoding of a weight byte: 4 digits x {one, two, neg}
   //--------------------------------------------------------------------------
   function automatic [11:0] benc (input [7:0] b);
      reg [11:0] e;
      integer k;
      reg lo, mid, hi;
      begin
         for (k = 0; k < 4; k = k + 1) begin
            lo  = (k == 0) ? 1'b0 : b[2*k-1];
            mid = b[2*k];
            hi  = b[2*k+1];
            e[3*k+0] = mid ^ lo;
            e[3*k+1] = ~(mid ^ lo) & (hi ^ mid);
            e[3*k+2] = hi;
         end
         benc = e;
      end
   endfunction

   //--------------------------------------------------------------------------
   // weights (as Booth encodings): shift south one row per ld cycle
   //--------------------------------------------------------------------------
   wire [11:0] wtop [0:7];
   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_wtop
         assign wtop[gj] = benc(wd[gj]);
      end
   endgenerate

   reg [11:0] we [0:7][0:7];
   always @(posedge clk) begin
      if (rst) begin
         for (i = 0; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             we[i][j] <= 12'd0;
      end
      else if (ld) begin
         for (j = 0; j < 8; j = j + 1) we[0][j] <= wtop[j];
         for (i = 1; i < 8; i = i + 1)
           for (j = 0; j < 8; j = j + 1)
             we[i][j] <= we[i-1][j];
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
   // per column: Booth carry-save products + carry-save accumulate + de-skew
   //--------------------------------------------------------------------------
   wire [18:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         // ---- multiplier front end: Booth PPs + 3 CSA levels -> (s,c) -------
         reg [16:0] sr [0:7];
         reg [16:0] cr [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_mul
            wire [7:0]  av  = aw[gi][gj];
            wire [11:0] eni = we[gi][gj];
            wire [16:0] a17 = {{9{av[7]}}, av};
            wire [16:0] a2  = {a17[15:0], 1'b0};

            wire [16:0] r [0:3];
            wire [3:0]  nv;
            for (gk = 0; gk < 4; gk = gk + 1) begin : g_booth
               wire one = eni[3*gk+0];
               wire two = eni[3*gk+1];
               wire neg = eni[3*gk+2];
               assign nv[gk] = neg;
               wire [16:0] ppk = (({17{one}} & a17) | ({17{two}} & a2))
                                 ^ {17{neg}};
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

            always @(posedge clk) begin
               if (rst) begin
                  sr[gi] <= 17'd0;
                  cr[gi] <= 17'd0;
               end
               else if (en) begin
                  sr[gi] <= t3[33:17];
                  cr[gi] <= t3[16:0];
               end
            end
         end

         // ---- carry-save accumulate chain ---------------------------------
         reg [18:0] ws [0:6];
         reg [18:0] wc [0:6];

         wire [37:0] a1 = csa19({{2{sr[0][16]}}, sr[0]}, {{2{cr[0][16]}}, cr[0]},
                                19'd0);
         wire [37:0] a1b = csa19({{2{sr[1][16]}}, sr[1]}, {{2{cr[1][16]}}, cr[1]},
                                19'd0);

         wire [37:0] b1 = csa19(ws[0], wc[0], {{2{sr[1][16]}}, sr[1]});
         wire [37:0] b2 = csa19(b1[37:19], b1[18:0], {{2{cr[1][16]}}, cr[1]});

         wire [37:0] d1 = csa19(ws[1], wc[1], {{2{sr[2][16]}}, sr[2]});
         wire [37:0] d2 = csa19(d1[37:19], d1[18:0], {{2{cr[2][16]}}, cr[2]});

         wire [37:0] e1 = csa19(ws[2], wc[2], {{2{sr[3][16]}}, sr[3]});
         wire [37:0] e2 = csa19(e1[37:19], e1[18:0], {{2{cr[3][16]}}, cr[3]});

         wire [37:0] f1 = csa19(ws[3], wc[3], {{2{sr[4][16]}}, sr[4]});
         wire [37:0] f2 = csa19(f1[37:19], f1[18:0], {{2{cr[4][16]}}, cr[4]});

         wire [37:0] g1 = csa19(ws[4], wc[4], {{2{sr[5][16]}}, sr[5]});
         wire [37:0] g2 = csa19(g1[37:19], g1[18:0], {{2{cr[5][16]}}, cr[5]});

         wire [37:0] h1 = csa19(ws[5], wc[5], {{2{sr[6][16]}}, sr[6]});
         wire [37:0] h2 = csa19(h1[37:19], h1[18:0], {{2{cr[6][16]}}, cr[6]});

         always @(posedge clk) begin
            if (rst) begin
               for (i = 0; i < 7; i = i + 1) begin
                  ws[i] <= 19'd0;
                  wc[i] <= 19'd0;
               end
            end
            else if (en) begin
               ws[0] <= a1[37:19];   wc[0] <= a1[18:0];
               ws[1] <= b2[37:19];   wc[1] <= b2[18:0];
               ws[2] <= d2[37:19];   wc[2] <= d2[18:0];
               ws[3] <= e2[37:19];   wc[3] <= e2[18:0];
               ws[4] <= f2[37:19];   wc[4] <= f2[18:0];
               ws[5] <= g2[37:19];   wc[5] <= g2[18:0];
               ws[6] <= h2[37:19];   wc[6] <= h2[18:0];
            end
         end

         // final stage: merge the last product and resolve
         wire [37:0] k1 = csa19(ws[6], wc[6], {{2{sr[7][16]}}, sr[7]});
         wire [37:0] k2 = csa19(k1[37:19], k1[18:0], {{2{cr[7][16]}}, cr[7]});
         wire [18:0] psum = ks19(k2[37:19], k2[18:0]);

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
