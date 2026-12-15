// ===========================================================================
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// v17: v15 structure (pre-encoded Booth weights, carry-save product register,
// aligned accumulate chain, output de-skew) with explicit Kogge-Stone prefix
// adders in the accumulate chain.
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
   // Kogge-Stone prefix adders
   //--------------------------------------------------------------------------
   function automatic [15:0] ks16 (input [15:0] x, input [15:0] y);
      reg [15:0] g0, p0, g1, p1, g2, p2, g3, p3, g4;
      begin
         p0 = x ^ y;
         g0 = x & y;
         g1 = g0 | (p0 & {g0[14:0], 1'b0});
         p1 = p0 & {p0[14:0], 1'b0};
         g2 = g1 | (p1 & {g1[13:0], 2'b0});
         p2 = p1 & {p1[13:0], 2'b0};
         g3 = g2 | (p2 & {g2[11:0], 4'b0});
         p3 = p2 & {p2[11:0], 4'b0};
         g4 = g3 | (p3 & {g3[7:0], 8'b0});
         ks16 = p0 ^ {g4[14:0], 1'b0};
      end
   endfunction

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
   // 3:2 compressor on 16-bit rows
   //--------------------------------------------------------------------------
   function automatic [31:0] csa16 (input [15:0] x, input [15:0] y,
                                    input [15:0] z);
      reg [15:0] s, c;
      begin
         s = x ^ y ^ z;
         c = ((x & y) | (x & z) | (y & z)) << 1;
         csa16 = {s, c};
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
   // per column: Booth carry-save products + resolve + accumulate + de-skew
   //--------------------------------------------------------------------------
   wire [18:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         reg [15:0] sr [0:7];
         reg [15:0] cr [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_mul
            wire [7:0]  av  = aw[gi][gj];
            wire [11:0] eni = we[gi][gj];
            wire [15:0] a16 = {{8{av[7]}}, av};
            wire [15:0] a2  = {a16[14:0], 1'b0};

            wire [15:0] r [0:3];
            wire [3:0]  nv;
            for (gk = 0; gk < 4; gk = gk + 1) begin : g_booth
               wire one = eni[3*gk+0];
               wire two = eni[3*gk+1];
               wire neg = eni[3*gk+2];
               assign nv[gk] = neg;
               wire [15:0] ppk = (({16{one}} & a16) | ({16{two}} & a2))
                                 ^ {16{neg}};
               if (gk == 0) begin : g_r0
                  assign r[0] = ppk;
               end
               else begin : g_rn
                  assign r[gk] = ppk << (2*gk);
               end
            end

            wire [15:0] rc = {9'd0, nv[3], 1'b0, nv[2], 1'b0, nv[1], 1'b0, nv[0]};

            wire [31:0] t1 = csa16(r[0], r[1], r[2]);
            wire [31:0] t2 = csa16(t1[31:16], t1[15:0], r[3]);
            wire [31:0] t3 = csa16(t2[31:16], t2[15:0], rc);

            always @(posedge clk) begin
               if (rst) begin
                  sr[gi] <= 16'd0;
                  cr[gi] <= 16'd0;
               end
               else if (en) begin
                  sr[gi] <= t3[31:16];
                  cr[gi] <= t3[15:0];
               end
            end
         end

         // resolve products
         wire [15:0] p [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_res
            assign p[gi] = ks16(sr[gi], cr[gi]);
         end

         // accumulate chain with prefix adders
         reg [15:0] q0d;
         reg [16:0] s1a, s2a;
         reg [17:0] s3a, s4a, s5a, s6a;

         wire [18:0] e0  = {{3{q0d[15]}}, q0d};
         wire [18:0] e1  = {{3{p[1][15]}}, p[1]};
         wire [18:0] es1 = {{2{s1a[16]}}, s1a};
         wire [18:0] e2  = {{3{p[2][15]}}, p[2]};
         wire [18:0] es2 = {{2{s2a[16]}}, s2a};
         wire [18:0] e3  = {{3{p[3][15]}}, p[3]};
         wire [18:0] es3 = {{1{s3a[17]}}, s3a};
         wire [18:0] e4  = {{3{p[4][15]}}, p[4]};
         wire [18:0] es4 = {{1{s4a[17]}}, s4a};
         wire [18:0] e5  = {{3{p[5][15]}}, p[5]};
         wire [18:0] es5 = {{1{s5a[17]}}, s5a};
         wire [18:0] e6  = {{3{p[6][15]}}, p[6]};
         wire [18:0] es6 = {{1{s6a[17]}}, s6a};
         wire [18:0] e7  = {{3{p[7][15]}}, p[7]};

         wire [18:0] n1 = ks19(e0, e1);
         wire [18:0] n2 = ks19(es1, e2);
         wire [18:0] n3 = ks19(es2, e3);
         wire [18:0] n4 = ks19(es3, e4);
         wire [18:0] n5 = ks19(es4, e5);
         wire [18:0] n6 = ks19(es5, e6);

         always @(posedge clk) begin
            if (rst) begin
               q0d <= 16'd0;
               s1a <= 17'd0; s2a <= 17'd0;
               s3a <= 18'd0; s4a <= 18'd0; s5a <= 18'd0; s6a <= 18'd0;
            end
            else if (en) begin
               q0d <= p[0];
               s1a <= n1[16:0];
               s2a <= n2[16:0];
               s3a <= n3[17:0];
               s4a <= n4[17:0];
               s5a <= n5[17:0];
               s6a <= n6[17:0];
            end
         end

         wire [18:0] psum = ks19(es6, e7);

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
