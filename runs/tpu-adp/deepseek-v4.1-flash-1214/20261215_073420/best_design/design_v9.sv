//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// v9: the product is kept in carry-save form (two 16-bit rows) and the final
// carry-propagate add is folded into the accumulate chain, so the multiplier
// path is only booth-encode + partial products + 3 CSA levels.
//
//   P_ij(v)  = a_ij(v) * w_ij(v)                 (combinational)
//   (s,c)_ij(u) = CS(P_ij(u-1))                  (registered)
//   psum_j(u) = sum_i P_ij(u-8+i)                (reference value)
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
   // per column: Booth carry-save products + accumulate chain + de-skew
   //--------------------------------------------------------------------------
   wire [18:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         // ---- products in carry-save form, registered ----------------------
         reg [15:0] sr [0:7];
         reg [15:0] cr [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_mul
            wire [7:0]  av  = aw[gi][gj];
            wire [7:0]  wv  = w[gi][gj];
            wire [15:0] a16 = {{8{av[7]}}, av};
            wire [15:0] a2  = {a16[14:0], 1'b0};

            wire [15:0] r [0:3];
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
               wire [15:0] ppk = (({16{one}} & a16) | ({16{two}} & a2))
                                 ^ {16{hi}};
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

         // ---- accumulate chain (carry-save folded in) ----------------------
         reg [15:0] s0d, c0d;
         reg [16:0] t1r, t2r;
         reg [17:0] t3r, t4r, t5r, t6r;

         // stage 1: two products (4 rows) -> 17 bit
         wire [31:0] a1 = csa16(s0d, c0d, sr[1]);
         wire [31:0] a2 = csa16(a1[31:16], a1[15:0], cr[1]);
         wire [16:0] n1 = {a2[31], a2[31:16]} + {a2[15], a2[15:0]};

         // stage 2: + product 2 (3 rows) -> 17 bit
         wire [31:0] b1 = csa16({1'b0, t1r}, {1'b0, sr[2]}, {1'b0, cr[2]});
         wire [16:0] n2 = b1[31:16] + b1[15:0];

         // stages 3..6: + product k -> 18 bit
         wire [31:0] c1 = csa16({1'b0, t2r}, {2'b0, sr[3]}, {2'b0, cr[3]});
         wire [17:0] n3 = c1[31:16] + c1[15:0];

         wire [31:0] d1 = csa16(t3r, {2'b0, sr[4]}, {2'b0, cr[4]});
         wire [17:0] n4 = d1[31:16] + d1[15:0];

         wire [31:0] e1 = csa16(t4r, {2'b0, sr[5]}, {2'b0, cr[5]});
         wire [17:0] n5 = e1[31:16] + e1[15:0];

         wire [31:0] f1 = csa16(t5r, {2'b0, sr[6]}, {2'b0, cr[6]});
         wire [17:0] n6 = f1[31:16] + f1[15:0];

         always @(posedge clk) begin
            if (rst) begin
               s0d <= 16'd0; c0d <= 16'd0;
               t1r <= 17'd0; t2r <= 17'd0;
               t3r <= 18'd0; t4r <= 18'd0; t5r <= 18'd0; t6r <= 18'd0;
            end
            else if (en) begin
               s0d <= sr[0]; c0d <= cr[0];
               t1r <= n1;
               t2r <= n2;
               t3r <= n3;
               t4r <= n4;
               t5r <= n5;
               t6r <= n6;
            end
         end

         // ---- final add (combinational) -----------------------------------
         wire [31:0] g1 = csa16({1'b0, t6r}, {2'b0, sr[7]}, {2'b0, cr[7]});
         wire [18:0] psum = g1[31:16] + g1[15:0];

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
