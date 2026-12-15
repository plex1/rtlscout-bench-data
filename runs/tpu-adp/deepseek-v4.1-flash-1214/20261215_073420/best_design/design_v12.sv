//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// v12: v11 (pre-encoded Booth weights shifted down the column, 16-bit product
// multiplier, product register, aligned accumulate chain, output de-skew) with
// a carry-select final adder in the multiplier instead of the prefix adder.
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
   // 16-bit carry-select adder (4 x 4-bit blocks)
   //--------------------------------------------------------------------------
   function automatic [15:0] add16 (input [15:0] x, input [15:0] y);
      reg [4:0] b0, b1, b2, b3, d0, d1, d2, d3;
      reg [3:0] c;
      begin
         b0 = {1'b0, x[3:0]}   + {1'b0, y[3:0]};
         d0 = {1'b0, x[3:0]}   + {1'b0, y[3:0]}   + 5'd1;
         b1 = {1'b0, x[7:4]}   + {1'b0, y[7:4]};
         d1 = {1'b0, x[7:4]}   + {1'b0, y[7:4]}   + 5'd1;
         b2 = {1'b0, x[11:8]}  + {1'b0, y[11:8]};
         d2 = {1'b0, x[11:8]}  + {1'b0, y[11:8]}  + 5'd1;
         b3 = {1'b0, x[15:12]} + {1'b0, y[15:12]};
         d3 = {1'b0, x[15:12]} + {1'b0, y[15:12]} + 5'd1;
         c[0] = 1'b0;
         c[1] = b0[4];
         c[2] = c[1] ? d1[4] : b1[4];
         c[3] = c[2] ? d2[4] : b2[4];
         add16[3:0]   = c[0] ? d0[3:0] : b0[3:0];
         add16[7:4]   = c[1] ? d1[3:0] : b1[3:0];
         add16[11:8]  = c[2] ? d2[3:0] : b2[3:0];
         add16[15:12] = c[3] ? d3[3:0] : b3[3:0];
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
   // per column: Booth products + aligned accumulate chain + de-skew
   //--------------------------------------------------------------------------
   wire [18:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         reg signed [15:0] q [0:7];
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
            wire [15:0] pr = add16(t3[31:16], t3[15:0]);

            always @(posedge clk) begin
               if (rst)     q[gi] <= 16'sd0;
               else if (en) q[gi] <= pr;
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
