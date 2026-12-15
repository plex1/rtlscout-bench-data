//#############################################################################
// Weight-stationary systolic matrix-multiply tile (TPU MXU), cycle accurate.
//
// Same operand/weight pairing as the reference (PE(i,j) uses activation row i
// delayed i+j compute cycles, so mid-stream weight reloads match exactly), but
// the multiply and the accumulate are in different pipeline stages:
//
//   prod_ij(u) = a_ij(u) * w_ij(u)        (combinational)
//   q_ij(u+1)  = prod_ij(u)               (product register)
//
// Required bottom-of-column value: P[7][j](t) = sum_i q_i(t-7+i), built as
//   q0d    = q_0 delayed 1
//   s1     = q0d + q_1
//   s_k    = s_{k-1} + q_k          (k = 2..6)
//   P[7][j]= s6 + q_7               (combinational)
// => the only long combinational path is the multiplier.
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

   genvar gi, gj;
   integer i, j;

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
   // activation gating + row skew (i regs) + column delay chain (7 regs)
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
   // per column: product registers + aligned accumulate chain + de-skew
   //--------------------------------------------------------------------------
   wire [18:0] ccol [0:7];

   generate
      for (gj = 0; gj < 8; gj = gj + 1) begin : g_col

         // registered products
         reg signed [15:0] q [0:7];
         for (gi = 0; gi < 8; gi = gi + 1) begin : g_mul
            wire signed [7:0]  av = aw[gi][gj];
            wire signed [7:0]  wv = w[gi][gj];
            wire signed [15:0] pr = av * wv;
            always @(posedge clk) begin
               if (rst)     q[gi] <= 16'sd0;
               else if (en) q[gi] <= pr;
            end
         end

         reg signed [15:0] q0d;     // q[0] delayed one cycle
         reg signed [16:0] s1, s2;  // 2, 3 products
         reg signed [17:0] s3, s4, s5, s6;  // 4,5,6,7 products
         always @(posedge clk) begin
            if (rst) begin
               q0d <= 16'sd0;
               s1  <= 17'sd0; s2 <= 17'sd0;
               s3  <= 18'sd0; s4 <= 18'sd0; s5 <= 18'sd0; s6 <= 18'sd0;
            end
            else if (en) begin
               q0d <= q[0];
               s1  <= {q0d[15], q0d}   + {q[1][15], q[1]};
               s2  <= {s1[16], s1}     + {{2{q[2][15]}}, q[2]};
               s3  <= {s2[16], s2}     + {{2{q[3][15]}}, q[3]};
               s4  <= {s3[17], s3}     + {{2{q[4][15]}}, q[4]};
               s5  <= {s4[17], s4}     + {{2{q[5][15]}}, q[5]};
               s6  <= {s5[17], s5}     + {{2{q[6][15]}}, q[6]};
            end
         end

         wire signed [18:0] psum = {s6[17], s6} + {{3{q[7][15]}}, q[7]};

         // output de-skew: column j delayed (7-j) compute cycles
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
