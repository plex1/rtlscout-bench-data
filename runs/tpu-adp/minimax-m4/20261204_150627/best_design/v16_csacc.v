// V16: systolic array with carry-save accumulation.
// Each PE keeps the running partial sum as a (sum,carry) pair in 19-bit
// modular arithmetic (the true value fits in 19 signed bits, so all the
// reduction can be done mod 2^19).  The only carry-propagate adder is at the
// array output, which shortens the critical path from
//   mult + CPA + add  ->  partial-product reduce + 5 CSA levels.
// 11 vectors (8 partial products + sign correction + ps_in + pc_in) are
// reduced with 9 3:2 compressors in 5 levels.
module tpu (
  input clk,
  input rst,
  input w_valid,
  input [63:0] w_data,
  input a_valid,
  input [63:0] a_data,
  output c_valid,
  output [255:0] c_data
);
  localparam LAT = 15;
  localparam W   = 19;      // modular width of the carry-save accumulation
  wire en = ~w_valid;
  integer k;

  reg [511:0] wr;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (k = 1; k < 8; k = k + 1) wr[k*64 +: 64] <= wr[(k-1)*64 +: 64];
  end

  wire [63:0]  ain = a_valid ? a_data : 64'd0;
  reg  [895:0] ach;
  wire [511:0] tap;

  wire [8*8*W-1:0] pss, psc;   // carry-save partial sums, row i / column j

  genvar i, j, gk;
  generate
    for (i = 0; i < 8; i = i + 1) begin : g_row
      for (gk = 0; gk < 14; gk = gk + 1) begin : g_ch
        if (gk < i + 7) begin : g_a
          if (gk == 0) begin : g_in
            always @(posedge clk) if (en) ach[(i*14)*8 +: 8] <= ain[i*8 +: 8];
          end else begin : g_sh
            always @(posedge clk) if (en) ach[(i*14+gk)*8 +: 8] <= ach[(i*14+gk-1)*8 +: 8];
          end
        end
      end

      reg [8*W-1:0] rs, rc;

      for (j = 0; j < 8; j = j + 1) begin : g_col
        if (i + j == 0) begin : g_t0
          assign tap[0 +: 8] = ain[7:0];
        end else begin : g_t
          assign tap[(i*8+j)*8 +: 8] = ach[(i*14+i+j-1)*8 +: 8];
        end

        wire [7:0]   av  = tap[(i*8+j)*8 +: 8];
        wire [7:0]   wv  = wr[(i*64 + j*8) +: 8];
        wire [W-1:0] wsx = {{(W-8){wv[7]}}, wv};

        // signed partial products, all truncated to W bits (mod 2^19)
        wire [W-1:0] q0 = av[0] ? wsx        : {W{1'b0}};
        wire [W-1:0] q1 = av[1] ? (wsx << 1) : {W{1'b0}};
        wire [W-1:0] q2 = av[2] ? (wsx << 2) : {W{1'b0}};
        wire [W-1:0] q3 = av[3] ? (wsx << 3) : {W{1'b0}};
        wire [W-1:0] q4 = av[4] ? (wsx << 4) : {W{1'b0}};
        wire [W-1:0] q5 = av[5] ? (wsx << 5) : {W{1'b0}};
        wire [W-1:0] q6 = av[6] ? (wsx << 6) : {W{1'b0}};
        // a[7] has negative weight:  -a7*2^7*w  ==  a7*((~w)<<7) + a7*2^7
        wire [W-1:0] q7 = av[7] ? { {(W-15){~wv[7]}}, ~wv, 7'b0 } : {W{1'b0}};
        wire [W-1:0] vc = { {(W-8){1'b0}}, av[7], 7'b0 };

        wire [W-1:0] ps_in, pc_in;
        if (i == 0) begin : g_z
          assign ps_in = {W{1'b0}};
          assign pc_in = {W{1'b0}};
        end else begin : g_pv
          assign ps_in = pss[((i-1)*8+j)*W +: W];
          assign pc_in = psc[((i-1)*8+j)*W +: W];
        end

        // 11 vectors -> 2 with 9 3:2 compressors in 5 levels
        wire [W-1:0] s0,c0,s1,c1,s2,c2,s3,c3,s4,c4,s5,c5,s6,c6,s7,c7,s8,c8;
        assign s0 = q0^q1^q2; assign c0 = ((q0&q1)|(q0&q2)|(q1&q2))<<1;
        assign s1 = q3^q4^q5; assign c1 = ((q3&q4)|(q3&q5)|(q4&q5))<<1;
        assign s2 = q6^q7^vc; assign c2 = ((q6&q7)|(q6&vc)|(q7&vc))<<1;
        assign s3 = s0^c0^s1; assign c3 = ((s0&c0)|(s0&s1)|(c0&s1))<<1;
        assign s4 = c1^s2^c2; assign c4 = ((c1&s2)|(c1&c2)|(s2&c2))<<1;
        assign s5 = s3^c3^s4; assign c5 = ((s3&c3)|(s3&s4)|(c3&s4))<<1;
        assign s6 = c4^ps_in^pc_in;
        assign c6 = ((c4&ps_in)|(c4&pc_in)|(ps_in&pc_in))<<1;
        assign s7 = s5^c5^s6; assign c7 = ((s5&c5)|(s5&s6)|(c5&s6))<<1;
        assign s8 = s7^c7^c6; assign c8 = ((s7&c7)|(s7&c6)|(c7&c6))<<1;

        always @(posedge clk) if (en) begin
          rs[j*W +: W] <= s8;
          rc[j*W +: W] <= c8;
        end
        assign pss[(i*8+j)*W +: W] = rs[j*W +: W];
        assign psc[(i*8+j)*W +: W] = rc[j*W +: W];
      end
    end
  endgenerate

  // bottom row: the only carry-propagate add, then de-skew
  wire [8*W-1:0] cbot;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_cpa
      assign cbot[j*W +: W] = pss[(7*8+j)*W +: W] + psc[(7*8+j)*W +: W];
    end
  endgenerate

  reg  [8*8*W-1:0] dch;
  wire [8*W-1:0]   cout;
  genvar kd;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_ds
      for (kd = 0; kd < 8; kd = kd + 1) begin : g_dk
        if (kd < 7 - j) begin : g_d
          if (kd == 0) begin : g_d0
            always @(posedge clk) if (en)
              dch[(j*8)*W +: W] <= cbot[j*W +: W];
          end else begin : g_dn
            always @(posedge clk) if (en)
              dch[(j*8+kd)*W +: W] <= dch[(j*8+kd-1)*W +: W];
          end
        end
      end
      if (j == 7) begin : g_c7
        assign cout[j*W +: W] = cbot[j*W +: W];
      end else begin : g_c
        assign cout[j*W +: W] = dch[(j*8+6-j)*W +: W];
      end
      assign c_data[j*32 +: 32] = {{13{cout[j*W+W-1]}}, cout[j*W +: W]};
    end
  endgenerate

  reg [LAT-1:0] vp;
  always @(posedge clk) begin
    if (rst) vp <= {LAT{1'b0}};
    else if (en) vp <= {vp[LAT-2:0], a_valid};
  end
  assign c_valid = vp[LAT-1];

endmodule
