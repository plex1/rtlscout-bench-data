// V11: like V1 but the PE product+accumulate is expressed as one merged
// carry-save tree per row width, and the weight shift chain is a plain
// 8-deep chain.  Identical cycle behaviour to V1.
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
  wire en = ~w_valid;
  integer k;

  // ---------------- weight storage ----------------
  reg [511:0] wr;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (k = 1; k < 8; k = k + 1) wr[k*64 +: 64] <= wr[(k-1)*64 +: 64];
  end

  wire [63:0] ain = a_valid ? a_data : 64'd0;
  reg  [895:0] ach;
  wire [511:0] tap;
  wire [1215:0] ps;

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

      localparam PW = 16 + ((i == 0) ? 0 : (i == 1) ? 1 : (i < 4) ? 2 : 3);
      reg [8*PW-1:0] psr;

      for (j = 0; j < 8; j = j + 1) begin : g_col
        if (i + j == 0) begin : g_t0
          assign tap[0 +: 8] = ain[7:0];
        end else begin : g_t
          assign tap[(i*8+j)*8 +: 8] = ach[(i*14+i+j-1)*8 +: 8];
        end

        wire [7:0]  av = tap[(i*8+j)*8 +: 8];
        wire [7:0]  wv = wr[(i*64 + j*8) +: 8];
        wire [PW-1:0] wsx = {{(PW-8){wv[7]}}, wv};
        // merged partial products + previous psum, 3:2 reduced, one CPA
        wire [PW-1:0] q0 = av[0] ? wsx        : {PW{1'b0}};
        wire [PW-1:0] q1 = av[1] ? (wsx << 1) : {PW{1'b0}};
        wire [PW-1:0] q2 = av[2] ? (wsx << 2) : {PW{1'b0}};
        wire [PW-1:0] q3 = av[3] ? (wsx << 3) : {PW{1'b0}};
        wire [PW-1:0] q4 = av[4] ? (wsx << 4) : {PW{1'b0}};
        wire [PW-1:0] q5 = av[5] ? (wsx << 5) : {PW{1'b0}};
        wire [PW-1:0] q6 = av[6] ? (wsx << 6) : {PW{1'b0}};
        wire [PW-1:0] q7 = av[7] ? { {(PW-8){~wv[7]}}, ~wv, 7'b1111111 } : {PW{1'b0}};
        wire [PW-1:0] pv;
        if (i == 0) begin : g_z
          assign pv = {PW{1'b0}};
        end else begin : g_pv
          assign pv = ps[((i-1)*8+j)*19 +: PW];
        end

        // 9 -> 2 reduction (4 levels of 3:2)
        wire [PW-1:0] a0,a1,a2,a3,a4,a5,a6,a7,a8;
        wire [PW-1:0] s0,c0,s1,c1,s2,c2,s3,c3,s4,c4,s5,c5,s6,c6,s7,c7;
        wire [PW-1:0] t0,t1,t2,t3,t4,t5,t6,t7,t8,t9,t10,t11;
        assign a0=q0; assign a1=q1; assign a2=q2; assign a3=q3;
        assign a4=q4; assign a5=q5; assign a6=q6; assign a7=q7; assign a8=pv;
        // level 1: 9 -> 6
        assign s0 = a0^a1^a2;  assign c0 = ((a0&a1)|(a0&a2)|(a1&a2))<<1;
        assign s1 = a3^a4^a5;  assign c1 = ((a3&a4)|(a3&a5)|(a4&a5))<<1;
        assign s2 = a6^a7^a8;  assign c2 = ((a6&a7)|(a6&a8)|(a7&a8))<<1;
        // level 2: 6 -> 4
        assign s3 = s0^c0^s1;  assign c3 = ((s0&c0)|(s0&s1)|(c0&s1))<<1;
        assign s4 = c1^s2^c2;  assign c4 = ((c1&s2)|(c1&c2)|(s2&c2))<<1;
        // level 3: 4 -> 3
        assign s5 = s3^c3^s4;  assign c5 = ((s3&c3)|(s3&s4)|(c3&s4))<<1;
        // level 4: 3 -> 2
        assign s6 = s5^c5^c4;  assign c6 = ((s5&c5)|(s5&c4)|(c5&c4))<<1;
        wire [PW:0] fin = {s6, av[7]} + {c6, 1'b1};

        always @(posedge clk) if (en) psr[j*PW +: PW] <= fin[PW:1];
        if (PW == 19) begin : g_e19
          assign ps[(i*8+j)*19 +: 19] = psr[j*PW +: PW];
        end else begin : g_e
          assign ps[(i*8+j)*19 +: 19] =
              {{(19-PW){psr[j*PW+PW-1]}}, psr[j*PW +: PW]};
        end
      end
    end
  endgenerate

  // ---------------- output de-skew ----------------
  reg  [1215:0] dch;
  wire [151:0]  cout;
  genvar kd;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_ds
      for (kd = 0; kd < 7; kd = kd + 1) begin : g_dk
        if (kd < 7 - j) begin : g_d
          if (kd == 0) begin : g_d0
            always @(posedge clk) if (en) dch[(j*8)*19 +: 19] <= ps[(7*8+j)*19 +: 19];
          end else begin : g_dn
            always @(posedge clk) if (en)
              dch[(j*8+kd)*19 +: 19] <= dch[(j*8+kd-1)*19 +: 19];
          end
        end
      end
      if (j == 7) begin : g_c7
        assign cout[j*19 +: 19] = ps[(7*8+j)*19 +: 19];
      end else begin : g_c
        assign cout[j*19 +: 19] = dch[(j*8+6-j)*19 +: 19];
      end
      assign c_data[j*32 +: 32] = {{13{cout[j*19+18]}}, cout[j*19 +: 19]};
    end
  endgenerate

  reg [LAT-1:0] vp;
  always @(posedge clk) begin
    if (rst) vp <= {LAT{1'b0}};
    else if (en) vp <= {vp[LAT-2:0], a_valid};
  end
  assign c_valid = vp[LAT-1];

endmodule
