// V14: systolic array with carry-save accumulation (no carry-propagate adder
// inside the array).  Each PE stores the running partial sum as a (sum,carry)
// pair; the only carry-propagate add happens at the array output.
// 10 vectors + 1 sign-correction bit are reduced to 2 with 9 3:2 compressors
// in 5 levels (vs. mult + CPA + add in the conventional PE).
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

  function integer pwid(input integer n);
    case (n)
      1: pwid = 16;
      2: pwid = 17;
      3: pwid = 17;
      4: pwid = 18;
      5: pwid = 18;
      6: pwid = 18;
      7: pwid = 18;
      default: pwid = 19;
    endcase
  endfunction

  reg [511:0] wr;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (k = 1; k < 8; k = k + 1) wr[k*64 +: 64] <= wr[(k-1)*64 +: 64];
  end

  wire [63:0]  ain = a_valid ? a_data : 64'd0;
  reg  [895:0] ach;
  wire [511:0] tap;

  wire [8*8*19-1:0] pss, psc;

  genvar i, j, gk;
  generate
    for (i = 0; i < 8; i = i + 1) begin : g_row
      localparam PW = pwid(i+1);
      for (gk = 0; gk < 14; gk = gk + 1) begin : g_ch
        if (gk < i + 7) begin : g_a
          if (gk == 0) begin : g_in
            always @(posedge clk) if (en) ach[(i*14)*8 +: 8] <= ain[i*8 +: 8];
          end else begin : g_sh
            always @(posedge clk) if (en) ach[(i*14+gk)*8 +: 8] <= ach[(i*14+gk-1)*8 +: 8];
          end
        end
      end

      reg [8*PW-1:0] rs, rc;

      for (j = 0; j < 8; j = j + 1) begin : g_col
        if (i + j == 0) begin : g_t0
          assign tap[0 +: 8] = ain[7:0];
        end else begin : g_t
          assign tap[(i*8+j)*8 +: 8] = ach[(i*14+i+j-1)*8 +: 8];
        end

        wire [7:0]    av  = tap[(i*8+j)*8 +: 8];
        wire [7:0]    wv  = wr[(i*64 + j*8) +: 8];
        wire [PW-1:0] wsx = {{(PW-8){wv[7]}}, wv};

        wire [PW-1:0] q0 = av[0] ? wsx        : {PW{1'b0}};
        wire [PW-1:0] q1 = av[1] ? (wsx << 1) : {PW{1'b0}};
        wire [PW-1:0] q2 = av[2] ? (wsx << 2) : {PW{1'b0}};
        wire [PW-1:0] q3 = av[3] ? (wsx << 3) : {PW{1'b0}};
        wire [PW-1:0] q4 = av[4] ? (wsx << 4) : {PW{1'b0}};
        wire [PW-1:0] q5 = av[5] ? (wsx << 5) : {PW{1'b0}};
        wire [PW-1:0] q6 = av[6] ? (wsx << 6) : {PW{1'b0}};
        // a[7] has negative weight:  -a7*2^7*w  ==  a7*((~w)<<7) + a7*2^7
        wire [PW-1:0] q7 = av[7] ? { {(PW-15){~wv[7]}}, ~wv, 7'b0 }
                                 : {PW{1'b0}};
        wire [PW-1:0] vc = { {(PW-8){1'b0}}, av[7], 7'b0 };
        wire [PW-1:0] ps_in, pc_in;
        if (i == 0) begin : g_z
          assign ps_in = {PW{1'b0}};
          assign pc_in = {PW{1'b0}};
        end else begin : g_pv
          assign ps_in = pss[((i-1)*8+j)*19 +: PW];
          assign pc_in = psc[((i-1)*8+j)*19 +: PW];
        end

        // 11 vectors -> 2 with 9 3:2 compressors in 5 levels
        wire [PW-1:0] s0,c0,s1,c1,s2,c2,s3,c3,s4,c4,s5,c5,s6,c6,s7,c7,s8,c8;
        // L1 : (q0,q1,q2) (q3,q4,q5) (q6,q7,vc) -> 6   (+ps_in,pc_in = 8)
        assign s0 = q0^q1^q2; assign c0 = ((q0&q1)|(q0&q2)|(q1&q2))<<1;
        assign s1 = q3^q4^q5; assign c1 = ((q3&q4)|(q3&q5)|(q4&q5))<<1;
        assign s2 = q6^q7^vc; assign c2 = ((q6&q7)|(q6&vc)|(q7&vc))<<1;
        // L2 : (s0,c0,s1) (c1,s2,c2) -> 4   (+ps_in,pc_in = 6)
        assign s3 = s0^c0^s1; assign c3 = ((s0&c0)|(s0&s1)|(c0&s1))<<1;
        assign s4 = c1^s2^c2; assign c4 = ((c1&s2)|(c1&c2)|(s2&c2))<<1;
        // L3 : (s3,c3,s4) (c4,ps_in,pc_in) -> 4
        assign s5 = s3^c3^s4;     assign c5 = ((s3&c3)|(s3&s4)|(c3&s4))<<1;
        assign s6 = c4^ps_in^pc_in; assign c6 = ((c4&ps_in)|(c4&pc_in)|(ps_in&pc_in))<<1;
        // L4 : (s5,c5,s6) -> 3
        assign s7 = s5^c5^s6; assign c7 = ((s5&c5)|(s5&s6)|(c5&s6))<<1;
        // L5 : (s7,c7,c6) -> 2
        assign s8 = s7^c7^c6; assign c8 = ((s7&c7)|(s7&c6)|(c7&c6))<<1;

        always @(posedge clk) if (en) begin
          rs[j*PW +: PW] <= s8;
          rc[j*PW +: PW] <= c8;
        end
        assign pss[(i*8+j)*19 +: 19] = {{(19-PW){rs[j*PW+PW-1]}}, rs[j*PW +: PW]};
        assign psc[(i*8+j)*19 +: 19] = {{(19-PW){rc[j*PW+PW-1]}}, rc[j*PW +: PW]};
      end
    end
  endgenerate

  // bottom row: the only carry-propagate add, then de-skew
  wire [8*19-1:0] cbot;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_cpa
      assign cbot[j*19 +: 19] = pss[(7*8+j)*19 +: 19] + psc[(7*8+j)*19 +: 19];
    end
  endgenerate

  reg  [8*8*19-1:0] dch;
  wire [8*19-1:0]   cout;
  genvar kd;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_ds
      for (kd = 0; kd < 8; kd = kd + 1) begin : g_dk
        if (kd < 7 - j) begin : g_d
          if (kd == 0) begin : g_d0
            always @(posedge clk) if (en)
              dch[(j*8)*19 +: 19] <= cbot[j*19 +: 19];
          end else begin : g_dn
            always @(posedge clk) if (en)
              dch[(j*8+kd)*19 +: 19] <= dch[(j*8+kd-1)*19 +: 19];
          end
        end
      end
      if (j == 7) begin : g_c7
        assign cout[j*19 +: 19] = cbot[j*19 +: 19];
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
