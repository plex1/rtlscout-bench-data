// V9: systolic array (cycle-exact), shared activation chains (63 regs),
// narrow per-row accumulators, CSA-tree PE datapath.
module csa #(parameter W = 19) (
  input  [W-1:0] x, y, z,
  output [W-1:0] s, c
);
  assign s = x ^ y ^ z;
  assign c = ((x & y) | (x & z) | (y & z)) << 1;
endmodule

module pe #(parameter W = 19) (
  input              clk,
  input              en,
  input      [7:0]   a,
  input      [7:0]   w,
  input      [W-1:0] pin,
  output reg [W-1:0] pout
);
  wire [W-1:0] wsx = {{(W-8){w[7]}}, w};

  wire [W-1:0] p0 = a[0] ? wsx        : {W{1'b0}};
  wire [W-1:0] p1 = a[1] ? (wsx << 1) : {W{1'b0}};
  wire [W-1:0] p2 = a[2] ? (wsx << 2) : {W{1'b0}};
  wire [W-1:0] p3 = a[3] ? (wsx << 3) : {W{1'b0}};
  wire [W-1:0] p4 = a[4] ? (wsx << 4) : {W{1'b0}};
  wire [W-1:0] p5 = a[5] ? (wsx << 5) : {W{1'b0}};
  wire [W-1:0] p6 = a[6] ? (wsx << 6) : {W{1'b0}};
  wire [W-1:0] p7 = a[7] ? { {(W-8){~w[7]}}, ~w, 7'b1111111 } : {W{1'b0}};

  wire [W-1:0] s10, c10, s11, c11, s12, c12;
  wire [W-1:0] s20, c20, s21, c21;
  wire [W-1:0] s30, c30;
  wire [W-1:0] s40, c40;

  csa #(.W(W)) u10 (.x(p0),  .y(p1),  .z(p2),  .s(s10), .c(c10));
  csa #(.W(W)) u11 (.x(p3),  .y(p4),  .z(p5),  .s(s11), .c(c11));
  csa #(.W(W)) u12 (.x(p6),  .y(p7),  .z(pin), .s(s12), .c(c12));

  csa #(.W(W)) u20 (.x(s10), .y(c10), .z(s11), .s(s20), .c(c20));
  csa #(.W(W)) u21 (.x(c11), .y(s12), .z(c12), .s(s21), .c(c21));

  csa #(.W(W)) u30 (.x(s20), .y(c20), .z(s21), .s(s30), .c(c30));

  csa #(.W(W)) u40 (.x(s30), .y(c30), .z(c21), .s(s40), .c(c40));

  // final carry-propagate add; the a[7] correction term enters as carry-in
  wire [W:0] fin = {s40, a[7]} + {c40, 1'b1};

  always @(posedge clk) if (en) pout <= fin[W:1];
endmodule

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
  wire en = ~w_valid;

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

  // ---------------- weight storage: stage i holds row i of B ----------------
  reg [511:0] wr;
  integer kw;
  always @(posedge clk) if (w_valid) begin
    wr[63:0] <= w_data;
    for (kw = 1; kw < 8; kw = kw + 1) wr[kw*64 +: 64] <= wr[(kw-1)*64 +: 64];
  end

  // ---------------- activation chains ----------------
  // ach[(i*14+k)*8 +: 8] = A[*][i] delayed by (k+1) compute cycles.
  wire [63:0]  ain = a_valid ? a_data : 64'd0;
  reg  [895:0] ach;      // 8 rows x 14 slots x 8 bits (only i+7 slots used)
  wire [511:0] tap;      // 64 x 8 : activation seen by PE(i,j)

  // ---------------- PE array ----------------
  wire [8*8*19-1:0] ps;   // ps[(i*8+j)*19 +: 19] = psum leaving row i, column j

  genvar i, j, gk;
  generate
    for (i = 0; i < 8; i = i + 1) begin : g_row
      localparam PW = pwid(i+1);
      for (gk = 0; gk < 14; gk = gk + 1) begin : g_ch
        if (gk < i + 7) begin : g_a
          if (gk == 0) begin : g_in
            always @(posedge clk) if (en) ach[(i*14)*8 +: 8] <= ain[i*8 +: 8];
          end else begin : g_sh
            always @(posedge clk) if (en)
              ach[(i*14+gk)*8 +: 8] <= ach[(i*14+gk-1)*8 +: 8];
          end
        end
      end

      for (j = 0; j < 8; j = j + 1) begin : g_col
        if (i + j == 0) begin : g_t0
          assign tap[0 +: 8] = ain[7:0];
        end else begin : g_t
          assign tap[(i*8+j)*8 +: 8] = ach[(i*14+i+j-1)*8 +: 8];
        end

        wire [PW-1:0] pin;
        if (i == 0) begin : g_z
          assign pin = {PW{1'b0}};
        end else begin : g_p
          assign pin = ps[((i-1)*8+j)*19 +: PW];
        end
        wire [PW-1:0] po;
        pe #(.W(PW)) u_pe (
          .clk(clk), .en(en),
          .a(tap[(i*8+j)*8 +: 8]),
          .w(wr[(i*64 + j*8) +: 8]),
          .pin(pin), .pout(po));
        assign ps[(i*8+j)*19 +: 19] = {{(19-PW){po[PW-1]}}, po};
      end
    end
  endgenerate

  // ---------------- output de-skew ----------------
  reg  [8*8*19-1:0] dch;
  wire [8*19-1:0]   cout;
  genvar kd;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_ds
      for (kd = 0; kd < 8; kd = kd + 1) begin : g_dk
        if (kd < 7 - j) begin : g_d
          if (kd == 0) begin : g_d0
            always @(posedge clk) if (en)
              dch[(j*8)*19 +: 19] <= ps[(7*8+j)*19 +: 19];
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

  // ---------------- valid pipeline ----------------
  reg [14:0] vp;
  always @(posedge clk) begin
    if (rst) vp <= 15'd0;
    else if (en) vp <= {vp[13:0], a_valid};
  end
  assign c_valid = vp[14];

endmodule
