// V8: systolic array (cycle-exact), with
//  - shared activation chains (63 x 8-bit regs instead of 77)
//  - narrow per-row accumulators (16..19 bits)
//  - PE datapath as a merged partial-product + 3:2 compressor tree with a
//    single carry-propagate adder (much shorter than mult-then-add)
//  - no resets on datapath registers (flushed by zeros)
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

  // signed partial products (a = sum a[k] 2^k, a[7] has negative weight)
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

  csa #(.W(W)) u10 (.x(p0), .y(p1), .z(p2), .s(s10), .c(c10));
  csa #(.W(W)) u11 (.x(p3), .y(p4), .z(p5), .s(s11), .c(c11));
  csa #(.W(W)) u12 (.x(p6), .y(p7), .z(pin),.s(s12), .c(c12));

  csa #(.W(W)) u20 (.x(s10), .y(c10), .z(s11), .s(s20), .c(c20));
  csa #(.W(W)) u21 (.x(c11), .y(s12), .z(c12), .s(s21), .c(c21));

  csa #(.W(W)) u30 (.x(s20), .y(c20), .z(s21), .s(s30), .c(c30));

  csa #(.W(W)) u40 (.x(s30), .y(c30), .z(c21), .s(s40), .c(c40));

  // final carry-propagate add, with carry-in = a[7]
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
  // acw[(i*8+k)*8 +: 8] holds A[*][i] delayed by (i+k) compute cycles.
  wire [63:0] ain = a_valid ? a_data : 64'd0;
  reg  [511:0] acr;
  wire [511:0] acw = {acr[511:8], ain[7:0]};
  integer ki, kk;
  always @(posedge clk) if (en) begin
    for (ki = 0; ki < 8; ki = ki + 1)
      for (kk = 1; kk < 8; kk = kk + 1)
        acr[(ki*8+kk)*8 +: 8] <= acw[(ki*8+kk-1)*8 +: 8];
    for (ki = 1; ki < 8; ki = ki + 1)
      acr[(ki*8)*8 +: 8] <= acw[((ki-1)*8)*8 +: 8];
  end

  // ---------------- PE array ----------------
  wire [8*8*19-1:0] ps;   // ps[(i*8+j)*19 +: 19] = psum leaving row i, column j

  genvar i, j;
  generate
    for (i = 0; i < 8; i = i + 1) begin : g_row
      localparam PW = pwid(i+1);
      for (j = 0; j < 8; j = j + 1) begin : g_col
        wire [PW-1:0] pin;
        if (i == 0) begin : g_z
          assign pin = {PW{1'b0}};
        end else begin : g_p
          assign pin = ps[((i-1)*8+j)*19 +: PW];
        end
        wire [PW-1:0] po;
        pe #(.W(PW)) u_pe (
          .clk(clk), .en(en),
          .a(acw[(i*8+j)*8 +: 8]),
          .w(wr[(i*64 + j*8) +: 8]),
          .pin(pin), .pout(po));
        assign ps[(i*8+j)*19 +: 19] = {{(19-PW){po[PW-1]}}, po};
      end
    end
  endgenerate

  // ---------------- output de-skew ----------------
  reg  [8*7*19-1:0] dch;
  wire [8*19-1:0]    cout;
  genvar kd;
  generate
    for (j = 0; j < 8; j = j + 1) begin : g_ds
      for (kd = 0; kd < 7; kd = kd + 1) begin : g_dk
        if (kd < 7 - j) begin : g_d
          if (kd == 0) begin : g_d0
            always @(posedge clk) if (en)
              dch[(j*7)*19 +: 19] <= ps[(7*8+j)*19 +: 19];
          end else begin : g_dn
            always @(posedge clk) if (en)
              dch[(j*7+kd)*19 +: 19] <= dch[(j*7+kd-1)*19 +: 19];
          end
        end
      end
      if (j == 7) begin : g_c7
        assign cout[j*19 +: 19] = ps[(7*8+j)*19 +: 19];
      end else begin : g_c
        assign cout[j*19 +: 19] = dch[(j*7+6-j)*19 +: 19];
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
