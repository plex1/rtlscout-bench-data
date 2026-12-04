// V10: V1 systolic array with a latch-based clock gate for the datapath
// registers (replaces ~2700 enable muxes).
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

  // ---------------- clock gating ----------------
  // en_l is transparent while clk is low and holds while clk is high, so
  // gclk = clk & en_l is a glitch-free gated clock that stops during weight
  // loads (the array must not advance while w_valid is high).
  reg en_l;
  always @* begin
    if (!clk) en_l = ~w_valid;
  end
  wire gclk = clk & en_l;

  // weight load clock: active only while w_valid is high
  reg ld_l;
  always @* begin
    if (!clk) ld_l = w_valid;
  end
  wire lclk = clk & ld_l;

  // ---------------- weight storage: stage i holds row i of B ----------------
  reg [511:0] wr;
  integer kw;
  always @(posedge lclk) begin
    wr[63:0] <= w_data;
    for (kw = 1; kw < 8; kw = kw + 1) wr[kw*64 +: 64] <= wr[(kw-1)*64 +: 64];
  end

  // ---------------- activation chains ----------------
  wire [63:0]  ain = a_valid ? a_data : 64'd0;
  reg  [895:0] ach;
  wire [511:0] tap;
  wire [1215:0] ps;

  genvar i, j, gk;
  generate
    for (i = 0; i < 8; i = i + 1) begin : g_row
      for (gk = 0; gk < 14; gk = gk + 1) begin : g_ch
        if (gk < i + 7) begin : g_a
          if (gk == 0) begin : g_in
            always @(posedge gclk) ach[(i*14)*8 +: 8] <= ain[i*8 +: 8];
          end else begin : g_sh
            always @(posedge gclk)
              ach[(i*14+gk)*8 +: 8] <= ach[(i*14+gk-1)*8 +: 8];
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

        wire signed [15:0] pr = $signed(tap[(i*8+j)*8 +: 8]) *
                                $signed(wr[(i*64 + j*8) +: 8]);
        if (i == 0) begin : g_p0
          always @(posedge gclk) psr[j*PW +: PW] <= pr;
        end else begin : g_p
          wire [PW-1:0] prev = ps[((i-1)*8+j)*19 +: PW];
          always @(posedge gclk)
            psr[j*PW +: PW] <= prev + {{(PW-16){pr[15]}}, pr};
        end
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
            always @(posedge gclk)
              dch[(j*8)*19 +: 19] <= ps[(7*8+j)*19 +: 19];
          end else begin : g_dn
            always @(posedge gclk)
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
  reg [LAT-1:0] vp;
  always @(posedge gclk) begin
    if (rst) vp <= {LAT{1'b0}};
    else vp <= {vp[LAT-2:0], a_valid};
  end
  assign c_valid = vp[LAT-1];

endmodule
