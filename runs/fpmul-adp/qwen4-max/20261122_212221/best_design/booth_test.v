module booth_mul (ma, mb, prod);
  input [10:0] ma, mb;
  output [21:0] prod;
  wire [12:0] mbx = {2'b0, mb};
  wire [11:0] max = {1'b0, ma};
  wire [5:0] one, two, neg;
  genvar gi;
  generate
    for (gi = 0; gi < 6; gi = gi + 1) begin : g_booth
      wire [2:0] b3 = mbx[2*gi+2 : 2*gi];
      assign one[gi] = (b3 == 3'd1) | (b3 == 3'd2) | (b3 == 3'd5) | (b3 == 3'd6);
      assign two[gi] = (b3 == 3'd3) | (b3 == 3'd4);
      assign neg[gi] = b3[2] & ~(&b3[1:0]);
    end
  endgenerate
  wire [11:0] mag [0:5];
  generate
    for (gi = 0; gi < 6; gi = gi + 1) begin : g_mag
      assign mag[gi] = (max & {12{one[gi]}}) | ({max[10:0], 1'b0} & {12{two[gi]}});
    end
  endgenerate
  wire [21:0] r0 = {{10{neg[0]}}, mag[0] ^ {12{neg[0]}}};
  wire [21:0] r1 = {{8{neg[1]}},  mag[1] ^ {12{neg[1]}}, neg[0], 1'b0};
  wire [21:0] r2 = {{6{neg[2]}},  mag[2] ^ {12{neg[2]}}, neg[1], 3'b0};
  wire [21:0] r3 = {{4{neg[3]}},  mag[3] ^ {12{neg[3]}}, neg[2], 5'b0};
  wire [21:0] r4 = {{2{neg[4]}},  mag[4] ^ {12{neg[4]}}, neg[3], 7'b0};
  wire [21:0] r5 = {mag[5], neg[4], 9'b0};
  assign prod = r0 + r1 + r2 + r3 + r4 + r5;
endmodule

module tb_booth;
  reg [10:0] ma, mb;
  wire [21:0] prod;
  booth_mul dut (ma, mb, prod);
  integer x, y, errs;
  initial begin
    errs = 0;
    for (x = 0; x < 2048; x = x + 1)
      for (y = 0; y < 2048; y = y + 1) begin
        ma = x; mb = y; #1;
        if (prod !== x*y) begin
          if (errs < 10) $display("ERR %0d %0d got %0d want %0d", x, y, prod, x*y);
          errs = errs + 1;
        end
      end
    $display("booth errors=%0d", errs);
    if (errs == 0) $display("BOOTH PASS");
    $finish;
  end
endmodule
