module tb_dbg;
  // check the incrementer semantics in isolation vs. +
  logic [10:0] m;
  logic r;
  logic [10:0] q1, q2, q4, q8, cin;
  logic [9:0] frac;
  logic [11:0] gold;
  int errs = 0;
  initial begin
    for (int i = 0; i < 2048; i++) begin
      for (int j = 0; j < 2; j++) begin
        m = i[10:0]; r = j[0];
        q1 = m  & {m[9:0],  1'b1};
        q2 = q1 & {q1[8:0], 2'b11};
        q4 = q2 & {q2[6:0], 4'hF};
        q8 = q4 & {q4[2:0], 8'hFF};
        cin = r ? q8 : 11'd0;
        frac = m[9:0] ^ cin[9:0];
        gold = {1'b0, m} + {11'b0, r};
        if ({1'b0, cin[10], frac} !== gold) begin
          if (errs < 5) $display("MISMATCH m=%0d r=%0d cin=%b frac=%0d gold=%0d", m, r, cin, frac, gold);
          errs++;
        end
      end
    end
    $display("errs=%0d", errs);
  end
endmodule
