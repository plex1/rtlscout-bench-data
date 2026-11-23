// scratch: ks_adder_p2 unit test
module ks_adder_p2 #(
    parameter int unsigned W = 20,
    parameter int unsigned L = 5
)(
    input logic [W-1:0] a,
    input logic [W-1:0] b,
    output logic [W-1:0] s
);
    logic [W-1:0] g [0:L];
    logic [W-1:0] p [0:L];
    generate
        genvar j;
        for (j = 0; j < W; j++) begin : g_init
            if (j == 1) begin : g_inj
                assign g[0][j] = a[j] | b[j];
                assign p[0][j] = ~(a[j] ^ b[j]);
            end else begin : g_norm
                assign g[0][j] = a[j] & b[j];
                assign p[0][j] = a[j] ^ b[j];
            end
        end
        genvar l, i;
        for (l = 1; l <= L; l++) begin : g_levels
            for (i = 0; i < W; i++) begin : g_bits
                if (i >= (1 << (l-1))) begin : g_has
                    assign g[l][i] = g[l-1][i] | (p[l-1][i] & g[l-1][i-(1<<(l-1))]);
                    assign p[l][i] = p[l-1][i] & p[l-1][i-(1<<(l-1))];
                end else begin : g_no
                    assign g[l][i] = g[l-1][i];
                    assign p[l][i] = p[l-1][i];
                end
            end
        end
        for (i = 0; i < W; i++) begin : g_sum
            if (i == 0) begin : g_lsb
                assign s[i] = p[0][i];
            end else begin : g_rest
                assign s[i] = p[0][i] ^ g[L][i-1];
            end
        end
    endgenerate
endmodule

module tb;
  logic [19:0] a, b, s;
  ks_adder_p2 #(.W(20)) dut(.a(a), .b(b), .s(s));
  int errors = 0;
  initial begin
    for (int t = 0; t < 200000; t++) begin
      a = $urandom & 20'hFFFFF;
      b = $urandom & 20'hFFFFF;
      #1;
      if (s !== ((a + b + 2) & 20'hFFFFF)) begin
        if (errors < 5) $display("ERR a=%h b=%h s=%h exp=%h", a, b, s, (a+b+2)&20'hFFFFF);
        errors++;
      end
    end
    // exhaustive small
    for (int ia = 0; ia < 64; ia++)
      for (int ib = 0; ib < 64; ib++) begin
        a = ia; b = ib; #1;
        if (s !== ((a + b + 2) & 20'hFFFFF)) errors++;
      end
    $display("DONE errors=%0d", errors);
    $finish;
  end
endmodule
