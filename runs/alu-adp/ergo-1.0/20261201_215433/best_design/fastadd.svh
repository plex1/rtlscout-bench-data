// Parallel-prefix (Kogge-Stone) carry-lookahead adder.
module cv32e40p_prefix_add #(parameter W = 32, parameter L = $clog2(W)) (
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    input  logic         cin,
    output logic [W-1:0] sum,
    output logic         cout
);
  logic [W-1:0] p, g;
  logic [W-1:0] ps [0:L];
  logic [W-1:0] gs [0:L];
  logic [W:0]   c;

  assign p = a ^ b;
  assign g = a & b;
  assign ps[0] = p;
  assign gs[0] = g;

  genvar l, i;
  generate
    for (l = 1; l <= L; l = l + 1) begin : g_level
      for (i = 0; i < W; i = i + 1) begin : g_bit
        if (i >= (1 << (l-1))) begin : g_prefix
          assign gs[l][i] = gs[l-1][i] | (ps[l-1][i] & gs[l-1][i-(1 << (l-1))]);
          assign ps[l][i] = ps[l-1][i] & ps[l-1][i-(1 << (l-1))];
        end else begin : g_pass
          assign gs[l][i] = gs[l-1][i];
          assign ps[l][i] = ps[l-1][i];
        end
      end
    end
    assign c[0] = cin;
    for (i = 0; i < W; i = i + 1) begin : g_carry
      assign c[i+1] = gs[L][i] | (ps[L][i] & cin);
    end
  endgenerate

  assign sum  = p ^ c[W-1:0];
  assign cout = c[W];
endmodule
