// Parallel-prefix adder (Kogge-Stone), W bits, carry-in.
module pp_add #(parameter W = 32) (
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    input  logic         cin,
    output logic [W-1:0] sum,
    output logic         cout
);
  localparam L = $clog2(W);
  logic [W-1:0] p, g;
  logic [W-1:0] pl [0:L];
  logic [W-1:0] gl [0:L];
  logic [W:0] c;
  assign p = a ^ b;
  assign g = a & b;
  assign pl[0] = p;
  assign gl[0] = g;
  genvar l, i;
  generate
    for (l = 0; l < L; l = l + 1) begin : g_lvl
      for (i = 0; i < W; i = i + 1) begin : g_bit
        if (i >= (1 << l)) begin : g_p
          assign gl[l+1][i] = gl[l][i] | (pl[l][i] & gl[l][i-(1<<l)]);
          assign pl[l+1][i] = pl[l][i] & pl[l][i-(1<<l)];
        end else begin : g_b
          assign gl[l+1][i] = gl[l][i];
          assign pl[l+1][i] = pl[l][i];
        end
      end
    end
    assign c[0] = cin;
    for (i = 0; i < W; i = i + 1) begin : g_c
      assign c[i+1] = gl[L][i] | (pl[L][i] & cin);
    end
  endgenerate
  assign sum = p ^ c[W-1:0];
  assign cout = c[W];
endmodule
