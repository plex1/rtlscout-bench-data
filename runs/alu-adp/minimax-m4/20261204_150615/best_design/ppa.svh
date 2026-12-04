// ----------------------------------------------------------------------------
// Sklansky parallel-prefix adder
// ----------------------------------------------------------------------------
module ppa #(
    parameter int W = 32
) (
    input  logic [W-1:0] a_i,
    input  logic [W-1:0] b_i,
    input  logic         cin_i,
    output logic [W-1:0] s_o,
    output logic         cout_o
);
  localparam int M = $clog2(W);

  genvar l, i;

  logic [(M+1)*W-1:0] G, P;
  wire [W-1:0] gi = a_i & b_i;
  wire [W-1:0] pi = a_i ^ b_i;

  assign G[W-1:0] = {gi[W-1:1], gi[0] | (pi[0] & cin_i)};
  assign P[W-1:0] = {pi[W-1:1], 1'b0};

  for (l = 1; l <= M; l++) begin : gl
    for (i = 0; i < W; i++) begin : gi2
      if (((i >> (l-1)) & 1) != 0) begin : blk
        localparam int SRC = (i & ~((1 << (l-1)) - 1)) - 1;
        assign G[l*W+i] = G[(l-1)*W+i] | (P[(l-1)*W+i] & G[(l-1)*W+SRC]);
        assign P[l*W+i] = P[(l-1)*W+i] & P[(l-1)*W+SRC];
      end else begin : pas
        assign G[l*W+i] = G[(l-1)*W+i];
        assign P[l*W+i] = P[(l-1)*W+i];
      end
    end
  end

  assign s_o[0] = pi[0] ^ cin_i;
  for (i = 1; i < W; i++) begin : gs
    assign s_o[i] = pi[i] ^ G[M*W+i-1];
  end
  assign cout_o = G[M*W+W-1];
endmodule
