// Carry-select adder: W-bit, block size B, optional carry-in.
module cs_add #(
    parameter W = 32,
    parameter B = 4,
    parameter NB = (W + B - 1) / B
) (
    input  logic [W-1:0] a,
    input  logic [W-1:0] b,
    input  logic         cin,
    output logic [W-1:0] sum,
    output logic         cout
);
  logic [NB:0] carry;
  assign carry[0] = cin;

  genvar g;
  generate
    for (g = 0; g < NB; g = g + 1) begin : g_blk
      localparam integer LO = g*B;
      localparam integer HI = ((LO + B) > W) ? W : (LO + B);
      localparam integer BW = HI - LO;
      logic [BW:0] s0, s1;
      logic [BW-1:0] bs;
      logic bc;
      if (g == 0) begin : g_first
        assign s0 = {1'b0, a[LO +: BW]} + {1'b0, b[LO +: BW]} + cin;
        assign bs = s0[BW-1:0];
        assign bc = s0[BW];
      end else begin : g_later
        assign s0 = {1'b0, a[LO +: BW]} + {1'b0, b[LO +: BW]};
        assign s1 = {1'b0, a[LO +: BW]} + {1'b0, b[LO +: BW]} + 1'b1;
        assign bs = carry[g] ? s1[BW-1:0] : s0[BW-1:0];
        assign bc = carry[g] ? s1[BW] : s0[BW];
      end
      assign sum[LO +: BW] = bs;
      assign carry[g+1] = bc;
    end
  endgenerate
  assign cout = carry[NB];
  logic _unused;
  assign _unused = &{1'b0, carry[0], 1'b0};
endmodule
