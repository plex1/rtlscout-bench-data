// Sklansky parallel-prefix adder, S = A + B (width W, no carry out needed beyond W)
module sklansky_add #(
    parameter int unsigned W = 19
)(
    input  logic [W-1:0] A,
    input  logic [W-1:0] B,
    output logic [W-1:0] S
);
    localparam int unsigned M = $clog2(W);
    localparam int unsigned NP = 1 << M;   // padded power of two
    // prefix arrays indexed [level][bit]
    logic [NP-1:0] G [M+1];
    logic [NP-1:0] P [M+1];
    logic [W-1:0] pt;

    assign pt = A ^ B;
    genvar b;
    generate
        for (b=0;b<NP;b++) begin : init
            if (b<W) begin : gv
                assign G[0][b] = A[b] & B[b];
                assign P[0][b] = A[b] | B[b];
            end else begin : gz
                assign G[0][b] = 1'b0;
                assign P[0][b] = 1'b0;
            end
        end
    endgenerate

    genvar l,k,i;
    generate
        for (l=1;l<=M;l++) begin : lvl
            for (k=0;k<NP/(1<<l);k++) begin : grp
                for (i=0;i<(1<<l);i++) begin : bit
                    localparam int unsigned idx = k*(1<<l)+i;
                    if (i < (1<<(l-1))) begin : white
                        assign G[l][idx] = G[l-1][idx];
                        assign P[l][idx] = P[l-1][idx];
                    end else begin : black
                        localparam int unsigned src = k*(1<<l) + (1<<(l-1)) - 1;
                        assign G[l][idx] = G[l-1][idx] | (P[l-1][idx] & G[l-1][src]);
                        assign P[l][idx] = P[l-1][idx] & P[l-1][src];
                    end
                end
            end
        end
    endgenerate

    generate
        for (b=0;b<W;b++) begin : sum
            if (b==0) begin : s0
                assign S[0] = pt[0];
            end else begin : sn
                assign S[b] = pt[b] ^ G[M][b-1];
            end
        end
    endgenerate
endmodule
