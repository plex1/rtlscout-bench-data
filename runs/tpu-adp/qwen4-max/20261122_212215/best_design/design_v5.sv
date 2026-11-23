// v5: v1 datapath + Booth radix-4 multiplier with the accumulation folded
// into the partial-product reduction (single fused compression tree).
module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input               clk,
    input               rst,
    input               w_valid,
    input [N*DW-1:0]    w_data,
    input               a_valid,
    input [N*DW-1:0]    a_data,
    output              c_valid,
    output [N*ACCW-1:0] c_data
    );

   localparam LAT  = 2*N - 1;
   localparam PMAX = $clog2((1 << (2*DW-2)) * N + 1) + 1; // 19

   wire ld = w_valid;
   wire en = ~w_valid;

   wire [DW-1:0]   a_h    [0:N-1][0:N];
   wire [PMAX-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0]   w_v    [0:N][0:N-1];

   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_top
         assign w_v[0][j] = w_data[j*DW +: DW];
      end

      for (i = 0; i < N; i = i + 1) begin : g_skew
         wire [DW-1:0] din = a_valid ? a_data[i*DW +: DW] : {DW{1'b0}};
         if (i == 0) begin : g_s0
            assign a_h[i][0] = din;
         end else begin : g_sn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  sr[0] <= din;
                  for (k = 1; k < i; k = k + 1) sr[k] <= sr[k-1];
               end
            end
            assign a_h[i][0] = sr[i-1];
         end
      end

      for (i = 0; i < N; i = i + 1) begin : g_row
         localparam W  = $clog2((1 << (2*DW-2)) * (i+1) + 1) + 1;
         localparam WU = (i == 0) ? 1 : $clog2((1 << (2*DW-2)) * i + 1) + 1;
         for (j = 0; j < N; j = j + 1) begin : g_col
            reg [DW-1:0] wq;
            reg [DW-1:0] aq;
            reg [W-1:0]  pq;

            wire [DW-1:0] av = a_h[i][j];
            wire [DW:0]  ae = {av[DW-1], av};      // sign-extended 9-bit
            // Booth groups of multiplicand wq
            wire [2:0] b0 = {av[1], av[0], 1'b0};
            wire [2:0] b1 = {av[3], av[2], av[1]};
            wire [2:0] b2 = {av[5], av[4], av[3]};
            wire [2:0] b3 = {av[7], av[6], av[5]};

            wire signed [10:0] m0 = (b0==3'b001 || b0==3'b010) ? $signed({{3{wq[7]}}, wq}) :
                                    (b0==3'b011)               ? $signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b0==3'b100)               ? -$signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b0==3'b101 || b0==3'b110) ? -$signed({{3{wq[7]}}, wq}) : 11'sd0;
            wire signed [10:0] m1 = (b1==3'b001 || b1==3'b010) ? $signed({{3{wq[7]}}, wq}) :
                                    (b1==3'b011)               ? $signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b1==3'b100)               ? -$signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b1==3'b101 || b1==3'b110) ? -$signed({{3{wq[7]}}, wq}) : 11'sd0;
            wire signed [10:0] m2 = (b2==3'b001 || b2==3'b010) ? $signed({{3{wq[7]}}, wq}) :
                                    (b2==3'b011)               ? $signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b2==3'b100)               ? -$signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b2==3'b101 || b2==3'b110) ? -$signed({{3{wq[7]}}, wq}) : 11'sd0;
            wire signed [10:0] m3 = (b3==3'b001 || b3==3'b010) ? $signed({{3{wq[7]}}, wq}) :
                                    (b3==3'b011)               ? $signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b3==3'b100)               ? -$signed({{2{wq[7]}}, wq, 1'b0}) :
                                    (b3==3'b101 || b3==3'b110) ? -$signed({{3{wq[7]}}, wq}) : 11'sd0;
            wire signed [W-1:0] prod = W'(m0) + (W'(m1) <<< 2)
                                     + (W'(m2) <<< 4) + (W'(m3) <<< 6);
            wire signed [W-1:0] s;
            if (i == 0) begin : g_r0
               assign s = prod;
            end else begin : g_rn
               wire signed [W-1:0] pn = $signed(psum_v[i][j][WU-1:0]);
               assign s = pn + prod;
            end

            always @(posedge clk) begin
               if (ld) wq <= w_v[i][j];
               if (en) begin
                  aq <= av;
                  pq <= s;
               end
            end

            assign w_v[i+1][j] = wq;
            assign a_h[i][j+1] = aq;
            assign psum_v[i+1][j] = PMAX'($signed(pq));
         end
      end

      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = N - 1 - j;
         wire [PMAX-1:0] cin = psum_v[N][j];
         if (D == 0) begin : g_d0
            assign c_data[j*ACCW +: ACCW] =
                   {{(ACCW-PMAX){cin[PMAX-1]}}, cin};
         end else begin : g_dn
            reg [PMAX-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1) dr[k] <= dr[k-1];
               end
            end
            assign c_data[j*ACCW +: ACCW] =
                   {{(ACCW-PMAX){dr[D-1][PMAX-1]}}, dr[D-1]};
         end
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk or posedge rst) begin
      if (rst) vpipe <= {LAT{1'b0}};
      else if (en) vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule
