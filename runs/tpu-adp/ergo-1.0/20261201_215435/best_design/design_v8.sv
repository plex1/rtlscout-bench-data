//#############################################################################
// TPU MXU, N=8, DW=8. Broadcast-activation architecture.
//#############################################################################

module tpu_pe
  #(parameter DW = 8,
    parameter PW = 19,
    parameter FIRST = 0,
    parameter LAST = 0)
   (
    input		  clk,
    input		  rst,
    input		  ld,
    input		  en,
    input [DW-1:0]	  w_north,
    input [DW-1:0]	  a_in,
    input [PW-1:0]	  psum_north,
    output [DW-1:0]	  w_south,
    output [PW-1:0] psum_south
    );

   reg [DW-1:0] w;
   assign w_south = w;

   reg signed [2*DW-1:0] prod_reg;
   wire signed [2*DW-1:0] prod = $signed(a_in) * $signed(w);
   wire [PW-1:0] prod_ext = {{(PW-2*DW){prod_reg[2*DW-1]}}, prod_reg};

   reg [PW-1:0] psum_reg;
   wire [PW-1:0] psum_next = psum_north + prod_ext;

   always @(posedge clk) begin
      if (rst) begin
         w        <= {DW{1'b0}};
         prod_reg <= {2*DW{1'b0}};
         psum_reg <= {PW{1'b0}};
      end
      else begin
         if (ld)
           w <= w_north;
         if (en) begin
            prod_reg <= prod;
            psum_reg <= psum_next;
         end
      end
   end

   assign psum_south = FIRST ? prod_ext :
                       LAST  ? psum_next : psum_reg;

endmodule
//#############################################################################

module tpu_array
  #(parameter N = 8,
    parameter DW = 8,
    parameter PW = 19)
   (
    input	clk,
    input	rst,
    input	ld,
    input	en,
    input [N*DW-1:0]	w_top,
    input [N*DW-1:0]	a_row,
    output [N*PW-1:0]	c_bot
    );

   function integer rw;
      input integer idx;
      integer w;
      begin
         w = 16;
         while ((1 << (w-16)) < (idx+1))
           w = w + 1;
         if (w > PW) w = PW;
         rw = w;
      end
   endfunction

   wire [PW-1:0] psum_v [0:N][0:N-1];
   wire [DW-1:0] w_v   [0:N][0:N-1];

   genvar i, j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_edge
         assign psum_v[0][j] = {PW{1'b0}};
         assign w_v[0][j]    = w_top[j*DW +: DW];
         assign c_bot[j*PW +: PW] = psum_v[N][j];
      end
      for (i = 0; i < N; i = i + 1) begin : g_pe_row
         localparam RPW = rw(i);
         wire [RPW-1:0] ps_n [0:N-1];
         wire [RPW-1:0] ps_s [0:N-1];
         for (j = 0; j < N; j = j + 1) begin : g_pe_col
            tpu_pe #(.DW(DW), .PW(RPW),
                     .FIRST(i == 0), .LAST(i == N-1)) u_pe
              (.clk        (clk),
               .rst        (rst),
               .ld         (ld),
               .en         (en),
               .w_north    (w_v[i][j]),
               .a_in       (a_row[i*DW +: DW]),
               .psum_north (ps_n[j]),
               .w_south    (w_v[i+1][j]),
               .psum_south (ps_s[j]));
            if (RPW < PW) begin : g_sext
               assign psum_v[i+1][j] = {{(PW-RPW){ps_s[j][RPW-1]}}, ps_s[j]};
            end
            else begin : g_full
               assign psum_v[i+1][j] = ps_s[j];
            end
            assign ps_n[j] = psum_v[i][j][RPW-1:0];
         end
      end
   endgenerate

endmodule
//#############################################################################

module tpu
  #(parameter N = 8,
    parameter DW = 8,
    parameter ACCW = 32)
   (
    input	clk,
    input	rst,
    input	w_valid,
    input [N*DW-1:0]	w_data,
    input	a_valid,
    input [N*DW-1:0]	a_data,
    output		c_valid,
    output [N*ACCW-1:0]	c_data
    );

   localparam LAT = 2*N - 1;
   localparam PW = 19;
   wire	      ld = w_valid;
   wire	      en = ~w_valid;

   // Per-row skew drives the broadcast directly (no pre-delay needed).
   wire [N*DW-1:0] a_pre = a_valid ? a_data : {N*DW{1'b0}};

   // Per-row skew: row i delayed i more cycles.
   wire [N*DW-1:0] a_row;
   genvar	   i;
   generate
      for (i = 0; i < N; i = i + 1) begin : g_skew
         if (i == 0) begin : g_skew0
            assign a_row[i*DW +: DW] = a_pre[i*DW +: DW];
         end
         else begin : g_skewn
            reg [DW-1:0] sr [0:i-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < i; k = k + 1)
                    sr[k] <= {DW{1'b0}};
               end
               else if (en) begin
                  sr[0] <= a_pre[i*DW +: DW];
                  for (k = 1; k < i; k = k + 1)
                    sr[k] <= sr[k-1];
               end
            end
            assign a_row[i*DW +: DW] = sr[i-1];
         end
      end
   endgenerate

   wire [N*PW-1:0] c_bot;
   tpu_array #(.N(N), .DW(DW), .PW(PW)) u_array
     (.clk(clk), .rst(rst), .ld(ld), .en(en),
      .w_top(w_data), .a_row(a_row), .c_bot(c_bot));

   // Broadcast removed the horizontal activation ripple, so every column's
   // result emerges together after the bottom row. A uniform 6-cycle delay
   // places it exactly at the 15-cycle latency point of the reference.
   genvar j;
   generate
      for (j = 0; j < N; j = j + 1) begin : g_deskew
         localparam D = 6;
         wire [PW-1:0] cin = c_bot[j*PW +: PW];
         wire [PW-1:0] cout;
         if (D == 0) begin : g_deskew0
            assign cout = cin;
         end
         else begin : g_deskewn
            reg [PW-1:0] dr [0:D-1];
            integer k;
            always @(posedge clk) begin
               if (rst) begin
                  for (k = 0; k < D; k = k + 1)
                    dr[k] <= {PW{1'b0}};
               end
               else if (en) begin
                  dr[0] <= cin;
                  for (k = 1; k < D; k = k + 1)
                    dr[k] <= dr[k-1];
               end
            end
            assign cout = dr[D-1];
         end
         assign c_data[j*ACCW +: ACCW] = {{(ACCW-PW){cout[PW-1]}}, cout};
      end
   endgenerate

   reg [LAT-1:0] vpipe;
   always @(posedge clk) begin
      if (rst)
        vpipe <= {LAT{1'b0}};
      else if (en)
        vpipe <= {vpipe[LAT-2:0], a_valid};
   end
   assign c_valid = vpipe[LAT-1];

endmodule