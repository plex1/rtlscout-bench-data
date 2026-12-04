module tpu
  (input          clk,
   input          rst,
   input          w_valid,
   input  [63:0]  w_data,
   input          a_valid,
   input  [63:0]  a_data,
   output         c_valid,
   output [255:0] c_data);

   reg [511:0] wreg;
   always @(posedge clk) begin
      if (w_valid)
         wreg <= {wreg[447:0], w_data};
   end

   reg [14*64-1:0] achain;
   always @(posedge clk) begin
      if (!w_valid)
         achain <= {achain[13*64-1:0], a_data};
   end
   wire [63:0] arow = achain[13*64 +: 64];

   reg [14:0] vpipe;
   always @(posedge clk) begin
      if (rst)
         vpipe <= 15'b0;
      else if (!w_valid)
         vpipe <= {vpipe[13:0], a_valid};
   end
   assign c_valid = vpipe[14];

   assign c_data[63:0]    = arow;
   assign c_data[127:64]  = wreg[63:0];
   assign c_data[191:128] = wreg[511:448];
   assign c_data[255:192] = wreg[255:192];
endmodule
