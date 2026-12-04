// standalone extract of d3 datapath for debug
module dbg (a, b, y);
  input  [15:0] a;
  input  [15:0] b;
  output [15:0] y;
  wire [4:0]  ea = a[14:10], eb = b[14:10];
  wire [9:0]  fa = a[9:0],   fb = b[9:0];
  wire ea_z = ~|ea, eb_z = ~|eb;
  wire [10:0] ma = {~ea_z, fa};
  wire [10:0] mb = {~eb_z, fb};
  wire [21:0] prod = ma * mb;
  wire [4:0] ea_eff = {ea[4:1], ea[0] | ea_z};
  wire [4:0] eb_eff = {eb[4:1], eb[0] | eb_z};
  wire [5:0] sum    = ea_eff + eb_eff;
  // lz
  reg [4:0] lz; integer i;
  always @* begin lz = 0; for (i=0;i<22;i=i+1) if (prod[i]) lz = 21 - i; end
  wire [6:0] t7     = {1'b0, sum} - 7'd15;
  wire       normal = ~t7[6] & (t7[5] | (lz <= t7[4:0]));
  wire [4:0] s      = normal ? (5'd11 - lz) : (5'd26 - sum);
  wire [22:0] v0 = {prod, 1'b0};
  wire [26:0] u1 = s[4] ? {20'b0, v0[22:16]} : {4'b0, v0};
  wire [18:0] u2 = s[3] ? u1[26:8] : u1[18:0];
  wire [14:0] u3 = s[2] ? u2[18:4] : u2[14:0];
  wire [12:0] u4 = s[1] ? u3[14:2] : u3[12:0];
  wire [11:0] u5 = s[0] ? u4[12:1] : u4[11:0];
  wire st = (s[4] & |v0[15:0]) | (s[3] & |u1[7:0]) | (s[2] & |u2[3:0]) |
            (s[1] & |u3[1:0])  | (s[0] & u4[0]);
  wire [10:0] m = u5[11:1];
  wire g = u5[0];
  wire round_up = g & (st | m[0]);
  wire [10:0] q1 = m  & {m[9:0],  1'b1};
  wire [10:0] q2 = q1 & {q1[8:0], 2'b11};
  wire [10:0] q4 = q2 & {q2[6:0], 4'hF};
  wire [10:0] q8 = q4 & {q4[2:0], 8'hFF};
  wire [10:0] cin  = round_up ? q8 : 11'd0;
  wire [9:0]  frac = m[9:0] ^ cin[9:0];
  wire carry_n = cin[10];
  wire carry_s = cin[9];
  assign y = {2'b0, normal, s, lz, sum, g, st, round_up, m, frac, carry_n, carry_s};
endmodule
