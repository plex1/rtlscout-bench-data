// debugging harness: print mismatch details
module dbg;
   tpu dut (.clk(clk), .rst(rst), .w_valid(w_valid), .w_data(w_data),
            .a_valid(a_valid), .a_data(a_data), .c_valid(c_valid), .c_data(c_data));
   logic clk, rst, w_valid, a_valid, c_valid;
   logic [63:0] w_data, a_data;
   logic [255:0] c_data;

   initial clk = 0;
   always #5 clk = ~clk;

   integer fd, rc, line_num;
   string line_buf;
   logic s_wv, s_av, e_cv;
   logic [63:0] s_wd, s_ad;
   logic [255:0] e_cd;

   initial begin
      w_valid = 0; a_valid = 0; w_data = 0; a_data = 0;
      rst = 1;
      repeat (4) @(negedge clk);
      rst = 0;
      fd = $fopen("vectors.dat", "r");
      line_num = 0;
      while (!$feof(fd)) begin
         line_num = line_num + 1;
         void'($fgets(line_buf, fd));
         if (line_buf.len() == 0) continue;
         if (line_buf.substr(0, 0) == "#") continue;
         rc = $sscanf(line_buf, "%h %h %h %h %h %h", s_wv, s_wd, s_av, s_ad, e_cv, e_cd);
         if (rc != 6) continue;
         w_valid = s_wv; w_data = s_wd; a_valid = s_av; a_data = s_ad;
         @(negedge clk);
         if (c_valid !== e_cv || (e_cv && c_data !== e_cd))
           $display("ERR line=%0d wv=%b wd=%h av=%b ad=%h exp(cv=%b) got(cv=%b)", line_num, s_wv, s_wd, s_av, s_ad, e_cv, c_valid);
      end
      $display("DONE");
      $finish;
   end
endmodule
