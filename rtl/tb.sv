`timescale 1fs/1fs
module tb;
  parameter int NS = 16, NC = 16;
  logic clk=0, rst_n=0, start=0;
  logic [3:0] width_ui;
  logic [31:0] lane_a, lane_b;
  logic valid, is_cts, last;
  slp_tx #(.N_SYNC(NS),.N_CTS(NC)) dut (.*);
  // Rounded to the nearest femtosecond, not the analog simulation timebase.
  always #4006410 clk=~clk;
  integer fd, i, w;
  initial begin
    fd=$fopen("rtl_words.txt","w");
    if (fd==0) $fatal(1,"file open");
    repeat (2) @(negedge clk);
    rst_n=1;
    for (w=2;w<=8;w+=2) begin
      start=1; width_ui=w[3:0];
      @(negedge clk);
      start=0;
      for(i=0;i<(NS+NC)*124;i++) begin
        if(!valid || (last!=(i==(NS+NC)*124-1)) || (lane_a & lane_b)!=0) $fatal(1,"word");
        $fdisplay(fd,"%0d %0d %0d %08x %08x",w,i,is_cts,lane_a,lane_b);
        @(negedge clk);
      end
      if(valid || lane_a!=0 || lane_b!=0) $fatal(1,"idle");
    end
    $fclose(fd);
    $finish;
  end
endmodule
