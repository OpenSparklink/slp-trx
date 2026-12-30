module tb_trx;
    // Generated from the same public radio profile as the sample stream.
    `include "trx_params.svh"
    logic clk=0, rst_n=0, start=0, ready=0;
    logic [31:0] lane_a,lane_b,lag,peak_lag;
    logic valid,cts,gap,first_measurement,last;
    logic signed [15:0] i_in,q_in;
    logic signed [24:0] i_sum,q_sum;
    logic [50:0] power_out,peak_power;
    logic in_last,in_valid,peak_valid,rx_valid;
    int f,g,h,n,t;
    logic [31:0] word;
    slp_tx_frame #(.K(K),.L(L),.SHIFT(SHIFT),.N_SYNC(NS),.N_SEG(SEG),
          .N_CTS(NC),.GAP(GAP),.POS(POS),.NEG(NEG)) tx (.width_ui(PW),.*);
    slp_rx #(.K(K),.STRIDE(L*SPS),.POS(RPOS),.NEG(RNEG)) rx (.valid(rx_valid),.*);
    always #1 clk=~clk;
    initial begin
        in_valid=0; in_last=0; i_in=0; q_in=0;
        f=$fopen("words.txt","w");
        g=$fopen("adc.txt","r");
        h=$fopen("corr.txt","w");
        if (f==0 || g==0 || h==0) $fatal(1,"I/O");
        repeat (3) @(negedge clk);
        rst_n=1; start=1;
        @(negedge clk); start=0; t=0;
        while (valid) begin
            ready=(t%11)!=2;
            if (ready) $fdisplay(f,"%x %x %d %d %d %d",lane_a,lane_b,cts,gap,first_measurement,last);
            t++;
            if (t>2*WORDS+10) $fatal(1,"TX timeout");
            @(negedge clk);
        end
        n=0;
        while (n<SAMPLES) begin
            if (n%41==7) begin
                in_valid=0;
                @(negedge clk);
                if (rx_valid) $fatal(1,"stalled input");
            end
            if ($fscanf(g,"%x",word)!=1) $fatal(1,"RX input");
            i_in=word[31:16]; q_in=word[15:0];
            in_valid=1; in_last=(n==SAMPLES-1);
            @(negedge clk);
            if (rx_valid) $fdisplay(h,"%d %d %d %d",lag,i_sum,q_sum,power_out);
            if (in_last) begin
                if (!peak_valid) $fatal(1,"peak");
                $display("PEAK %d %d",peak_lag,peak_power);
            end
            n++;
        end
        $fclose(f); $fclose(g); $fclose(h);
        $finish;
    end
endmodule
