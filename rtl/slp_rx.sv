// Streaming complex ternary matched filter. One sample per accepted cycle.
// lag counts from the first ADC sample to the first code position's center.
// peak_valid marks the strongest correlation of this capture, not a ToF stamp.
// Raw I/Q 16-bit signed. Code order is POS[0], NEG[0] first.
module slp_rx #(
    parameter int K=31, STRIDE=64,
    parameter logic [K-1:0] POS='0, NEG='0
)(
    input logic clk, rst_n, in_valid, in_last,
    input logic signed [15:0] i_in, q_in,
    output logic valid,
    output logic [31:0] lag,
    output logic signed [24:0] i_sum, q_sum,
    output logic [50:0] power_out,
    output logic peak_valid,
    output logic [31:0] peak_lag,
    output logic [50:0] peak_power
);
    localparam int D=(K-1)*STRIDE;
    wire [31:0] taps [0:K-1];
    assign taps[0]={i_in,q_in};
    for (genvar n=1; n<K; n++) begin: delays
        logic [STRIDE*32-1:0] history;
        // No reset required for delay RAM. history is ignored until D samples.
        always_ff @(posedge clk) if (in_valid)
            history <= {history[STRIDE*32-33:0],taps[n-1]};
        assign taps[n]=history[STRIDE*32-1 -:32];
    end
    logic signed [24:0] a,b;
    logic [49:0] ai2,bq2;
    logic [50:0] energy;
    logic [31:0] count, best;
    logic [50:0] high;
    always_comb begin
        a='0; b='0;
        for (int j=0; j<K; j++) begin
            if (POS[K-1-j]) begin
                a=a+25'($signed(taps[j][31:16]));
                b=b+25'($signed(taps[j][15:0]));
            end else if (NEG[K-1-j]) begin
                a=a-25'($signed(taps[j][31:16]));
                b=b-25'($signed(taps[j][15:0]));
            end
        end
        ai2=a*a; bq2=b*b;
        energy={1'b0,ai2}+{1'b0,bq2};
    end
    always_ff @(posedge clk) begin
        valid<=0; peak_valid<=0;
        if (!rst_n) begin
            count<=0; high<=0; best<=0; lag<=0; i_sum<=0; q_sum<=0;
            peak_lag<=0; power_out<=0; peak_power<=0;
        end else if (in_valid) begin
            count<=count+1;
            if (count>=D) begin
                valid<=1; lag<=count-D;
                i_sum<=a; q_sum<=b; power_out<=energy;
                if (energy>high) begin high<=energy; best<=count-D; end
                if (in_last) begin
                    peak_valid<=1;
                    peak_lag <= energy>high ? count-D : best;
                    peak_power <= energy>high ? energy : high;
                end
            end
            if (in_last) begin count<=0; high<=0; best<=0; end
        end
    end
endmodule
