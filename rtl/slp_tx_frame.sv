// Normal-mode dual raw serial lanes. One accepted beat = 4 chips, LSB first.
// Code bits use ascending time order, code[0] first. N_SEG=0 is SYNC-only.
module slp_tx_frame #(
    parameter int K=31, L=16, SHIFT=0, N_SYNC=16, N_SEG=1, N_CTS=16, GAP=0,
    parameter logic [K-1:0] POS='0, NEG='0
)(
    input logic clk, rst_n, start, ready,
    input logic [3:0] width_ui,
    output logic [31:0] lane_a, lane_b,
    output logic valid, cts, gap, first_measurement, last
);
    localparam int TOTAL=N_SYNC + N_SEG*N_CTS + ((N_SEG>0) ? (N_SEG-1)*GAP : 0);
    localparam int GROUP=L/4;
    int unsigned symbol, pos, beat, code_index;
    logic [7:0] mask;
    always_comb begin
        cts = valid && symbol>=N_SYNC && ((symbol-N_SYNC)%(N_CTS+GAP))<N_CTS;
        gap = valid && symbol>=N_SYNC && !cts;
        first_measurement = cts && symbol==N_SYNC && pos==0 && beat==0;
        last = valid && symbol==TOTAL-1 && pos==K-1 && beat==GROUP-1;
        code_index = cts ? (pos+K-SHIFT)%K : pos;
        lane_a='0;
        lane_b='0;
        if (valid && !gap && beat==0) begin
            if (POS[code_index]) lane_a[7:0]=mask;
            if (NEG[code_index]) lane_b[7:0]=mask;
        end
    end
    always_ff @(posedge clk) begin
        if (!rst_n) begin
            symbol<=0; pos<=0; beat<=0; valid<=0; mask<=0;
        end else if (start && !valid) begin
            symbol<=0; pos<=0; beat<=0; valid<=1;
            case (width_ui)
                2: mask<=8'h18;
                4: mask<=8'h3c;
                6: mask<=8'h7e;
                8: mask<=8'hff;
                default: begin mask<=0; valid<=0; end
            endcase
        end else if (valid && ready) begin
            if (last) valid<=0;
            else if (beat==GROUP-1) begin
                beat<=0;
                if (pos==K-1) begin pos<=0; symbol<=symbol+1; end
                else pos<=pos+1;
            end else beat<=beat+1;
        end
    end
endmodule
