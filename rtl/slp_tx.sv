`timescale 1fs/1fs
// Normal mode, K=31, index 0, spreading factor 16, one CTS segment.
// No line coding. Feed two raw GTX TXDATA[31:0] ports, bit 0 sent first.
// start and width_ui are sampled at the start of a frame. valid=0 means
// feed 0 to both lanes. No MGT primitives, clocks or board constraints here.
module slp_tx #(
  parameter int N_SYNC = 16,
  parameter int N_CTS = 16
)(
  input logic clk, rst_n, start,
  input logic [3:0] width_ui,
  output logic [31:0] lane_a, lane_b,
  output logic valid, is_cts, last
);
  localparam int SW = $clog2(N_SYNC+N_CTS+1);
  logic [SW-1:0] sym;
  logic [4:0] pos;
  logic [1:0] phase;
  logic [7:0] mask;
  always_ff @(posedge clk) begin
    if (!rst_n) begin
      valid<=0; sym<='0; pos<='0; phase<='0; mask<='0;
    end else if (!valid && start) begin
      sym<='0; pos<='0; phase<='0; valid<=1;
      case (width_ui)
        2: mask<=8'h18;
        4: mask<=8'h3c;
        6: mask<=8'h7e;
        8: mask<=8'hff;
        default: begin valid<=0; mask<=0; end
      endcase
    end else if (valid) begin
      phase<=phase+1'b1;
      if (phase==3) begin
        if (pos==30) begin
          pos<=0;
          if (last) valid<=0;
          else sym<=sym+1'b1;
        end else pos<=pos+1'b1;
      end
    end
  end
  // One 32-bit word covers 4 chips. One code position covers 4 words.
  always_comb begin
    lane_a='0; lane_b='0;
    is_cts=valid && (sym>=SW'(N_SYNC));
    last=valid && (sym==SW'(N_SYNC+N_CTS-1)) && pos==30 && phase==3;
    if (valid && phase==0) begin
      case (pos)
        6,8,9,12,13,15,20,21,23,27: lane_a[7:0]=mask;
        3,14,16,24,25,29: lane_b[7:0]=mask;
        default: ;
      endcase
    end
  end
endmodule
