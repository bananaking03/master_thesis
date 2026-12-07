module digi_top_binout #(
    parameter N = 10,
    parameter ALGO_DATA_WIDTH = 8,
    parameter DAC_CTRL_WIDTH = N,
    parameter DAC_EXTRA_DATA_WIDTH = 4,
    parameter DAC_OUTPUT_WIDTH = 2**(DAC_CTRL_WIDTH+DAC_EXTRA_DATA_WIDTH-1),
    parameter HISTOGRAM_DATA_WIDTH = 5
)(
    input wire clk,
    input wire rst_n,
    input wire start,
    input wire cmp,
    output wire dither_out,
    output wire [12:0] cdac_bits_ctrl,
    output wire [12:0] neg_cdac_bits_ctrl,
    output wire sample
);

    wire busy;
    wire sar_done;
    wire signed [N-1:0] cdac_bits_bin;
    wire signed [ALGO_DATA_WIDTH-1:0] calibration_data = cdac_bits_bin[N-1:N-ALGO_DATA_WIDTH]; // Use the most significant bits of cdac_bits_bin for calibration
    wire signed [DAC_CTRL_WIDTH-1:0] calibration_code = cdac_bits_bin;

    SAR_logic #(
        .N(N)
    ) sar_logic_inst (
        .clk(clk),
        .rst_n(rst_n),
        .start(start),
        .cmp(cmp),
        .sample(sample),
        .busy(busy),
        .done(sar_done),
        .cdac_bits_bin(cdac_bits_bin)
    );

    calibration_module_binout #(
        .DAC_EXTRA_DATA_WIDTH(DAC_EXTRA_DATA_WIDTH),
        .ALGO_DATA_WIDTH(ALGO_DATA_WIDTH),
        .DAC_CTRL_WIDTH(DAC_CTRL_WIDTH),
        .HISTOGRAM_DATA_WIDTH(HISTOGRAM_DATA_WIDTH)
    ) calibration_module_inst (
        .clk(clk),
        .sar_done(sar_done),
        .sample(sample),
        .rst_n(rst_n),
        .data_in(calibration_data),
        .DAC_ctrl_in(calibration_code),
        .DAC_ctrl_out_bin(cdac_bits_ctrl),
        .DAC_ctrl_out_neg_bin(neg_cdac_bits_ctrl),
        .dither_out(dither_out)
    );
endmodule


module digi_top_binout #(
    parameter N = 10,
    parameter ALGO_DATA_WIDTH = 8,
    parameter DAC_CTRL_WIDTH = N,
    parameter DAC_EXTRA_DATA_WIDTH = 4,
    parameter DAC_OUTPUT_WIDTH = 2**(DAC_CTRL_WIDTH+DAC_EXTRA_DATA_WIDTH-1),
    parameter HISTOGRAM_DATA_WIDTH = 5
)(
    input wire clk,
    input wire rst_n,
    input wire start,
    input wire cmp,
    output reg dither_out,
    output reg [12:0] cdac_bits_ctrl,
    output reg [12:0] neg_cdac_bits_ctrl,
    output reg sample
);

    reg [N-1:0] sar_result;
    reg [N-1:0] trial_result;
    reg [$clog2(N)-1:0] bit_index;

	wire [N-1:0] trial_code =
    sar_result | ({{(N-1){1'b0}},1'b1} << bit_index);

    localparam IDLE    = 2'd0;
    localparam SAMPLE  = 2'd1;
    localparam CONVERT = 2'd2;
    localparam DONE    = 2'd3;

    reg [1:0] state;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state           <= IDLE;
            sar_result      <= 1'b0;
            trial_result    <= 1'b0;
            bit_index       <= N-1;
            cdac_bits_ctrl <= 1'b0;
            neg_cdac_bits_ctrl <= 1'b0;
            sample          <= 1'b0;
            dither_out      <= 1'b0;
        end
        else begin
            case (state)

                IDLE: begin
                    sample <= 1'b0;

                    if (start) begin
                        sample       <= 1'b1;
                        sar_result   <= 1'b0;
                        trial_result <= 1'b0;
                        bit_index    <= N-1;
                        state        <= SAMPLE;
                    end
                end

                SAMPLE: begin
    sample <= 1'b0;

    // Generate the next trial code
    trial_result <= trial_code;

    // Update both DAC control buses
    cdac_bits_ctrl <= {3'b000, trial_code};
    neg_cdac_bits_ctrl <= {3'b000, ~trial_code};

    state <= CONVERT;
end

                CONVERT: begin
                    if (cmp)
                        sar_result <= trial_result;
                    else
                        sar_result <= trial_result & ~( {{(N-1){1'b0}},1'b1} << bit_index);

                    if (bit_index == 0) begin
                        state <= DONE;
                    end
                    else begin
                        bit_index <= bit_index - 1'b1;
                        state <= SAMPLE;
                    end
                end

                DONE: begin
                    // Convert the binary SAR result to the DAC control word.
                    cdac_bits_ctrl <= {3'b000, sar_result};
                    neg_cdac_bits_ctrl <= {3'b000, ~sar_result};

                    state <= IDLE;
                end

            endcase
        end
    end

endmodule
