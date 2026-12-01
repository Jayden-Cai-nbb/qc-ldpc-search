`timescale 1ns/1ps

module tb_ldpc_metrics #(
    parameter integer MODE       = 0,
    parameter integer MODE_Z     = 8,
    parameter integer MODE_ROWS  = 16,
    parameter integer MAX_ITER   = 24
);
    localparam integer APP_WIDTH       = 9;
    localparam integer C2V_WIDTH       = 7;
    localparam integer BASE_MAT_ROW    = 28;
    localparam integer BASE_MAT_COL    = 32;
    localparam integer BLK_SIZE        = 128;
    localparam integer ROW_WEIGHT      = 8;
    localparam integer CODE_LEN        = BASE_MAT_COL * MODE_Z;
    localparam integer EXPECTED_LAYERS = MODE_ROWS * MAX_ITER;
    localparam integer CYCLE_LIMIT     = (50000 * CODE_LEN) / 1024;

    reg clk;
    reg rst_n;
    reg [3:0] i_rate_mode;
    reg s_init_valid;
    wire m_init_ready;
    reg s_init_last;
    reg [4:0] s_init_blk_addr;
    reg [6:0] s_init_z_addr;
    reg [APP_WIDTH-1:0] s_init_app;
    wire m_code_valid;
    reg s_code_ready;
    wire m_code_last;
    wire [APP_WIDTH-1:0] m_code_data_app;

    integer cycle;
    integer first_init_cycle;
    integer last_init_cycle;
    integer last_layer_done_cycle;
    integer out_start_cycle;
    integer first_code_valid_cycle;
    integer code_last_cycle;
    integer output_count;
    integer layer_done_count;
    integer code_last_count;
    integer col;
    integer z;
    integer errors;
    reg [63:0] output_hash;

    initial begin
        clk = 1'b0;
        forever #10 clk = ~clk;
    end

    ldpc_nms_nudt_top #(
        .APP_WIDTH(APP_WIDTH),
        .C2V_WIDTH(C2V_WIDTH),
        .BASE_MAT_ROW(BASE_MAT_ROW),
        .BASE_MAT_COL(BASE_MAT_COL),
        .BLK_SIZE(BLK_SIZE),
        .ROW_WEIGHT(ROW_WEIGHT),
        .MAX_ITER(MAX_ITER),
        .IDX_FILE_MERGED("H_idx_bin_merged.mem"),
        .SHIFT_FILE_MERGED("H_shift_bin_merged.mem")
    ) uut (
        .i_clk(clk),
        .i_rst_n(rst_n),
        .i_rate_mode(i_rate_mode),
        .s_init_valid(s_init_valid),
        .m_init_ready(m_init_ready),
        .s_init_last(s_init_last),
        .s_init_blk_addr(s_init_blk_addr),
        .s_init_z_addr(s_init_z_addr),
        .s_init_app(s_init_app),
        .m_code_valid(m_code_valid),
        .s_code_ready(s_code_ready),
        .m_code_last(m_code_last),
        .m_code_data_app(m_code_data_app)
    );

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            cycle <= 0;
        else
            cycle <= cycle + 1;
    end

    always @(posedge clk) begin
        if (rst_n) begin
            if (uut.core_layer_done)
                layer_done_count = layer_done_count + 1;

            if (uut.last_layer_done) begin
                last_layer_done_cycle = cycle;
                $display("MEASURE last_layer_done_cycle=%0d layer_done_count=%0d", cycle, layer_done_count);
            end

            if (uut.out_start_pulse)
                out_start_cycle = cycle;

            if (m_code_valid && s_code_ready) begin
                output_count = output_count + 1;
                if (^m_code_data_app === 1'bx)
                    errors = errors + 1;
                output_hash = {output_hash[54:0], output_hash[63:55]} ^ m_code_data_app;
                if (first_code_valid_cycle < 0)
                    first_code_valid_cycle = cycle;
                if (m_code_last) begin
                    code_last_count = code_last_count + 1;
                    code_last_cycle = cycle;
                end
            end
        end
    end

    task drive_one_scalar;
        input [4:0] blk_addr;
        input [6:0] z_addr;
        input last_flag;
        begin
            @(negedge clk);
            s_init_valid <= 1'b1;
            s_init_last <= last_flag;
            s_init_blk_addr <= blk_addr;
            s_init_z_addr <= z_addr;
            s_init_app <= 9'd32;
            @(posedge clk);
            while (!m_init_ready)
                @(posedge clk);
            if (first_init_cycle < 0)
                first_init_cycle = cycle;
            if (last_flag)
                last_init_cycle = cycle;
        end
    endtask

    initial begin
        rst_n = 1'b0;
        i_rate_mode = MODE[3:0];
        s_init_valid = 1'b0;
        s_init_last = 1'b0;
        s_init_blk_addr = 5'd0;
        s_init_z_addr = 7'd0;
        s_init_app = {APP_WIDTH{1'b0}};
        s_code_ready = 1'b1;
        first_init_cycle = -1;
        last_init_cycle = -1;
        last_layer_done_cycle = -1;
        out_start_cycle = -1;
        first_code_valid_cycle = -1;
        code_last_cycle = -1;
        output_count = 0;
        layer_done_count = 0;
        code_last_count = 0;
        errors = 0;
        output_hash = 64'h6a09e667f3bcc909;

        repeat (8) @(posedge clk);
        rst_n = 1'b1;
        repeat (4) @(posedge clk);

        for (col = 0; col < BASE_MAT_COL; col = col + 1)
            for (z = 0; z < MODE_Z; z = z + 1)
                drive_one_scalar(col[4:0], z[6:0],
                    (col == BASE_MAT_COL - 1) && (z == MODE_Z - 1));

        @(negedge clk);
        s_init_valid <= 1'b0;
        s_init_last <= 1'b0;

        wait (code_last_cycle >= 0);
        repeat (10) @(posedge clk);

        if (output_count != CODE_LEN)
            errors = errors + 1;
        if (layer_done_count != EXPECTED_LAYERS)
            errors = errors + 1;
        if (code_last_count != 1)
            errors = errors + 1;
        if ((last_layer_done_cycle - last_init_cycle) > CYCLE_LIMIT)
            errors = errors + 1;

        $display("SUMMARY mode=%0d z=%0d rows=%0d code_len=%0d max_iter=%0d", MODE, MODE_Z, MODE_ROWS, CODE_LEN, MAX_ITER);
        $display("SUMMARY first_init_cycle=%0d", first_init_cycle);
        $display("SUMMARY last_init_cycle=%0d", last_init_cycle);
        $display("SUMMARY last_layer_done_cycle=%0d", last_layer_done_cycle);
        $display("SUMMARY out_start_cycle=%0d", out_start_cycle);
        $display("SUMMARY first_code_valid_cycle=%0d", first_code_valid_cycle);
        $display("SUMMARY code_last_cycle=%0d", code_last_cycle);
        $display("SUMMARY output_count=%0d expected_output_count=%0d", output_count, CODE_LEN);
        $display("SUMMARY layer_done_count=%0d expected_layer_done_count=%0d", layer_done_count, EXPECTED_LAYERS);
        $display("SUMMARY code_last_count=%0d", code_last_count);
        $display("SUMMARY last_input_to_last_layer_done=%0d", last_layer_done_cycle - last_init_cycle);
        $display("SUMMARY last_input_to_first_code_valid=%0d", first_code_valid_cycle - last_init_cycle);
        $display("SUMMARY last_input_to_code_last=%0d", code_last_cycle - last_init_cycle);
        $display("SUMMARY first_input_to_code_last=%0d", code_last_cycle - first_init_cycle);
        $display("SUMMARY cycle_limit=%0d margin=%0d", CYCLE_LIMIT, CYCLE_LIMIT - (last_layer_done_cycle - last_init_cycle));
        $display("SUMMARY output_hash=%016h", output_hash);
        if (errors == 0)
            $display("RESULT PASS");
        else
            $display("RESULT FAIL errors=%0d", errors);
        $finish;
    end
endmodule
