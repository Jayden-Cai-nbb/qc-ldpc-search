/*
 * 提供同步存储访问或ROM读取。
 * 读写使能、地址及数据均按本模块时钟规则使用。
 * 读出延迟必须由上层流水标签补偿，不能把同步读当成组合读。
 */
module rom #(
    // 可配置参数 BASE_ROW：用于校验行；按声明类型表示相应值。
    parameter BASE_ROW       = 8,
    parameter ADDR_WIDTH     = $clog2(BASE_ROW),
    parameter DATA_WIDTH      = 64,
    parameter INIT_FILE      = "./H_idx_rom.mem"
)(
    input  wire                         clk,
    input  wire [ADDR_WIDTH-1:0]        raddr,
    output reg  [DATA_WIDTH-1:0] rdout
);

    // ROM: 每个地址对应一行打包数据
     (* rom_style = "block" *)reg [DATA_WIDTH-1:0] rom [0:BASE_ROW-1];

    // 地址打一拍
    reg [ADDR_WIDTH-1:0] addr_d1;

    integer i;

    initial begin
        // 下方清零循环未启用；ROM必须由完整初始化文件提供，未初始化项不可视为有效值。
        /*for (i = 0; i < BASE_ROW; i = i + 1) begin
            rom[i] = {DATA_WIDTH{1'b0}};
        end*/
        // 从文件加载 ROM
        $readmemb(INIT_FILE, rom);

        // 仿真提示
       // $display("[%0t] INFO: rom loaded from %s", $time, INIT_FILE);
    end

    // 两拍延迟读出：
    // 第1拍：锁存地址
    always @(posedge clk) begin
        addr_d1 <= raddr;
    end

    // 第2拍：输出数据
    always @(posedge clk) begin
        // 安排局部量 rdout 的非阻塞更新；右侧使用本次过程求值时的数据。
        rdout   <= rom[addr_d1];
    end

endmodule