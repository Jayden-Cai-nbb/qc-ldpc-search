/*
 * 提供同步存储访问或ROM读取。
 * 读写使能、地址及数据均按本模块时钟规则使用。
 * 读出延迟必须由上层流水标签补偿，不能把同步读当成组合读。
 */
module tdp_bram #(
    // 可配置参数 DEPTH：用于树深度；按声明类型表示相应值。
    parameter DEPTH  = 16,
    parameter ADDR_W = 4,
    // 可配置参数 DATA_W：用于数据位宽；按声明类型表示相应值。
    parameter DATA_W = 8
)(
    // 输入接口 clk：用于时钟；按声明类型表示相应值。
    input  wire              clk,

    input  wire              we_a,
    // 输入接口 addr_a：用于地址；位段[ADDR_W-1:0]表示相应值。
    input  wire [ADDR_W-1:0] addr_a,
    // 输入接口 din_a：用于局部量；位段[DATA_W-1:0]表示相应值。
    input  wire [DATA_W-1:0] din_a,
    output reg  [DATA_W-1:0] dout_a,

    // 输入接口 we_b：用于局部量；按声明类型表示相应值。
    input  wire              we_b,
    input  wire [ADDR_W-1:0] addr_b,
    // 输入接口 din_b：用于局部量；位段[DATA_W-1:0]表示相应值。
    input  wire [DATA_W-1:0] din_b,
    // 输出接口 dout_b：用于局部量；位段[DATA_W-1:0]表示相应值。
    output reg  [DATA_W-1:0] dout_b
);

    (* ram_style = "block" *)
    // 过程变量 mem：用于存储数组；位段[DATA_W-1:0]表示相应值。
    reg [DATA_W-1:0] mem [0:DEPTH-1];

    always @(posedge clk) begin
        // 仅在 we_a 成立时进入下面分支，决定分支条件的处理路径。
        if (we_a)
            mem[addr_a] <= din_a;
        // 安排局部量 dout_a 的非阻塞更新；右侧使用本次过程求值时的数据。
        dout_a <= mem[addr_a];
    end

    always @(posedge clk) begin
        // 仅在 we_b 成立时进入下面分支，决定分支条件的处理路径。
        if (we_b)
            mem[addr_b] <= din_b;
        // 安排局部量 dout_b 的非阻塞更新；右侧使用本次过程求值时的数据。
        dout_b <= mem[addr_b];
    end

endmodule