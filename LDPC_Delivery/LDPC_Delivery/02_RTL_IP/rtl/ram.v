/*
 * 提供同步存储访问或ROM读取。
 * 读写使能、地址及数据均按本模块时钟规则使用。
 * 读出延迟必须由上层流水标签补偿，不能把同步读当成组合读。
 */
module ram #(
    // 可配置参数 DEPTH：用于树深度；按声明类型表示相应值。
    parameter DEPTH     = 1024,
    parameter ADDR_W    = $clog2(DEPTH),
    // 可配置参数 DATA_W：用于数据位宽；按声明类型表示相应值。
    parameter DATA_W    = 8
)(
    // 输入接口 clk：用于时钟；按声明类型表示相应值。
    input  wire                  clk,

    // 读端口
    input  wire [ADDR_W-1:0]     rd_addr,
    output reg  [DATA_W-1:0]     rd_data,

    // 写端口
    input  wire                  wr_en,
    // 输入接口 wr_addr：用于写地址；位段[ADDR_W-1:0]表示相应值。
    input  wire [ADDR_W-1:0]     wr_addr,
    // 输入接口 wr_data：用于写数据；位段[DATA_W-1:0]表示相应值。
    input  wire [DATA_W-1:0]     wr_data
);

    (* ram_style = "block" *) reg [DATA_W-1:0] mem [0:DEPTH-1];
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    integer i;

    initial begin
        for (i = 0; i < DEPTH; i = i + 1)
            // 更新存储数组 mem[i]，供下面依赖该量的计算或存储访问使用。
            mem[i] = {DATA_W{1'b0}};
    end
    // 同步读
    always @(posedge clk) begin
        // 安排读数据 rd_data 的非阻塞更新；右侧使用本次过程求值时的数据。
        rd_data <= mem[rd_addr];
    end
   //同步写
    always @(posedge clk) begin
        if (wr_en) begin
            // 安排存储数组 mem[wr_addr] 的非阻塞更新；右侧使用本次过程求值时的数据。
            mem[wr_addr] <= wr_data;
        end
    end

endmodule
// Read-enable variant: preserves the pending output word under downstream stalls.
/*
 * 提供同步存储访问或ROM读取。
 * 读写使能、地址及数据均按本模块时钟规则使用。
 * 读出延迟必须由上层流水标签补偿，不能把同步读当成组合读。
 */
module ram_ce #(
    // 可配置参数 DEPTH：用于树深度；按声明类型表示相应值。
    parameter DEPTH=1024, ADDR_W=$clog2(DEPTH), DATA_W=8
)(
    input wire clk, input wire rd_en,
    // 输入接口 rd_addr：用于读地址；位段[ADDR_W-1:0]表示相应值。
    input wire [ADDR_W-1:0] rd_addr,
    output reg [DATA_W-1:0] rd_data,
    // 输入接口 wr_addr：用于写地址；位段[ADDR_W-1:0]表示相应值。
    input wire wr_en, input wire [ADDR_W-1:0] wr_addr,
    input wire [DATA_W-1:0] wr_data
);
    // 从打包总线提取相应位段形成局部量 ram_style，位段位置必须与接口打包定义一致。
    (* ram_style="block" *) reg [DATA_W-1:0] mem[0:DEPTH-1];
    integer i;
    // 把局部量 i 置为初始零值或空值，避免沿用未准备的状态。
    initial for(i=0;i<DEPTH;i=i+1)mem[i]={DATA_W{1'b0}};
    always @(posedge clk)if(rd_en)rd_data<=mem[rd_addr];
    // 安排存储数组 mem[wr_addr] 的非阻塞更新；右侧使用本次过程求值时的数据。
    always @(posedge clk)if(wr_en)mem[wr_addr]<=wr_data;
endmodule
