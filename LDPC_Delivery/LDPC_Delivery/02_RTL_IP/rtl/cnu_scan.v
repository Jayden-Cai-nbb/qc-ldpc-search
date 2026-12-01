//========================================================
// 单步 CNU SCAN（标量）
//
// 维护：
// - sign_parity
// - min1
// - min2
// - idx_min1
//
// 并列最小值通过min2等于min1处理，不依赖额外唯一性标志。
//========================================================
/*
 * 扫描一条V2C边并更新校验节点的符号、最小值和次小值。
 * 这是组合模块，输出不额外寄存。
 * 幅值并列最小时让min2等于min1，排除自身后仍可得到正确幅值。
 */
module cnu_scan_step_scalar #(
    // 可配置参数 V2C_W：用于变量到校验消息位宽；按声明类型表示相应值。
    parameter V2C_W  = 10,
    parameter ROWW_W = 4,
    // 可配置参数 ABS_W：用于绝对值位宽；按声明类型表示相应值。
    parameter ABS_W  = V2C_W - 1
)(
    input  wire [ROWW_W-1:0]        i_edge_idx,
    // 输入接口 i_v2c：用于局部量；位段[V2C_W-1:0]表示相应值。
    input  wire signed [V2C_W-1:0]  i_v2c,

    input  wire                     i_sign_parity,
    // 输入接口 i_min1：用于局部量；位段[ABS_W-1:0]表示相应值。
    input  wire [ABS_W-1:0]         i_min1,
    input  wire [ABS_W-1:0]         i_min2,
    // 输入接口 i_idx_min1：用于索引最小幅值；位段[ROWW_W-1:0]表示相应值。
    input  wire [ROWW_W-1:0]        i_idx_min1,

    output reg                      o_sign_parity,
    // 输出接口 o_min1：用于局部量；位段[ABS_W-1:0]表示相应值。
    output reg  [ABS_W-1:0]         o_min1,
    output reg  [ABS_W-1:0]         o_min2,
    // 输出接口 o_idx_min1：用于索引最小幅值；位段[ROWW_W-1:0]表示相应值。
    output reg  [ROWW_W-1:0]        o_idx_min1
);
    wire             w_sign;
    // 连接信号 w_abs：用于绝对值；位段[ABS_W-1:0]表示相应值。
    wire [ABS_W-1:0] w_abs;

    // 更新符号 w_sign，供下面依赖该量的计算或存储访问使用。
    assign w_sign = i_v2c[V2C_W-1];
    assign w_abs  = w_sign ? (~i_v2c + 1'b1) : i_v2c[ABS_W-1:0];

    always @(*) begin
        // 通过按位异或形成符号奇偶 o_sign_parity；这里合并的是二进制关系，不产生算术进位。
        o_sign_parity = i_sign_parity ^ w_sign;
        o_min1        = i_min1;
        // 更新局部量 o_min2，供下面依赖该量的计算或存储访问使用。
        o_min2        = i_min2;
        o_idx_min1    = i_idx_min1;

        // 仅在 w_abs < i_min1 成立时进入下面分支，决定绝对值的处理路径。
        if (w_abs < i_min1) begin
            o_min1        = w_abs;
            // 更新局部量 o_min2，供下面依赖该量的计算或存储访问使用。
            o_min2        = i_min1;
            o_idx_min1    = i_edge_idx;
        end
        // 仅在 w_abs == i_min1 成立时进入下面分支，决定绝对值的处理路径。
        else if (w_abs == i_min1) begin
            // 出现重复最小值：此时“排除自己后”仍可能取到 min1
            o_min1        = i_min1;
            o_min2        = i_min1;
            // 更新索引最小幅值 o_idx_min1，供下面依赖该量的计算或存储访问使用。
            o_idx_min1    = i_idx_min1;
        end
        else if (w_abs < i_min2) begin
            // 更新局部量 o_min2，供下面依赖该量的计算或存储访问使用。
            o_min2        = w_abs;
        end
    end
endmodule


