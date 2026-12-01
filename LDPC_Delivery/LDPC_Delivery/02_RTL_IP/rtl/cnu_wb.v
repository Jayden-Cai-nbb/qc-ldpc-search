/*
 * 由已归一化的最小值状态重建当前边的新C2V。
 * 最小值所在边使用min2，其余边使用min1。
 * 总符号异或当前边符号用于排除自身，最后恢复补码表示。
 */
module cnu_wb_scalar #(
    // 可配置参数 C2V_W：用于校验到变量消息位宽；按声明类型表示相应值。
    parameter C2V_W  = 8,
    parameter ROWW_W = 4
)(
    // 输入接口 i_edge_idx：用于边索引；位段[ROWW_W-1:0]表示相应值。
    input  wire [ROWW_W-1:0]       i_edge_idx,
    input  wire                    i_v2c_sign,

    // 输入接口 i_sign_parity：用于符号奇偶；按声明类型表示相应值。
    input  wire                    i_sign_parity,
    input  wire [C2V_W-2:0]        i_min1_n,
    // 输入接口 i_min2_n：用于次小幅值项数；位段[C2V_W-2:0]表示相应值。
    input  wire [C2V_W-2:0]        i_min2_n,
    input  wire [ROWW_W-1:0]       i_idx_min1,

    // 输出接口 o_new_c2v：用于新值校验到变量消息；位段[C2V_W-1:0]表示相应值。
    output wire signed [C2V_W-1:0] o_new_c2v
);

    // 连接信号 w_out_sign：用于输出符号；按声明类型表示相应值。
    wire             w_out_sign;
    wire [C2V_W-2:0] w_use_mag;
    // 连接信号 w_tmp：用于局部量；位段[C2V_W-1:0]表示相应值。
    wire [C2V_W-1:0] w_tmp;

    assign w_out_sign = i_sign_parity ^ i_v2c_sign;
    // 为幅值 w_use_mag 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign w_use_mag  = (i_idx_min1 == i_edge_idx) ? i_min2_n : i_min1_n;
    assign w_tmp      = {1'b0, w_use_mag};

    // 为新值校验到变量消息 o_new_c2v 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    assign o_new_c2v  = w_out_sign ? (~w_tmp + 1'b1) : w_tmp;
endmodule
