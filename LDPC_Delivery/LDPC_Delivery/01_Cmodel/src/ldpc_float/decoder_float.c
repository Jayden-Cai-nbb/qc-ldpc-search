#include "decoder_float.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * 按矩阵边数分配浮点消息和行缓存。
 * 浮点译码使用独立数组，不复用整数快核的量化消息。
 */
LdpcFloatWorkspace ldpc_float_workspace_create(const DecoderPlan *plan)
{
    // 更新局部量 ws，供下面依赖该量的计算或存储访问使用。
    LdpcFloatWorkspace ws = {0};
    if (!plan) return ws;
    // 更新数量 ws.msg_count，供下面依赖该量的计算或存储访问使用。
    ws.msg_count = plan->msg_count;
    ws.q_cache_len = plan->max_row_degree;
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    ws.rmsg = (float *)calloc(ws.msg_count, sizeof(float));
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    ws.q_cache = (float *)malloc((size_t)ws.q_cache_len * sizeof(float));
    if (!ws.rmsg || !ws.q_cache) ldpc_float_workspace_free(&ws);
    // 把 ws 作为本次调用结果交回上层，调用者按接口约定解释。
    return ws;
}

/*
 * 释放浮点译码消息与临时缓存。
 * 矩阵及输入输出缓冲仍由调用方管理。
 */
void ldpc_float_workspace_free(LdpcFloatWorkspace *ws)
{
    // 检查对象或本分支的前提，条件为 !ws；不满足后续要求时不继续使用对应数据。
    if (!ws) return;
    free(ws->rmsg); free(ws->q_cache);
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    memset(ws, 0, sizeof(*ws));
}

/*
 * 检查判决码字是否满足全部奇偶校验。
 * 每个校验方程按异或累积；发现一个非零综合症即可返回失败。
 * 校验通过只说明满足矩阵约束，不能保证判决等于原始发送帧。
 */
int ldpc_float_syndrome_ok(const LdpcMatrix *m, const DecoderPlan *plan, const float *app)
{
    // 把索引 index 置为初始零值或空值，避免沿用未准备的状态。
    size_t index = 0;
    /* Keep the delivered LDPC tie convention: APP == 0 decides bit 1. */
    for (int row = 0; row < m->mb; ++row) {
        // 更新局部量 degree，供下面依赖该量的计算或存储访问使用。
        int degree = plan->row_degree[row];
        for (int bit = 0; bit < m->z; ++bit) {
            // 把奇偶 parity 置为初始零值或空值，避免沿用未准备的状态。
            unsigned parity = 0;
            // 逐项推进局部量（j）；循环继续条件是 j < degree，边界及步长决定本轮覆盖范围。
            for (int j = 0; j < degree; ++j)
                parity ^= (unsigned)(app[plan->phys_idx[index++]] <= 0.0f);
            // 检查奇偶；当 parity 成立时走提前返回或错误处理分支。
            if (parity) return 0;
        }
    }
    return 1;
}

/*
 * 执行一帧分层归一化最小和译码。
 * 先用信道信息初始化APP，并清除本帧开始前的旧消息。
 * 每层先计算V2C、符号与两个最小幅值，再生成C2V并写回APP。
 * 层间立即使用更新结果，不能任意交换有数据依赖的层。
 * 返回实际完成的轮数；是否允许早停由传入配置决定。
 */
int ldpc_float_decode(const LdpcMatrix *m, const DecoderPlan *plan,
                      LdpcFloatWorkspace *ws, const float *input, float *app, const Args *args)
{
    // 检查对象或本分支的前提，条件为 !m || !plan || !ws || !input || !app || !args || !plan->phys_idx ||；不满足后续要求时不继续使用对应数据。
    if (!m || !plan || !ws || !input || !app || !args || !plan->phys_idx ||
        !ws->rmsg || !ws->q_cache || ws->msg_count != plan->msg_count ||
        ws->q_cache_len < plan->max_row_degree ||
        plan->msg_count != (size_t)m->edge_count*(size_t)m->z || args->max_iter < 1 ||
        args->early_stop_min_iter < 1 || args->early_stop_min_iter > args->max_iter ||
        !isfinite(args->alpha) || !isfinite(args->alpha2) ||
        // 安排归一化系数 args->alpha 的非阻塞更新；右侧使用本次过程求值时的数据。
        args->alpha <= 0 || args->alpha > 1 || args->alpha2 <= 0 || args->alpha2 > 1) return -1;
    for (int i = 0; i < m->n; ++i) {
        // 检查输入；当 !isfinite(input[i]) 成立时走提前返回或错误处理分支。
        if (!isfinite(input[i])) return -1;
        // 更新后验软值 app[i]，供下面依赖该量的计算或存储访问使用。
        app[i] = input[i];
    }
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    memset(ws->rmsg, 0, ws->msg_count*sizeof(float));
    for (int iter = 0; iter < args->max_iter; ++iter) {
        /* iter is zero-based: switch=20 means the 21st iteration. */
        // 更新归一化系数 alpha，供下面依赖该量的计算或存储访问使用。
        float alpha = (float)((args->alpha_switch > 0 && iter >= args->alpha_switch)
                              ? args->alpha2 : args->alpha);
        // 把局部量 base 置为初始零值或空值，避免沿用未准备的状态。
        size_t base = 0;
        // 逐项推进校验行（row）；循环继续条件是 row < m->mb，边界及步长决定本轮覆盖范围。
        for (int row = 0; row < m->mb; ++row) {
            int degree = plan->row_degree[row];
            // 逐项推进比特（bit）；循环继续条件是 bit < m->z，边界及步长决定本轮覆盖范围。
            for (int bit = 0; bit < m->z; ++bit) {
                // 更新最小幅值 min1，供下面依赖该量的计算或存储访问使用。
                float min1 = FLT_MAX, min2 = FLT_MAX;
                // 把符号 sign 置为初始零值或空值，避免沿用未准备的状态。
                unsigned sign = 0;
                int min_pos = -1;
                /* Cache V2C once, then reuse minima/sign for every outgoing edge. */
                // 逐项推进局部量（j）；循环继续条件是 j < degree，边界及步长决定本轮覆盖范围。
                for (int j = 0; j < degree; ++j) {
                    // 从打包总线提取相应位段形成局部量 q，位段位置必须与接口打包定义一致。
                    float q = app[plan->phys_idx[base+j]] - ws->rmsg[base+j];
                    float magnitude = fabsf(q);
                    // 更新V2C行缓存 ws->q_cache[j]，供下面依赖该量的计算或存储访问使用。
                    ws->q_cache[j] = q;
                    // 对符号 sign 执行异或合并，保留该变量此前的累计贡献。
                    sign ^= (unsigned)(q < 0.0f);
                    // 仅在 magnitude <= min1 成立时进入下面分支，决定最小幅值的处理路径。
                    if (magnitude <= min1) {min2 = min1; min1 = magnitude; min_pos = j;}
                    else if (magnitude < min2) min2 = magnitude;
                }
                // 更新局部量 scaled1，供下面依赖该量的计算或存储访问使用。
                float scaled1 = alpha*min1, scaled2 = alpha*min2;
                // 逐项推进局部量（j）；循环继续条件是 j < degree，边界及步长决定本轮覆盖范围。
                for (int j = 0; j < degree; ++j) {
                    // 更新局部量 q，供下面依赖该量的计算或存储访问使用。
                    float q = ws->q_cache[j];
                    float value = j == min_pos ? scaled2 : scaled1;
                    // 仅在 sign ^ (unsigned)(q < 0.0f) 成立时进入下面分支，决定符号的处理路径。
                    if (sign ^ (unsigned)(q < 0.0f)) value = -value;
                    // 更新C2V缓存 ws->rmsg[base+j]，供下面依赖该量的计算或存储访问使用。
                    ws->rmsg[base+j] = value;
                    app[plan->phys_idx[base+j]] = q + value;
                }
                // 对局部量 base 执行累加，保留该变量此前的累计贡献。
                base += (size_t)degree;
            }
        }
        /* Unbounded floating messages must not silently turn overflow/NaN into
         * hard decisions and apparently error-free simulation results. */
        for (int i = 0; i < m->n; ++i) if (!isfinite(app[i])) return -1;
        // 仅在 args->syndrome_check && iter+1 >= args->early_stop_min_iter && 成立时进入下面分支，决定迭代的处理路径。
        if (args->syndrome_check && iter+1 >= args->early_stop_min_iter &&
            ldpc_float_syndrome_ok(m, plan, app)) return iter+1;
    }
    // 把 args->max_iter 作为本次调用结果交回上层，调用者按接口约定解释。
    return args->max_iter;
}
