/*
 * LDPC公共类型与接口定义。
 * 声明中的容量、位宽及字段顺序必须与实现文件一致。
 * 指针和数组的所有权由创建、释放及调用接口共同约定。
 */
#ifndef FEC_LDPC_FLOAT_H
#define FEC_LDPC_FLOAT_H
#include "../ldpc/decoder.h"

/* Float32 layered NMS. Shares the immutable QC address plan with fixed NMS.
 * No quantization, rounding to integers, or artificial message saturation.
 * Workspace is reusable between frames; each decode clears prior C2V state. */
typedef struct {
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    float *rmsg;
    float *q_cache;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    size_t msg_count;
    int q_cache_len;
} LdpcFloatWorkspace;

LdpcFloatWorkspace ldpc_float_workspace_create(const DecoderPlan *plan);
void ldpc_float_workspace_free(LdpcFloatWorkspace *ws);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int ldpc_float_syndrome_ok(const LdpcMatrix *m, const DecoderPlan *plan, const float *app);
/* Returns actual iterations, or -1 for invalid arguments/nonfinite arithmetic. */
int ldpc_float_decode(const LdpcMatrix *m, const DecoderPlan *plan,
                      LdpcFloatWorkspace *ws, const float *input, float *app, const Args *args);
#endif
