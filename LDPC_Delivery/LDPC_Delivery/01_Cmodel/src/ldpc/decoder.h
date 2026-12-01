/*
 * LDPC公共类型与接口定义。
 * 声明中的容量、位宽及字段顺序必须与实现文件一致。
 * 指针和数组的所有权由创建、释放及调用接口共同约定。
 */
#ifndef CMODELC_DECODER_H
#define CMODELC_DECODER_H

#include "matrix.h"

#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint16_t *phys_idx;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    uint16_t *row_base;
    uint8_t *row_degree;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int max_row_degree;
    size_t msg_count;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    size_t triplet_count;
} DecoderPlan;

typedef struct {
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int8_t *rmsg;
    int16_t *q_cache;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    size_t msg_count;
    int q_cache_len;
} DecoderWorkspace;

DecoderPlan decoder_plan_create(const LdpcMatrix *m);
void decoder_plan_free(DecoderPlan *plan);
DecoderWorkspace decoder_workspace_create(const DecoderPlan *plan);
void decoder_workspace_free(DecoderWorkspace *ws);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int decode_nms_plan(const LdpcMatrix *m, const DecoderPlan *plan, DecoderWorkspace *ws, const int *input_llr, int *app, const Args *a);
int decode_nms(const LdpcMatrix *m, const int *input_llr, int *app, const Args *a);

#endif
