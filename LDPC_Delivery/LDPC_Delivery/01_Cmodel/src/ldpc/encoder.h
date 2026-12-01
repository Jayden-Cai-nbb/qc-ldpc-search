/*
 * LDPC公共类型与接口定义。
 * 声明中的容量、位宽及字段顺序必须与实现文件一致。
 * 指针和数组的所有权由创建、释放及调用接口共同约定。
 */
#ifndef CMODELC_ENCODER_H
#define CMODELC_ENCODER_H

#include "matrix.h"

#include <stdint.h>

typedef struct {
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int type; /* 0=swap, 1=xor */
    int a;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int b;
} RowOp;

typedef struct {
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int m;
    int words;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int op_count;
    int op_cap;
    RowOp *ops;
} EncoderPlan;

EncoderPlan build_encoder_plan(const LdpcMatrix *m);
void free_encoder_plan(EncoderPlan *p);
void encode_systematic(const LdpcMatrix *m, const EncoderPlan *plan, uint8_t *cw);
void encode_systematic_with_rhs(const LdpcMatrix *m, const EncoderPlan *plan, uint8_t *cw, uint8_t *rhs);
void check_encoder_random_frames(const LdpcMatrix *m, const EncoderPlan *enc, const Args *a);

#endif
