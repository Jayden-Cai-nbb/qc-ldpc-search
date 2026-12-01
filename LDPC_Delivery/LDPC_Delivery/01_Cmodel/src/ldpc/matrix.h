/*
 * LDPC公共类型与接口定义。
 * 声明中的容量、位宽及字段顺序必须与实现文件一致。
 * 指针和数组的所有权由创建、释放及调用接口共同约定。
 */
#ifndef CMODELC_MATRIX_H
#define CMODELC_MATRIX_H

#include "common.h"

#include <stdint.h>

typedef struct {
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int col;
    int shift;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int global;
} Edge;

typedef struct {
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int k;
    int n;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int z;
    int mb;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int nb;
    int edge_count;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int *row_degree;
    Edge **rows;
} LdpcMatrix;

LdpcMatrix load_matrix(const Args *a);
void free_matrix(LdpcMatrix *m);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int syndrome_ok(const LdpcMatrix *m, const int *app);
int syndrome_bits_ok(const LdpcMatrix *m, const uint8_t *bits);

#endif
