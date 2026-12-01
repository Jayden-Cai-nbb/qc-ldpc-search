/*
 * LDPC公共类型与接口定义。
 * 声明中的容量、位宽及字段顺序必须与实现文件一致。
 * 指针和数组的所有权由创建、释放及调用接口共同约定。
 */
#ifndef FEC_LDPC_FAST_H
#define FEC_LDPC_FAST_H
#include "../ldpc/decoder.h"

#define LDPC_FAST_VERSION "1.0.0"
enum ldpc_kernel { LDPC_KERNEL_AUTO=0, LDPC_KERNEL_PORTABLE=1, LDPC_KERNEL_REFERENCE=2 };
typedef struct LdpcFastWorkspace LdpcFastWorkspace;
/* The matrix and plan must remain immutable and alive until workspace_free.
   One workspace per concurrent decoder. No allocation during decoding.
   Original decoder.h, structures and golden implementation remain unchanged. */
LdpcFastWorkspace *ldpc_fast_workspace_create(const LdpcMatrix *matrix,const DecoderPlan *plan,enum ldpc_kernel kernel);
void ldpc_fast_workspace_free(LdpcFastWorkspace *work);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
size_t ldpc_fast_workspace_bytes(const LdpcFastWorkspace *work);
const char *ldpc_fast_backend(const LdpcFastWorkspace *work,const Args *args);
/* Returns iterations used, or -1 for invalid arguments.
   APP limit 1..32767, C2V limit 0..127; finite nonnegative alpha up to
   1.0000009 (including the reference's near-1 identity window).
   max_iter>=1, 1<=early_stop_min_iter<=max_iter. Input/output may alias.
   AUTO: SSE2 only for validated QC structure and bounded arithmetic;
   otherwise portable C. Define LDPC_DISABLE_SIMD to compile out intrinsics. */
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int ldpc_fast_decode(LdpcFastWorkspace *work,const int *input,int *app,const Args *args);
/* Canonical [row][bit][edge] C2V export for golden checks, outside timed decode. */
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int ldpc_fast_export_messages(const LdpcFastWorkspace *work,int8_t *messages,size_t capacity);
int ldpc_plan_syndrome_ok(const LdpcMatrix *matrix,const DecoderPlan *plan,const int *app);
#endif
