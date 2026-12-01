/*
 * LDPC公共类型与接口定义。
 * 声明中的容量、位宽及字段顺序必须与实现文件一致。
 * 指针和数组的所有权由创建、释放及调用接口共同约定。
 */
#ifndef CMODELC_COMMON_H
#define CMODELC_COMMON_H

#include <stdint.h>

typedef struct {
    const char *matrix_path;
    const char *matrix_dir;
    const char *out_path;
    const char *final11_summary_path;
    const char *snrs_csv;
    const char *src_mode;
    const char *input_llr_path;
    const char *dump_app_path;
    const char *input_mem_path;
    const char *output_mem_path;
    const char *output_bits_path;
    const char *rtl_out_path;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int k;
    int n;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int z;
    int mode;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int final11_smoke;
    int decoder_bench;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int bench_full_output;
    int bench_warmup_frames;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int max_iter;
    int target_fe;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int target_info_fe;
    int max_frames;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int min_frames;
    int app_limit;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int c2v_limit;
    int early_stop_min_iter;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int syndrome_check;
    int check_encoder_frames;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int verify_codeword;
    int alpha_switch;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    unsigned long long seed;
    double alpha;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    double alpha2;
    double cpu_mhz;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    double llr_scale;
    double snr_start;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    double snr_stop;
    double snr_step;
} Args;

typedef struct {
    int frames;
    long long bits;
    long long bit_err;
    long long info_bits;
    long long info_bit_err;
    long long parity_bits;
    long long parity_bit_err;
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    int frame_err;
    int info_frame_err;
    long long iter_sum;
} PointStat;

void die(const char *msg);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int sat_int(int v, int limit);
int hard_bit(int llr);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int bit_get_u64(const uint64_t *row, int idx);
void bit_set_u64(uint64_t *row, int idx);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
unsigned long long rng_next_u64(unsigned long long *state);
double rng_gauss(unsigned long long *state);
// 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
int round_away_from_zero(double x);

#endif
