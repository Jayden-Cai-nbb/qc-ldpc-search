#include "common.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*
 * 报告不可继续的错误并结束程序。
 * 只用于命令行模型的致命错误，不返回正常结果。
 */
void die(const char *msg) {
    // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
    fprintf(stderr, "[FATAL] %s\n", msg);
    exit(1);
}

/*
 * 把输入限制在调用方给定的数值范围。
 * 限幅后再存入目标容器，避免窄位写回时发生回绕。
 */
int sat_int(int v, int limit) {
    // 检查限幅上限；当 v > limit 成立时走提前返回或错误处理分支。
    if (v > limit) return limit;
    if (v < -limit) return -limit;
    return v;
}

/*
 * 按LDPC约定把APP变成硬判决。
 * APP大于0判0；APP等于0或小于0判1，零值规则也属于模型定义。
 */
int hard_bit(int llr) {
    return llr <= 0 ? 1 : 0;
}

/*
 * 读取按64位字打包的单个二进制位。
 * 先选所在字，再根据字内偏移提取最低一位。
 */
int bit_get_u64(const uint64_t *row, int idx) {
    return (int)((row[idx >> 6] >> (idx & 63)) & 1ULL);
}

/*
 * 修改按64位字打包的指定二进制位。
 * 掩码只影响该位置，不改变同一字中的其他位。
 */
void bit_set_u64(uint64_t *row, int idx) {
    row[idx >> 6] |= 1ULL << (idx & 63);
}

/*
 * 推进伪随机发生器并返回一个随机字。
 * 状态通过参数保存在调用方，同一种子及相同调用顺序可以重现输入。
 */
unsigned long long rng_next_u64(unsigned long long *state) {
    // 更新局部量 x，供下面依赖该量的计算或存储访问使用。
    unsigned long long x = *state;
    x ^= x >> 12;
    // 对局部量 x 执行异或合并，保留该变量此前的累计贡献。
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    // 把 x * 2685821657736338717ULL 作为本次调用结果交回上层，调用者按接口约定解释。
    return x * 2685821657736338717ULL;
}

/*
 * 把随机整数映射到开区间内的均匀数。
 * 避免后续对数计算遇到零输入。
 */
static double rng_uniform_open(unsigned long long *state) {
    // 更新局部量 x，供下面依赖该量的计算或存储访问使用。
    const unsigned long long x = rng_next_u64(state);
    return ((x >> 11) + 1.0) * (1.0 / 9007199254740994.0);
}

/*
 * 由均匀随机数生成高斯噪声样本。
 * 噪声方差由调用方另行缩放，此处不计算编码增益。
 */
double rng_gauss(unsigned long long *state) {
    // 更新局部量 u1，供下面依赖该量的计算或存储访问使用。
    const double u1 = rng_uniform_open(state);
    const double u2 = rng_uniform_open(state);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/*
 * 执行最近整数舍入，半整数远离零。
 * 正负输入采用对称规则，不能直接用向零截断替代。
 */
int round_away_from_zero(double x) {
    // 检查分支条件；当 x >= 0.0 成立时走提前返回或错误处理分支。
    if (x >= 0.0) return (int)(x + 0.5);
    return -(int)((-x) + 0.5);
}
