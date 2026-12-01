#include "encoder.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * 释放编码器预计算的消元操作序列。
 * 操作表只在计划存活期间有效。
 */
void free_encoder_plan(EncoderPlan *p) {
    // 检查对象或本分支的前提，条件为 !p；不满足后续要求时不继续使用对应数据。
    if (!p) return;
    free(p->ops);
    memset(p, 0, sizeof(*p));
}

/*
 * 把一条行交换或行异或操作记入编码计划。
 * 容量不足时扩大操作数组；记录顺序必须与后续回放一致。
 */
static void encoder_add_op(EncoderPlan *p, int type, int a, int b) {
    // 仅在 p->op_count == p->op_cap 成立时进入下面分支，决定数量、输出容量的处理路径。
    if (p->op_count == p->op_cap) {
        int next = p->op_cap ? p->op_cap * 2 : 4096;
        // 更新局部量 ops，供下面依赖该量的计算或存储访问使用。
        RowOp *ops = (RowOp *)realloc(p->ops, (size_t)next * sizeof(RowOp));
        if (!ops) die("alloc encoder ops");
        // 更新局部量 p->ops，供下面依赖该量的计算或存储访问使用。
        p->ops = ops;
        // 更新输出容量 p->op_cap，供下面依赖该量的计算或存储访问使用。
        p->op_cap = next;
    }
    p->ops[p->op_count].type = type;
    // 更新局部量 p->ops[p->op_count].a，供下面依赖该量的计算或存储访问使用。
    p->ops[p->op_count].a = a;
    p->ops[p->op_count].b = b;
    // 推进数量 op_count，与本次已完成的处理项保持同步。
    p->op_count++;
}

/*
 * 对打包的二进制矩阵行执行逐字异或。
 * 这是GF(2)加法，不产生整数进位。
 */
static void xor_words(uint64_t *dst, const uint64_t *src, int words) {
    for (int i = 0; i < words; ++i) dst[i] ^= src[i];
}

EncoderPlan build_encoder_plan(const LdpcMatrix *m) {
    /*
     * 作用：为系统编码预计算奇偶子矩阵H2的GF(2)消元步骤。
     * QC-LDPC校验矩阵按列分成信息部分H1和奇偶部分H2。
     * 系统编码需要求解H2*p=H1*u，其中u为信息位、p为奇偶位。
     *
     * plan.m等于校验方程数n-k，也等于待求奇偶位数。
     * H2使用uint64_t位图逐行保存，减少GF(2)行异或的循环次数。
     * words是每行位图所需的64 bit字数量。
     *
     * rows数组仅用于构造计划，函数返回前会全部释放。
     * plan.ops保存消元过程中对行执行的交换和异或操作。
     * 运行时只需对右端项重放这些操作，不再保存消元后的大矩阵。
     *
     * info_cols等于K/Z，前info_cols个QC列属于信息部分。
     * 其余QC列属于奇偶部分，并被展开成H2的普通二进制列。
     * 对每个基矩阵行和每个z位置生成一个校验方程eq。
     *
     * 非空QC元素通过rot=(bit+shift) mod Z定位展开变量。
     * 奇偶变量下标需要减去信息列数量，再映射到0到m-1。
     * bit_set_u64把该GF(2)系数设置为1。
     *
     * 消元按列寻找pivot，rank表示已经确定的主元行数量。
     * 如果当前列在剩余行中没有1，该列无法提供新主元并被跳过。
     * 找到pivot后，必要时与rank行交换。
     * 交换动作记录为type=0，参数为两条行号。
     *
     * 随后对除rank行外的所有含1行执行异或消元。
     * 异或动作记录为type=1，表示目标行异或主元行。
     * 使用全消元而非仅向下消元，使最终H2化为单位矩阵。
     * 这样重放相同行操作后，右端项即为奇偶位解。
     *
     * 每确认一个主元后rank加1。
     * 完整系统编码要求H2满秩，因此最终rank必须等于m。
     * 若H2奇异，当前通用系统编码器无法唯一求出奇偶位并立即报错。
     *
     * 计划构造与具体信息帧无关，可以供任意数量的随机帧复用。
     * plan.ops通过按需扩容保存，调用者最终用free_encoder_plan释放。
     * 输出日志中的rank和ops数量用于检查矩阵变化是否影响编码结构。
     *
     * 所有运算均在GF(2)上进行：加法等价于异或，不存在进位。
     * 位图只改变存储效率，不改变展开后二进制校验矩阵的定义。
     * 本函数不生成码字，只准备encode_systematic所需的固定计划。
     *
     * 行交换和行异或都记录原始行号，而不是指针地址。
     * 因而计划可以安全重放到每一帧独立的rhs字节数组。
     * 操作顺序与构造时完全一致，不能排序或合并后再执行。
     *
     * H2位图在消元完成后理论上为单位阵。
     * 本实现用rank满秩检查代替逐元素单位阵检查以减少构造开销。
     * 若矩阵文件列顺序改变，H2也会改变并必须重新生成计划。
     *
     * 计划构造可能比单帧编码昂贵，但只在加载模式时执行一次。
     * 长时间BER仿真通过复用计划摊销这部分固定开销。
     * 该设计也是软件编码时延统计必须区分计划构造和逐帧编码的原因。
     */
    EncoderPlan plan;
    memset(&plan, 0, sizeof(plan));
    plan.m = m->n - m->k;
    plan.words = (plan.m + 63) / 64;
    uint64_t **rows = (uint64_t **)calloc((size_t)plan.m, sizeof(uint64_t *));
    if (!rows) die("alloc encoder rows");
    for (int r = 0; r < plan.m; ++r) {
        rows[r] = (uint64_t *)calloc((size_t)plan.words, sizeof(uint64_t));
        if (!rows[r]) die("alloc encoder row");
    }

    const int info_cols = m->k / m->z;
    for (int r = 0; r < m->mb; ++r) {
        for (int bit = 0; bit < m->z; ++bit) {
            const int eq = r * m->z + bit;
            for (int j = 0; j < m->row_degree[r]; ++j) {
                const Edge e = m->rows[r][j];
                if (e.col < info_cols) continue;
                const int rot = (bit + e.shift) % m->z;
                const int var = (e.col - info_cols) * m->z + rot;
                bit_set_u64(rows[eq], var);
            }
        }
    }

    int rank = 0;
    for (int col = 0; col < plan.m; ++col) {
        int pivot = -1;
        for (int r = rank; r < plan.m; ++r) {
            if (bit_get_u64(rows[r], col)) {
                pivot = r;
                break;
            }
        }
        if (pivot < 0) continue;
        if (pivot != rank) {
            uint64_t *tmp = rows[pivot];
            rows[pivot] = rows[rank];
            rows[rank] = tmp;
            encoder_add_op(&plan, 0, pivot, rank);
        }
        for (int r = 0; r < plan.m; ++r) {
            if (r != rank && bit_get_u64(rows[r], col)) {
                xor_words(rows[r], rows[rank], plan.words);
                encoder_add_op(&plan, 1, r, rank);
            }
        }
        rank++;
    }
    for (int r = 0; r < plan.m; ++r) free(rows[r]);
    free(rows);
    if (rank != plan.m) die("H2 is singular; generic systematic encoder cannot build plan");
    printf("[ENCODER] H2 rank=%d ops=%d\n", rank, plan.op_count);
    return plan;
}

/*
 * 根据原始信息位构造校验位方程右端。
 * 同一校验方程内的信息贡献按异或累积。
 */
static void fill_encoder_rhs(const LdpcMatrix *m, uint8_t *cw, uint8_t *rhs) {
    // 更新信息 info_cols，供下面依赖该量的计算或存储访问使用。
    const int info_cols = m->k / m->z;
    memset(rhs, 0, (size_t)(m->n - m->k));
    // 逐项推进局部量（r）；循环继续条件是 r < m->mb，边界及步长决定本轮覆盖范围。
    for (int r = 0; r < m->mb; ++r) {
        // 逐项推进比特（bit）；循环继续条件是 bit < m->z，边界及步长决定本轮覆盖范围。
        for (int bit = 0; bit < m->z; ++bit) {
            const int eq = r * m->z + bit;
            // 把奇偶 parity 置为初始零值或空值，避免沿用未准备的状态。
            int parity = 0;
            // 逐项推进局部量（j）；循环继续条件是 j < m->row_degree[r]，边界及步长决定本轮覆盖范围。
            for (int j = 0; j < m->row_degree[r]; ++j) {
                const Edge e = m->rows[r][j];
                // 仅在 e.col >= info_cols 成立时进入下面分支，决定列块、信息的处理路径。
                if (e.col >= info_cols) continue;
                // 更新局部量 rot，供下面依赖该量的计算或存储访问使用。
                const int rot = (bit + e.shift) % m->z;
                parity ^= (int)(cw[e.col * m->z + rot] & 1U);
            }
            // 更新局部量 rhs[eq]，供下面依赖该量的计算或存储访问使用。
            rhs[eq] = (uint8_t)(parity & 1);
        }
    }
}

/*
 * 按保存的操作顺序求解当前帧的校验位。
 * 计划为只读，右端向量由当前帧独占并原地更新。
 */
static void apply_encoder_plan(const EncoderPlan *plan, uint8_t *rhs) {
    // 逐项推进局部量（i）；循环继续条件是 i < plan->op_count，边界及步长决定本轮覆盖范围。
    for (int i = 0; i < plan->op_count; ++i) {
        const RowOp op = plan->ops[i];
        // 仅在 op.type == 0 成立时进入下面分支，决定分支条件的处理路径。
        if (op.type == 0) {
            // 更新局部量 tmp，供下面依赖该量的计算或存储访问使用。
            uint8_t tmp = rhs[op.a];
            // 更新局部量 rhs[op.a]，供下面依赖该量的计算或存储访问使用。
            rhs[op.a] = rhs[op.b];
            rhs[op.b] = tmp;
        } else {
            // 对局部量 rhs[op.a] 执行异或合并，保留该变量此前的累计贡献。
            rhs[op.a] ^= rhs[op.b];
        }
    }
}

void encode_systematic_with_rhs(const LdpcMatrix *m, const EncoderPlan *plan, uint8_t *cw, uint8_t *rhs) {
    /*
     * cw的前K位在调用前已经填入信息位。
     * 第一步计算H1*u，得到每个校验方程的右端项rhs。
     * 第二步重放H2消元计划，把rhs转换成奇偶位解p。
     * 最后把p复制到cw的后n-k位，形成系统码字[u|p]。
     * rhs由调用者提供以便多帧复用，避免每帧重新分配临时数组。
     * 编码后可用syndrome_bits_ok验证H*c等于零。
     */
    fill_encoder_rhs(m, cw, rhs);
    apply_encoder_plan(plan, rhs);
    memcpy(cw + m->k, rhs, (size_t)plan->m);
}

/*
 * 生成前K位为信息位、后续为校验位的系统码字。
 * 利用编码计划解出校验位，不把校验位加入信息位BER分母。
 */
void encode_systematic(const LdpcMatrix *m, const EncoderPlan *plan, uint8_t *cw) {
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    uint8_t *rhs = (uint8_t *)calloc((size_t)plan->m, sizeof(uint8_t));
    if (!rhs) die("alloc encoder rhs");
    encode_systematic_with_rhs(m, plan, cw, rhs);
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    free(rhs);
}

/*
 * 用随机信息检查编码结果是否满足全部校验方程。
 * 这是编码器正确性检查，不是带噪译码性能统计。
 */
void check_encoder_random_frames(const LdpcMatrix *m, const EncoderPlan *enc, const Args *a) {
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    uint8_t *cw = (uint8_t *)calloc((size_t)m->n, sizeof(uint8_t));
    if (!cw) die("alloc encoder check codeword");
    // 为状态 state 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    unsigned long long state = a->seed ? a->seed : 1ULL;
    // 逐项推进局部量（f）；循环继续条件是 f < a->check_encoder_frames，边界及步长决定本轮覆盖范围。
    for (int f = 0; f < a->check_encoder_frames; ++f) {
        // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
        memset(cw, 0, (size_t)m->n);
        for (int i = 0; i < m->k; ++i) cw[i] = (uint8_t)(rng_next_u64(&state) & 1ULL);
        encode_systematic(m, enc, cw);
        // 仅在 !syndrome_bits_ok(m, cw) 成立时进入下面分支，决定比特数组的处理路径。
        if (!syndrome_bits_ok(m, cw)) {
            free(cw);
            die("encoder self-check failed");
        }
    }
    // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
    printf("[ENCODER-CHECK] frames=%d syndrome_ok=1\n", a->check_encoder_frames);
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    free(cw);
}
