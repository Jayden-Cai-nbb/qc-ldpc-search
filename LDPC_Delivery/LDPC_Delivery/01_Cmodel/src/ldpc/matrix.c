#include "matrix.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * 把目录与矩阵文件名组成实际读取路径。
 * 检查输出容量，防止路径被截断后误读其他文件。
 */
static void join_path(char *out, size_t out_size, const char *dir, const char *path) {
    // 检查对象或本分支的前提，条件为 !dir || !dir[0] || !strcmp(dir, ".")；不满足后续要求时不继续使用对应数据。
    if (!dir || !dir[0] || !strcmp(dir, ".")) {
        snprintf(out, out_size, "%s", path);
        // 结束当前调用，后续语句不再执行。
        return;
    }
    // 仅在 path[0] == '/' || path[0] == '\\' || (path[0] && path[1] == ':') 成立时进入下面分支，决定候选路径的处理路径。
    if (path[0] == '/' || path[0] == '\\' || (path[0] && path[1] == ':')) {
        snprintf(out, out_size, "%s", path);
        // 结束当前调用，后续语句不再执行。
        return;
    }
    // 更新项数 n，供下面依赖该量的计算或存储访问使用。
    const size_t n = strlen(dir);
    // 为末项标志 last 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    const char last = n ? dir[n - 1] : '\0';
    snprintf(out, out_size, (last == '/' || last == '\\') ? "%s%s" : "%s/%s", dir, path);
}

/*
 * 释放矩阵各行的边数组及矩阵描述信息。
 * 矩阵被释放后，依赖它的编码与译码计划也不能继续使用。
 */
void free_matrix(LdpcMatrix *m) {
    // 检查对象或本分支的前提，条件为 !m；不满足后续要求时不继续使用对应数据。
    if (!m) return;
    if (m->rows) {
        // 逐项推进局部量（r）；循环继续条件是 r < m->mb，边界及步长决定本轮覆盖范围。
        for (int r = 0; r < m->mb; ++r) free(m->rows[r]);
    }
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    free(m->rows);
    free(m->row_degree);
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    memset(m, 0, sizeof(*m));
}

/*
 * 读取QC移位矩阵并建立逐行邻接表。
 * 负值表示空块，非负值表示循环移位；有效移位需落在Z的范围内。
 * 行度数与非零块总数用于后续计划和存储分配。
 */
LdpcMatrix load_matrix(const Args *a) {
    char path[4096];
    join_path(path, sizeof(path), a->matrix_dir, a->matrix_path);
    // 更新局部量 f，供下面依赖该量的计算或存储访问使用。
    FILE *f = fopen(path, "r");
    // 检查对象或本分支的前提，条件为 !f；不满足后续要求时不继续使用对应数据。
    if (!f) {
        perror(path);
        die("failed to open matrix");
    }

    LdpcMatrix m;
    memset(&m, 0, sizeof(m));
    // 更新局部量 m.k，供下面依赖该量的计算或存储访问使用。
    m.k = a->k;
    // 更新项数 m.n，供下面依赖该量的计算或存储访问使用。
    m.n = a->n;
    // 更新局部量 m.z，供下面依赖该量的计算或存储访问使用。
    m.z = a->z;
    m.nb = a->n / a->z;
    // 更新局部量 m.mb，供下面依赖该量的计算或存储访问使用。
    m.mb = m.nb - a->k / a->z;
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    m.row_degree = (int *)calloc((size_t)m.mb, sizeof(int));
    m.rows = (Edge **)calloc((size_t)m.mb, sizeof(Edge *));
    // 仅在 !m.row_degree || !m.rows 成立时进入下面分支，决定校验行的处理路径。
    if (!m.row_degree || !m.rows) die("alloc matrix");

    char line[8192];
    // 把局部量 r 置为初始零值或空值，避免沿用未准备的状态。
    int r = 0;
    // 在 r < m.mb && fgets(line, sizeof(line), f) 条件下继续推进；循环体负责改变判断所用的状态。
    while (r < m.mb && fgets(line, sizeof(line), f)) {
        char *p = line;
        // 把局部量 vals 置为初始零值或空值，避免沿用未准备的状态。
        int vals = 0;
        // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
        int shifts[256];
        // 仅在 m.nb > 256 成立时进入下面分支，决定分支条件的处理路径。
        if (m.nb > 256) die("nb too large for parser");
        while (*p) {
            // 把局部量 end 置为初始零值或空值，避免沿用未准备的状态。
            char *end = NULL;
            // 更新局部量 v，供下面依赖该量的计算或存储访问使用。
            long v = strtol(p, &end, 10);
            // 仅在 end == p 成立时进入下面分支，决定分支条件的处理路径。
            if (end == p) break;
            if (vals >= m.nb) die("too many columns in matrix row");
            // 更新局部量 shifts[vals++]，供下面依赖该量的计算或存储访问使用。
            shifts[vals++] = (int)v;
            // 更新局部量 p，供下面依赖该量的计算或存储访问使用。
            p = end;
        }
        if (vals == 0) continue;
        // 仅在 vals != m.nb 成立时进入下面分支，决定分支条件的处理路径。
        if (vals != m.nb) die("matrix row has wrong number of columns");
        // 把行度数 deg 置为初始零值或空值，避免沿用未准备的状态。
        int deg = 0;
        // 逐项推进局部量（c）；循环继续条件是 c < m.nb，边界及步长决定本轮覆盖范围。
        for (int c = 0; c < m.nb; ++c) {
            if (shifts[c] >= 0) ++deg;
            // 仅在 shifts[c] >= m.z 成立时进入下面分支，决定分支条件的处理路径。
            if (shifts[c] >= m.z) die("matrix shift >= z");
        }
        // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
        m.rows[r] = (Edge *)calloc((size_t)deg, sizeof(Edge));
        // 仅在 !m.rows[r] 成立时进入下面分支，决定分支条件的处理路径。
        if (!m.rows[r]) die("alloc row edges");
        m.row_degree[r] = deg;
        // 把局部量 j 置为初始零值或空值，避免沿用未准备的状态。
        int j = 0;
        // 逐项推进局部量（c）；循环继续条件是 c < m.nb，边界及步长决定本轮覆盖范围。
        for (int c = 0; c < m.nb; ++c) {
            if (shifts[c] >= 0) {
                // 更新列块 m.rows[r][j].col，供下面依赖该量的计算或存储访问使用。
                m.rows[r][j].col = c;
                // 更新循环移位 m.rows[r][j].shift，供下面依赖该量的计算或存储访问使用。
                m.rows[r][j].shift = shifts[c];
                // 更新局部量 m.rows[r][j].global，供下面依赖该量的计算或存储访问使用。
                m.rows[r][j].global = m.edge_count++;
                ++j;
            }
        }
        ++r;
    }
    fclose(f);
    if (r != m.mb) die("matrix row count mismatch");
    // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
    printf("[MATRIX] mb=%d nb=%d z=%d edges=%d\n", m.mb, m.nb, m.z, m.edge_count);
    // 把 m 作为本次调用结果交回上层，调用者按接口约定解释。
    return m;
}

/*
 * 检查判决码字是否满足全部奇偶校验。
 * 每个校验方程按异或累积；发现一个非零综合症即可返回失败。
 * 校验通过只说明满足矩阵约束，不能保证判决等于原始发送帧。
 */
int syndrome_ok(const LdpcMatrix *m, const int *app) {
    // 逐项推进局部量（r）；循环继续条件是 r < m->mb，边界及步长决定本轮覆盖范围。
    for (int r = 0; r < m->mb; ++r) {
        for (int bit = 0; bit < m->z; ++bit) {
            // 把奇偶 parity 置为初始零值或空值，避免沿用未准备的状态。
            int parity = 0;
            for (int j = 0; j < m->row_degree[r]; ++j) {
                // 更新局部量 e，供下面依赖该量的计算或存储访问使用。
                const Edge e = m->rows[r][j];
                // 更新局部量 rot，供下面依赖该量的计算或存储访问使用。
                const int rot = (bit + e.shift) % m->z;
                parity ^= hard_bit(app[e.col * m->z + rot]);
            }
            // 检查奇偶；当 parity 成立时走提前返回或错误处理分支。
            if (parity) return 0;
        }
    }
    return 1;
}

/*
 * 检查判决码字是否满足全部奇偶校验。
 * 每个校验方程按异或累积；发现一个非零综合症即可返回失败。
 * 校验通过只说明满足矩阵约束，不能保证判决等于原始发送帧。
 */
int syndrome_bits_ok(const LdpcMatrix *m, const uint8_t *bits) {
    // 逐项推进局部量（r）；循环继续条件是 r < m->mb，边界及步长决定本轮覆盖范围。
    for (int r = 0; r < m->mb; ++r) {
        for (int bit = 0; bit < m->z; ++bit) {
            // 把奇偶 parity 置为初始零值或空值，避免沿用未准备的状态。
            int parity = 0;
            for (int j = 0; j < m->row_degree[r]; ++j) {
                // 更新局部量 e，供下面依赖该量的计算或存储访问使用。
                const Edge e = m->rows[r][j];
                // 更新局部量 rot，供下面依赖该量的计算或存储访问使用。
                const int rot = (bit + e.shift) % m->z;
                parity ^= (int)(bits[e.col * m->z + rot] & 1U);
            }
            // 检查奇偶；当 parity 成立时走提前返回或错误处理分支。
            if (parity) return 0;
        }
    }
    return 1;
}
