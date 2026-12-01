#include "decoder.h"

#include <math.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

DecoderPlan decoder_plan_create(const LdpcMatrix *m) {
    /*
     * 作用：把QC基矩阵预展开成译码循环直接使用的物理地址表。
     * 这样每帧、每次迭代都不必重复执行列号、循环移位和取模运算。
     *
     * msg_count表示所有校验节点到变量节点消息的总数。
     * 每个基矩阵非空元素会提升为Z条边，因此总数为edge_count乘Z。
     * triplet_count与msg_count相同，保留独立字段便于表达地址表长度。
     *
     * phys_idx按“基矩阵行、行内z位置、行内边”顺序连续保存。
     * 其中每个元素给出该边最终访问的APP物理下标。
     * row_base记录每个基矩阵行在第一组z位置中的起始偏移。
     * row_degree记录对应基矩阵行的非空元素个数。
     * max_row_degree用于确定后续q_cache临时缓冲区的最小容量。
     *
     * QC移位采用rot=(bit+shift) mod Z。
     * 物理变量节点地址采用col*Z+rot。
     * 这种展开顺序必须与decode_nms_plan中的base_idx推进方式一致。
     *
     * 当前计划使用uint16_t保存物理地址和消息偏移。
     * 因此在分配前检查码长和消息总数是否超出16 bit范围。
     * 如果未来支持更长码，应同步扩宽decoder.h中的索引类型。
     *
     * 本函数只生成与矩阵有关的只读计划，不保存帧相关状态。
     * 一个计划可以在多帧仿真和性能基准中重复使用。
     * 返回计划的内存所有权交给调用者。
     * 调用者必须使用decoder_plan_free释放三个动态数组。
     *
     * 末尾的cursor检查用于确认地址展开数量与理论消息数完全一致。
     * 若不一致，说明矩阵度数、边计数或循环展开存在内部错误。
     */
    DecoderPlan plan;
    plan.msg_count = (size_t)m->edge_count * (size_t)m->z;
    plan.triplet_count = plan.msg_count;
    plan.max_row_degree = 0;
    if (m->n > 65535 || plan.msg_count > 65535) die("decoder 16-bit plan index overflow");
    plan.phys_idx = (uint16_t *)malloc(plan.triplet_count * sizeof(uint16_t));
    plan.row_base = (uint16_t *)malloc((size_t)m->mb * sizeof(uint16_t));
    plan.row_degree = (uint8_t *)malloc((size_t)m->mb * sizeof(uint8_t));
    if (!plan.phys_idx || !plan.row_base || !plan.row_degree) die("alloc decoder plan");
    int cursor = 0;
    for (int row = 0; row < m->mb; ++row) {
        const int deg = m->row_degree[row];
        if (deg > 255) die("decoder row degree overflow");
        if (deg > plan.max_row_degree) plan.max_row_degree = deg;
        plan.row_base[row] = (uint16_t)cursor;
        plan.row_degree[row] = (uint8_t)deg;
        for (int bit = 0; bit < m->z; ++bit) {
            for (int j = 0; j < deg; ++j) {
                const Edge e = m->rows[row][j];
                const int rot = (bit + e.shift) % m->z;
                plan.phys_idx[cursor] = (uint16_t)(e.col * m->z + rot);
                ++cursor;
            }
        }
    }
    if ((size_t)cursor != plan.triplet_count) die("decoder plan triplet mismatch");
    return plan;
}

/*
 * 释放译码地址计划持有的数组。
 * 同时清除指针和长度，避免释放后继续使用悬空地址。
 */
void decoder_plan_free(DecoderPlan *plan) {
    // 检查对象或本分支的前提，条件为 !plan；不满足后续要求时不继续使用对应数据。
    if (!plan) return;
    free(plan->phys_idx);
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    free(plan->row_base);
    free(plan->row_degree);
    // 把展开边物理地址 plan->phys_idx 置为初始零值或空值，避免沿用未准备的状态。
    plan->phys_idx = NULL;
    plan->row_base = NULL;
    plan->row_degree = NULL;
    // 把校验行 plan->max_row_degree 置为初始零值或空值，避免沿用未准备的状态。
    plan->max_row_degree = 0;
    plan->msg_count = 0;
    // 把数量 plan->triplet_count 置为初始零值或空值，避免沿用未准备的状态。
    plan->triplet_count = 0;
}

/*
 * 按计划分配C2V消息及单行临时消息缓存。
 * 每个并行译码实例应使用独立工作区，避免帧间互相覆盖。
 */
DecoderWorkspace decoder_workspace_create(const DecoderPlan *plan) {
    DecoderWorkspace ws;
    // 更新数量 ws.msg_count，供下面依赖该量的计算或存储访问使用。
    ws.msg_count = plan->msg_count;
    ws.q_cache_len = plan->max_row_degree;
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    ws.rmsg = (int8_t *)malloc(ws.msg_count * sizeof(int8_t));
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    ws.q_cache = (int16_t *)malloc((size_t)ws.q_cache_len * sizeof(int16_t));
    if (!ws.rmsg || !ws.q_cache) die("alloc decoder workspace");
    // 把 ws 作为本次调用结果交回上层，调用者按接口约定解释。
    return ws;
}

/*
 * 释放一份译码工作区并清除其成员。
 * 不释放只读矩阵或由外部管理的输入输出数组。
 */
void decoder_workspace_free(DecoderWorkspace *ws) {
    // 检查对象或本分支的前提，条件为 !ws；不满足后续要求时不继续使用对应数据。
    if (!ws) return;
    free(ws->rmsg);
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    free(ws->q_cache);
    ws->rmsg = NULL;
    // 把V2C行缓存 ws->q_cache 置为初始零值或空值，避免沿用未准备的状态。
    ws->q_cache = NULL;
    ws->msg_count = 0;
    // 把缓存 ws->q_cache_len 置为初始零值或空值，避免沿用未准备的状态。
    ws->q_cache_len = 0;
}

/*
 * 选择或执行归一化系数对应的幅值计算。
 * 常用系数用整数乘法和移位；系数匹配的边界必须与参考核一致。
 * 对非负幅值向下取整后，再按消息范围限幅。
 */
static int scale_alpha(int base, double alpha) {
    // 检查归一化系数；当 alpha > 0.999999 && alpha < 1.000001 成立时走提前返回或错误处理分支。
    if (alpha > 0.999999 && alpha < 1.000001) return base;
    if (alpha > 0.874999 && alpha < 0.875001) return (base * 7) >> 3;
    if (alpha > 0.749999 && alpha < 0.750001) return (base * 3) >> 2;
    return (int)floor((double)base * alpha);
}

int decode_nms_plan(const LdpcMatrix *m, const DecoderPlan *plan, DecoderWorkspace *ws, const int *input_llr, int *app, const Args *a) {
    /*
     * 作用：执行分层归一化最小和（Layered Normalized Min-Sum）译码。
     * 输入是量化信道LLR，输出是最后一次迭代后的APP软信息。
     * 函数复用预生成plan和workspace，避免每帧动态构图及频繁分配内存。
     *
     * 数据约定：正LLR判为0，负LLR判为1。
     * app保存变量节点当前后验信息。
     * rmsg保存上一轮对应边的校验节点到变量节点消息。
     * q_cache保存处理一个校验节点时的变量到校验节点消息。
     * phys_idx把展开边直接映射到app数组的物理位置。
     *
     * 初始化阶段先清零所有rmsg。
     * 信道LLR经过APP位宽饱和后写入app。
     * 因而第一层计算中的q等于量化信道输入。
     *
     * 最外层iter循环控制最大迭代次数。
     * alpha_switch之前使用alpha，之后使用alpha2。
     * 当前交付配置对应0.875切换到1.0，前20轮使用0.875，第21轮起使用1.0。
     *
     * 每次迭代按基矩阵行顺序进行分层更新。
     * 每个基矩阵行内部还要遍历Z个循环展开位置。
     * base_idx指向当前展开校验节点的第一条边。
     * 处理完一个z位置后，base_idx向前移动该行度数deg。
     *
     * 第一次行内扫描用于恢复extrinsic消息q=APP-old_R。
     * q先按APP范围饱和，确保软件模型遵守RTL定点边界。
     * q_cache缓存q，避免第二次扫描再次读取和相减。
     * sign_par累积所有q符号的异或，得到总符号奇偶。
     * min1记录最小绝对值，min2记录次小绝对值。
     * min_pos记录产生min1的边，用于排除自身消息。
     * 使用mag<=min1可使重复最小值正确地令min2等于min1。
     *
     * 第二次行内扫描生成新的校验节点消息。
     * 对最小值所在边选min2，其余边选min1。
     * scale_alpha应用归一化系数，并优先走常用系数的整数快速路径。
     * 归一化后的幅值按C2V位宽上限再次饱和。
     * 新消息符号等于总符号奇偶异或当前q符号。
     *
     * 写回采用APP=q+new_R，而不是在旧APP上直接叠加new_R。
     * 这是分层译码移除旧消息、加入新消息的关键等价形式。
     * 写回后的APP立即供下一基矩阵层使用，体现layered调度。
     *
     * syndrome_check为0时固定执行max_iter次，便于RTL时延对齐。
     * syndrome_check为1时，仅在early_stop_min_iter之后检查校验方程。
     * 若综合症为零，则记录实际使用迭代数并提前结束。
     * 当前函数返回实际迭代数；APP数组始终保存退出时的最终软值。
     *
     * 防御性检查确认plan、workspace和矩阵的消息数量一致。
     * 这些检查可避免矩阵更换后误用旧计划导致越界或静默错误。
     * 本函数不释放plan和workspace，其生命周期由调用者管理。
     *
     * min1和min2的初值取APP上限与C2V上限中的较大者。
     * 该初值保证任何合法q绝对值都能正确进入最小值比较。
     * q_cache使用int16_t，避免APP相减旧消息时由窄类型提前溢出。
     * rmsg使用int8_t，是因为当前C2V上限最多为127。
     * 若将来C2V扩展到9 bit以上，必须同步调整workspace消息类型。
     *
     * app数组使用int保存计算中间值，但每次更新都显式饱和。
     * 因此C实现不会借助宿主机更宽整数获得RTL中不存在的动态范围。
     * scale_alpha中的7/8路径与RTL移位加法形式一致。
     * 一般浮点alpha路径仅供参数研究，不应替代交付定点系数验证。
     *
     * 逐层立即写回会使同一迭代后续层看到更新后的APP。
     * 这与洪泛调度等待整轮结束再写回有本质区别。
     * 地址计划的顺序、消息数组顺序和RTL基矩阵行顺序必须保持一致。
     * 对比RTL时还必须使用相同的矩阵、位宽、限幅和迭代次数。
     */
    const size_t msg_count = (size_t)m->edge_count * (size_t)m->z;
    if (!plan || !plan->phys_idx || plan->msg_count != msg_count) die("bad decoder plan");
    if (!ws || !ws->rmsg || ws->msg_count != msg_count) die("bad decoder workspace");
    int8_t *rmsg = ws->rmsg;
    int16_t *q_cache = ws->q_cache;
    const uint16_t *phys_idx = plan->phys_idx;
    const uint16_t *row_base = plan->row_base;
    const uint8_t *row_degree = plan->row_degree;
    memset(rmsg, 0, msg_count * sizeof(int8_t));
    for (int i = 0; i < m->n; ++i) app[i] = sat_int(input_llr[i], a->app_limit);

    int success = 0;
    int iter_used = a->max_iter;
    for (int iter = 0; iter < a->max_iter; ++iter) {
        const double alpha = (a->alpha_switch > 0 && iter >= a->alpha_switch) ? a->alpha2 : a->alpha;
        for (int row = 0; row < m->mb; ++row) {
            const int deg = (int)row_degree[row];
            int base_idx = row_base[row];
            for (int bit = 0; bit < m->z; ++bit) {
                int min1 = a->app_limit > a->c2v_limit ? a->app_limit : a->c2v_limit;
                int min2 = min1;
                int min_pos = -1;
                int sign_par = 0;
                for (int j = 0; j < deg; ++j) {
                    const int idx = base_idx + j;
                    const int phys = phys_idx[idx];
                    int q = app[phys] - (int)rmsg[idx];
                    q = sat_int(q, a->app_limit);
                    q_cache[j] = (int16_t)q;
                    int mag = q < 0 ? -q : q;
                    sign_par ^= (q < 0);
                    if (mag <= min1) {
                        min2 = min1;
                        min1 = mag;
                        min_pos = j;
                    } else if (mag < min2) {
                        min2 = mag;
                    }
                }
                for (int j = 0; j < deg; ++j) {
                    const int idx = base_idx + j;
                    const int phys = phys_idx[idx];
                    const int q = (int)q_cache[j];
                    int base = (j == min_pos) ? min2 : min1;
                    int mag = scale_alpha(base, alpha);
                    if (mag > a->c2v_limit) mag = a->c2v_limit;
                    if (mag < 0) mag = 0;
                    const int sign = sign_par ^ (q < 0);
                    const int rnew = sign ? -mag : mag;
                    rmsg[idx] = (int8_t)rnew;
                    app[phys] = sat_int(q + rnew, a->app_limit);
                }
                base_idx += deg;
            }
        }
        if (a->syndrome_check && iter + 1 >= a->early_stop_min_iter && syndrome_ok(m, app)) {
            success = 1;
            iter_used = iter + 1;
            break;
        }
    }
    (void)success;
    return iter_used;
}

/*
 * 建立临时计划与工作区后调用分层译码。
 * 该便捷入口包括对象创建与释放，不等同于只测热译码循环。
 */
int decode_nms(const LdpcMatrix *m, const int *input_llr, int *app, const Args *a) {
    // 更新预计算计划 plan，供下面依赖该量的计算或存储访问使用。
    DecoderPlan plan = decoder_plan_create(m);
    DecoderWorkspace ws = decoder_workspace_create(&plan);
    // 更新迭代 iter，供下面依赖该量的计算或存储访问使用。
    int iter = decode_nms_plan(m, &plan, &ws, input_llr, app, a);
    decoder_workspace_free(&ws);
    decoder_plan_free(&plan);
    // 把 iter 作为本次调用结果交回上层，调用者按接口约定解释。
    return iter;
}
