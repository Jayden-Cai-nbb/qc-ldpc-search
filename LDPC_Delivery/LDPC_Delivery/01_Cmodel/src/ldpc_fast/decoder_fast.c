#include "decoder_fast.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#if !defined(LDPC_DISABLE_SIMD) && (defined(__SSE2__) || defined(_M_X64))
#define HAS_SSE2 1
#include <emmintrin.h>
#else
#define HAS_SSE2 0
#endif

struct LdpcFastWorkspace {
    const LdpcMatrix *m;
    const DecoderPlan *plan;
    DecoderWorkspace core;
    enum ldpc_kernel kernel;
    int16_t *scratch,*app16,*min1,*min2,*sign,*scaled1,*q;
    size_t scratch_count;
    int transposed;
};
/*
 * 把输入限制在调用方给定的数值范围。
 * 限幅后再存入目标容器，避免窄位写回时发生回绕。
 */
static int clamp(int x,int lim){return x>lim?lim:(x< -lim?-lim:x);}
/* Match the reference's tolerance windows, including their strict endpoints. */
/*
 * 选择或执行归一化系数对应的幅值计算。
 * 常用系数用整数乘法和移位；系数匹配的边界必须与参考核一致。
 * 对非负幅值向下取整后，再按消息范围限幅。
 */
static int alpha_mode(double alpha)
{
    // 检查归一化系数；当 alpha>0.999999&&alpha<1.000001 成立时走提前返回或错误处理分支。
    if(alpha>0.999999&&alpha<1.000001)return 0;
    if(alpha>0.874999&&alpha<0.875001)return 1;
    if(alpha>0.749999&&alpha<0.750001)return 2;
    return 3;
}
/*
 * 选择或执行归一化系数对应的幅值计算。
 * 常用系数用整数乘法和移位；系数匹配的边界必须与参考核一致。
 * 对非负幅值向下取整后，再按消息范围限幅。
 */
static int scaled(int x,double alpha,int mode,int limit)
{
    int v=mode==0?x:mode==1?(x*7)>>3:mode==2?(x*3)>>2:(int)floor((double)x*alpha);
    return v>limit?limit:(v<0?0:v);
}
/* Reordering lifted checks within ONE base row is exact only when columns are
   distinct. Also verify the expanded plan agrees; no unvalidated QC assumption. */
/*
 * 确认矩阵与展开计划满足QC快速路径的前提。
 * 检查同一基矩阵行的列索引互异，再逐项核对实际地址。
 * 只有满足这些条件，层内重排才不会改变APP更新含义。
 */
static int qc_plan_ok(const LdpcMatrix *m,const DecoderPlan *p)
{
    // 检查项数；当 m->nb<1||m->mb<1||m->n/m->z!=m->nb||m->n%m->z 成立时走提前返回或错误处理分支。
    if(m->nb<1||m->mb<1||m->n/m->z!=m->nb||m->n%m->z)return 0;
    size_t base=0;
    // 逐项推进校验行（row）；循环继续条件是 row<m->mb，边界及步长决定本轮覆盖范围。
    for(int row=0;row<m->mb;++row){
        int deg=m->row_degree[row];if(deg!=p->row_degree[row]||base!=p->row_base[row])return 0;
        // 逐项推进局部量（j）；循环继续条件是 j<deg，边界及步长决定本轮覆盖范围。
        for(int j=0;j<deg;++j){
            // 更新局部量 e，供下面依赖该量的计算或存储访问使用。
            Edge e=m->rows[row][j];if(e.col<0||e.col>=m->nb||e.shift<0||e.shift>=m->z)return 0;
            for(int k=0;k<j;++k)if(m->rows[row][k].col==e.col)return 0;
        }
        // 逐项推进比特（bit）；循环继续条件是 bit<m->z，边界及步长决定本轮覆盖范围。
        for(int bit=0;bit<m->z;++bit)for(int j=0;j<deg;++j){
            Edge e=m->rows[row][j];if(p->phys_idx[base++]!=e.col*m->z+(bit+e.shift)%m->z)return 0;
        }
    }
    // 把 base==p->msg_count 作为本次调用结果交回上层，调用者按接口约定解释。
    return base==p->msg_count;
}
/*
 * 为快速译码分配工作区并选择可用的存储组织。
 * 满足SSE2及QC条件时分配连续16位缓冲，否则保留通用路径。
 * 所有帧相关数组归工作区所有，分配失败时释放已取得的资源。
 */
LdpcFastWorkspace *ldpc_fast_workspace_create(const LdpcMatrix *m,const DecoderPlan *plan,enum ldpc_kernel kernel)
{
    // 检查对象或本分支的前提，条件为 !m||!plan||!plan->phys_idx||!plan->row_degree||!plan->row_base||m->n<1||m->z<1||；不满足后续要求时不继续使用对应数据。
    if(!m||!plan||!plan->phys_idx||!plan->row_degree||!plan->row_base||m->n<1||m->z<1||
       plan->msg_count!=(size_t)m->edge_count*(size_t)m->z||kernel<LDPC_KERNEL_AUTO||kernel>LDPC_KERNEL_REFERENCE)return NULL;
    LdpcFastWorkspace *w=(LdpcFastWorkspace *)calloc(1,sizeof(*w));if(!w)return NULL;
    // 更新局部量 w->m，供下面依赖该量的计算或存储访问使用。
    w->m=m;w->plan=plan;w->kernel=kernel;
    w->core=decoder_workspace_create(plan);
    // 仅在 HAS_SSE2&&kernel==LDPC_KERNEL_AUTO&&qc_plan_ok(m,plan) 成立时进入下面分支，决定预计算计划的处理路径。
    if(HAS_SSE2&&kernel==LDPC_KERNEL_AUTO&&qc_plan_ok(m,plan)){
        w->scratch_count=(size_t)m->n+(size_t)(plan->max_row_degree+4)*(size_t)m->z;
        // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
        w->scratch=(int16_t *)malloc(w->scratch_count*sizeof(int16_t));
        if(!w->scratch){ldpc_fast_workspace_free(w);return NULL;}
        // 更新后验软值 w->app16，供下面依赖该量的计算或存储访问使用。
        w->app16=w->scratch;w->min1=w->app16+m->n;w->min2=w->min1+m->z;
        w->sign=w->min2+m->z;w->scaled1=w->sign+m->z;w->q=w->scaled1+m->z;
    }
    // 把 w 作为本次调用结果交回上层，调用者按接口约定解释。
    return w;
}
/*
 * 释放快速核及其参考消息缓存。
 * 允许空指针，便于统一处理初始化失败的清理流程。
 */
void ldpc_fast_workspace_free(LdpcFastWorkspace *w)
{if(w){decoder_workspace_free(&w->core);free(w->scratch);free(w);}}
/*
 * 统计当前快速核已分配的工作区字节数。
 * 这是模型数组容量，不是操作系统进程的总驻留内存。
 */
size_t ldpc_fast_workspace_bytes(const LdpcFastWorkspace *w)
{return w?sizeof(*w)+w->core.msg_count+((size_t)w->core.q_cache_len+w->scratch_count)*sizeof(int16_t):0;}
/*
 * 检查当前参数能否使用已准备的QC快核。
 * 不仅看指令集，还检查工作区、APP范围和归一化系数。
 */
static int use_qc(const LdpcFastWorkspace *w,const Args *a)
{return w->scratch&&a->app_limit<=4095&&alpha_mode(a->alpha)<3&&alpha_mode(a->alpha2)<3;}
/*
 * 报告本次参数实际会选择的译码内核。
 * 返回名称用于结果记录，不能只按用户选择推断实际执行路径。
 */
const char *ldpc_fast_backend(const LdpcFastWorkspace *w,const Args *a)
{
    // 检查对象或本分支的前提，条件为 !w||!a；不满足后续要求时不继续使用对应数据。
    if(!w||!a)return "invalid";
    if(w->kernel==LDPC_KERNEL_REFERENCE)return "reference";
    if(!use_qc(w,a))return "portable-nms";
    // 把 "sse2-qc-nms" 作为本次调用结果交回上层，调用者按接口约定解释。
    return "sse2-qc-nms";
}
/*
 * 检查判决码字是否满足全部奇偶校验。
 * 每个校验方程按异或累积；发现一个非零综合症即可返回失败。
 * 校验通过只说明满足矩阵约束，不能保证判决等于原始发送帧。
 */
int ldpc_plan_syndrome_ok(const LdpcMatrix *m,const DecoderPlan *plan,const int *app)
{
    // 把偏移 offset 置为初始零值或空值，避免沿用未准备的状态。
    size_t offset=0;
    for(int row=0;row<m->mb;++row){
        // 更新行度数 deg，供下面依赖该量的计算或存储访问使用。
        int deg=plan->row_degree[row];
        // 逐项推进比特（bit）；循环继续条件是 bit<m->z，边界及步长决定本轮覆盖范围。
        for(int bit=0;bit<m->z;++bit){unsigned parity=0;
            for(int j=0;j<deg;++j)parity^=(unsigned)(app[plan->phys_idx[offset++]]<=0);
            // 检查奇偶；当 parity 成立时走提前返回或错误处理分支。
            if(parity)return 0;
        }
    }
    return 1;
}
/*
 * 生成固定行度数的通用C校验节点函数。
 * D是编译期行度数，分别实例化3至8条边。
 * 一次处理一个展开校验节点，其边地址已经由计划展开。
 * 先读完该节点全部V2C，再写回任何APP，避免读到本节点尚未完成的更新。
 * V2C由APP减去旧C2V得到，并按APP范围限幅。
 * 局部q数组缓存本行V2C，第二次扫描不重复做减法。
 * 符号奇偶由所有边的负号异或得到。
 * 两个最小幅值同时更新，重复最小值仍必须正确保留。
 * 归一化只对两种候选幅值各执行一次，减少重复运算。
 * 最小幅值所在边使用次小幅值，从而排除本边贡献。
 * 新消息符号由总符号异或当前V2C符号得到。
 * APP使用缓存V2C加新C2V，并在写入前限幅。
 * 处理完一个展开位置后，地址表与消息表都前进D项。
 * 这组宏不要求特定CPU指令集，编译器可展开固定长度循环。
 */
/* Delivered row degrees are 3..8. Constant bounds let a C99 compiler unroll
   tiny checks and retain Q in registers. No ISA dependency or alias promise.
   Every Q is read before any APP write, including duplicate-column fallback. */
#define DEFINE_ROW(D) \
static void row##D(const uint16_t *indices,int8_t *messages,int *app,int z,int al,int rl,double alpha,int mode) \
{ \
    const int initial=al>rl?al:rl; \
    for(int bit=0;bit<z;++bit){ \
        int q[D],min1=initial,min2=initial;unsigned sign=0; \
        for(int j=0;j<D;++j){ \
            int v=clamp(app[indices[j]]-(int)messages[j],al);q[j]=v; \
            int mag=v<0?-v:v,second=min1>mag?min1:mag;sign^=(unsigned)(v<0); \
            min2=min2<second?min2:second;min1=min1<mag?min1:mag; \
        } \
        int m1=scaled(min1,alpha,mode,rl),m2=scaled(min2,alpha,mode,rl); \
        for(int j=0;j<D;++j){ \
            int v=q[j],mag=(v<0?-v:v)==min1?m2:m1,msg=(sign^(unsigned)(v<0))?-mag:mag; \
            messages[j]=(int8_t)msg;app[indices[j]]=clamp(v+msg,al); \
        } \
        indices+=D;messages+=D; \
    } \
}
DEFINE_ROW(3)
DEFINE_ROW(4)
DEFINE_ROW(5)
DEFINE_ROW(6)
DEFINE_ROW(7)
DEFINE_ROW(8)
#undef DEFINE_ROW
/* Any APP limit fitting q_cache/int16, C2V fitting int8; all alpha settings
   accepted by this entry are <=1, finite. Only uncommon alpha uses floor. */
/*
 * 执行一帧分层归一化最小和译码。
 * 先用信道信息初始化APP，并清除本帧开始前的旧消息。
 * 每层先计算V2C、符号与两个最小幅值，再生成C2V并写回APP。
 * 层间立即使用更新结果，不能任意交换有数据依赖的层。
 * 返回实际完成的轮数；是否允许早停由传入配置决定。
 */
static int portable(LdpcFastWorkspace *w,const int *input,int *app,const Args *a)
{
    // 更新局部量 m，供下面依赖该量的计算或存储访问使用。
    const LdpcMatrix *m=w->m;const DecoderPlan *p=w->plan;int8_t *r=w->core.rmsg;int16_t *q=w->core.q_cache;
    const int al=a->app_limit,rl=a->c2v_limit,initial=al>rl?al:rl;
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    w->transposed=0;memset(r,0,p->msg_count);
    // 逐项推进局部量（i）；循环继续条件是 i<m->n，边界及步长决定本轮覆盖范围。
    for(int i=0;i<m->n;++i)app[i]=clamp(input[i],al);
    // 逐项推进局部量（it）；循环继续条件是 it<a->max_iter，边界及步长决定本轮覆盖范围。
    for(int it=0;it<a->max_iter;++it){
        double alpha=(a->alpha_switch>0&&it>=a->alpha_switch)?a->alpha2:a->alpha;
        // 更新模式 mode，供下面依赖该量的计算或存储访问使用。
        int mode=alpha_mode(alpha);
        for(int row=0;row<m->mb;++row){
            // 更新行度数 deg，供下面依赖该量的计算或存储访问使用。
            int deg=p->row_degree[row];size_t base=p->row_base[row];
            // 按当前状态或模式选择唯一处理分支；默认分支处理未列出的取值。
            switch(deg){
#define ROW_CASE(D) case D:row##D(p->phys_idx+base,r+base,app,m->z,al,rl,alpha,mode);continue;
                ROW_CASE(3) ROW_CASE(4) ROW_CASE(5) ROW_CASE(6) ROW_CASE(7) ROW_CASE(8)
#undef ROW_CASE
                default:break;
            }
            // 逐项推进比特（bit）；循环继续条件是 bit<m->z，边界及步长决定本轮覆盖范围。
            for(int bit=0;bit<m->z;++bit){
                int min1=initial,min2=initial;unsigned sign=0;
                // 逐项推进局部量（j）；循环继续条件是 j<deg，边界及步长决定本轮覆盖范围。
                for(int j=0;j<deg;++j){
                    size_t idx=base+(size_t)j;int v=clamp(app[p->phys_idx[idx]]-(int)r[idx],al);
                    // 更新局部量 q[j]，供下面依赖该量的计算或存储访问使用。
                    q[j]=(int16_t)v;int mag=v<0?-v:v;sign^=(unsigned)(v<0);
                    // 为第二阶段 second 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
                    int second=min1>mag?min1:mag;
                    // 为次小幅值 min2 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
                    min2=min2<second?min2:second;min1=min1<mag?min1:mag;
                }
                /* Exactly two distinct outgoing magnitudes per check node. */
                int m1=scaled(min1,alpha,mode,rl),m2=scaled(min2,alpha,mode,rl);
                // 逐项推进局部量（j）；循环继续条件是 j<deg，边界及步长决定本轮覆盖范围。
                for(int j=0;j<deg;++j){
                    size_t idx=base+(size_t)j;int v=q[j],absolute=v<0?-v:v,mag=absolute==min1?m2:m1;
                    // 为局部量 msg 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
                    int msg=(sign^(unsigned)(v<0))?-mag:mag;
                    // 更新局部量 r[idx]，供下面依赖该量的计算或存储访问使用。
                    r[idx]=(int8_t)msg;app[p->phys_idx[idx]]=clamp(v+msg,al);
                }
                // 对局部量 base 执行累加，保留该变量此前的累计贡献。
                base+=(size_t)deg;
            }
        }
        if(a->syndrome_check&&it+1>=a->early_stop_min_iter&&ldpc_plan_syndrome_ok(m,p,app))return it+1;
    }
    // 把 a->max_iter 作为本次调用结果交回上层，调用者按接口约定解释。
    return a->max_iter;
}
/* Rotate through TWO contiguous copies, rather than gather/scatter each edge.
   q[bit] corresponds to APP[col*Z + (bit+shift)%Z]. This is also portable C. */
/*
 * 把循环移位后的APP块读成连续数组。
 * 回绕部分拆成两次连续复制，避免逐元素取模或离散收集。
 */
static void rotated_read(int16_t *q,const int16_t *app,int z,int shift)
{
    // 复制指定长度的已有数据；源和目标的布局必须与这里的字节数一致，不在复制时改变数值。
    memcpy(q,app+shift,(size_t)(z-shift)*sizeof(int16_t));
    memcpy(q+z-shift,app,(size_t)shift*sizeof(int16_t));
}
/*
 * 把连续更新结果按原循环移位写回APP块。
 * 两段复制与读取映射互逆，保证变量节点地址不变。
 */
static void rotated_write(int16_t *app,const int16_t *q,int z,int shift)
{
    // 复制指定长度的已有数据；源和目标的布局必须与这里的字节数一致，不在复制时改变数值。
    memcpy(app+shift,q,(size_t)(z-shift)*sizeof(int16_t));
    memcpy(app,q+z-shift,(size_t)shift*sizeof(int16_t));
}
/*
 * 检查判决码字是否满足全部奇偶校验。
 * 每个校验方程按异或累积；发现一个非零综合症即可返回失败。
 * 校验通过只说明满足矩阵约束，不能保证判决等于原始发送帧。
 */
static int syndrome16(const LdpcFastWorkspace *w)
{
    // 把偏移 offset 置为初始零值或空值，避免沿用未准备的状态。
    size_t offset=0;const LdpcMatrix *m=w->m;const DecoderPlan *p=w->plan;
    for(int row=0;row<m->mb;++row)for(int bit=0;bit<m->z;++bit){unsigned sign=0;
        // 逐项推进局部量（j）；循环继续条件是 j<p->row_degree[row]，边界及步长决定本轮覆盖范围。
        for(int j=0;j<p->row_degree[row];++j)sign^=(unsigned)(w->app16[p->phys_idx[offset++]]<=0);
        // 检查符号；当 sign 成立时走提前返回或错误处理分支。
        if(sign)return 0;
    }
    return 1;
}
/*
 * 完成校验行的第一次扫描。
 * 从APP中减去旧C2V，得到V2C并限幅。
 * 同时累积符号奇偶和最小、次小幅值；SSE2一次处理多个展开位置。
 * 尾部不足一个向量的元素交给标量逻辑处理。
 */
static void first_c(LdpcFastWorkspace *w,int16_t *q,const int8_t *r,int begin,int z,int lim)
{
    // 逐项推进局部量（t）；循环继续条件是 t<z，边界及步长决定本轮覆盖范围。
    for(int t=begin;t<z;++t){
        int v=clamp((int)q[t]-(int)r[t],lim),mag=v<0?-v:v,old=w->min1[t];
        q[t]=(int16_t)v;
        // 为符号 w->sign[t] 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
        w->sign[t]=(int16_t)(w->sign[t]^(v<0?-1:0));
        int second=old>mag?old:mag;
        w->min2[t]=(int16_t)(w->min2[t]<second?w->min2[t]:second);
        // 为最小幅值 w->min1[t] 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
        w->min1[t]=(int16_t)(old<mag?old:mag);
    }
}
/*
 * 完成校验行的消息生成与APP写回。
 * 排除当前边后选取最小幅值，并用总符号异或本边符号恢复消息符号。
 * APP由缓存V2C加上新C2V得到，而不是直接把新消息加到旧APP。
 */
static void second_c(LdpcFastWorkspace *w,int16_t *q,int8_t *r,int begin,int z,int lim)
{
    // 逐项推进局部量（t）；循环继续条件是 t<z，边界及步长决定本轮覆盖范围。
    for(int t=begin;t<z;++t){
        int v=q[t],mag=v<0?-v:v,base=mag==w->min1[t]?w->min2[t]:w->scaled1[t];
        int msg=((w->sign[t]!=0)^(v<0))?-base:base;
        // 更新局部量 r[t]，供下面依赖该量的计算或存储访问使用。
        r[t]=(int8_t)msg;q[t]=(int16_t)clamp(v+msg,lim);
    }
}
#if HAS_SSE2
/*
 * 完成校验行的第一次扫描。
 * 从APP中减去旧C2V，得到V2C并限幅。
 * 同时累积符号奇偶和最小、次小幅值；SSE2一次处理多个展开位置。
 * 尾部不足一个向量的元素交给标量逻辑处理。
 */
static void first_sse2(LdpcFastWorkspace *w,int16_t *q,const int8_t *r,int z,int lim)
{
    // 在SIMD通道内完成当前算术步骤，结果仍按对应整数或浮点通道类型解释。
    const __m128i zero=_mm_setzero_si128(),lo=_mm_set1_epi16((short)-lim),hi=_mm_set1_epi16((short)lim);
    int t;
    // 逐项推进局部量（t）；循环继续条件是 t+8<=z，边界及步长决定本轮覆盖范围。
    for(t=0;t+8<=z;t+=8){
        __m128i bytes=_mm_loadl_epi64((const __m128i *)(r+t));
        // 重排向量中的元素或符号扩展，使相邻运算所需的数据处在对应通道。
        __m128i oldr=_mm_unpacklo_epi8(bytes,_mm_cmpgt_epi8(zero,bytes));
        __m128i v=_mm_sub_epi16(_mm_loadu_si128((const __m128i *)(q+t)),oldr);
        // 逐通道执行比较或限幅，各通道保持该内核规定的数值类型和边界。
        v=_mm_min_epi16(_mm_max_epi16(v,lo),hi);
        __m128i neg=_mm_srai_epi16(v,15),mag=_mm_sub_epi16(_mm_xor_si128(v,neg),neg);
        // 把连续元素装入SIMD通道，供本轮并行比较或加减使用。
        __m128i m1=_mm_loadu_si128((const __m128i *)(w->min1+t)),m2=_mm_loadu_si128((const __m128i *)(w->min2+t));
        m2=_mm_min_epi16(m2,_mm_max_epi16(m1,mag));m1=_mm_min_epi16(m1,mag);
        // 把连续元素装入SIMD通道，供本轮并行比较或加减使用。
        __m128i sg=_mm_xor_si128(_mm_loadu_si128((const __m128i *)(w->sign+t)),neg);
        _mm_storeu_si128((__m128i *)(q+t),v);_mm_storeu_si128((__m128i *)(w->min1+t),m1);
        // 将SIMD通道结果写回连续缓存；通道顺序必须与标量地址映射一致。
        _mm_storeu_si128((__m128i *)(w->min2+t),m2);_mm_storeu_si128((__m128i *)(w->sign+t),sg);
    }
    first_c(w,q,r,t,z,lim);
}
/*
 * 对一批最小幅值做归一化与C2V限幅。
 * 处理的是非负幅值，因此右移对应向下取整。
 * 最小与次小幅值都按同一规则处理，不能遗漏其中一路。
 */
static __m128i scale_vec(__m128i v,int mode,__m128i limit)
{
    // 仅在 mode==1 成立时进入下面分支，决定模式的处理路径。
    if(mode==1)v=_mm_srli_epi16(_mm_mullo_epi16(v,_mm_set1_epi16(7)),3);
    else if(mode==2)v=_mm_srli_epi16(_mm_mullo_epi16(v,_mm_set1_epi16(3)),2);
    return _mm_min_epi16(v,limit);
}
/*
 * 对一批最小幅值做归一化与C2V限幅。
 * 处理的是非负幅值，因此右移对应向下取整。
 * 最小与次小幅值都按同一规则处理，不能遗漏其中一路。
 */
static void normalize_sse2(LdpcFastWorkspace *w,int z,int mode,int lim)
{
    // 在SIMD通道内完成当前算术步骤，结果仍按对应整数或浮点通道类型解释。
    int t;__m128i limit=_mm_set1_epi16((short)lim);
    for(t=0;t+8<=z;t+=8){
        // 把连续元素装入SIMD通道，供本轮并行比较或加减使用。
        __m128i m1=_mm_loadu_si128((const __m128i *)(w->min1+t)),m2=_mm_loadu_si128((const __m128i *)(w->min2+t));
        _mm_storeu_si128((__m128i *)(w->scaled1+t),scale_vec(m1,mode,limit));
        _mm_storeu_si128((__m128i *)(w->min2+t),scale_vec(m2,mode,limit));
    }
    // 逐项推进局部量（）；循环继续条件是 t<z，边界及步长决定本轮覆盖范围。
    for(;t<z;++t){w->scaled1[t]=(int16_t)scaled(w->min1[t],0,mode,lim);w->min2[t]=(int16_t)scaled(w->min2[t],0,mode,lim);}
}
/*
 * 完成校验行的消息生成与APP写回。
 * 排除当前边后选取最小幅值，并用总符号异或本边符号恢复消息符号。
 * APP由缓存V2C加上新C2V得到，而不是直接把新消息加到旧APP。
 */
static void second_sse2(LdpcFastWorkspace *w,int16_t *q,int8_t *r,int z,int lim)
{
    // 在SIMD通道内完成当前算术步骤，结果仍按对应整数或浮点通道类型解释。
    const __m128i lo=_mm_set1_epi16((short)-lim),hi=_mm_set1_epi16((short)lim);int t;
    for(t=0;t+8<=z;t+=8){
        // 把连续元素装入SIMD通道，供本轮并行比较或加减使用。
        __m128i v=_mm_loadu_si128((const __m128i *)(q+t)),neg=_mm_srai_epi16(v,15);
        __m128i mag=_mm_sub_epi16(_mm_xor_si128(v,neg),neg);
        // 把连续元素装入SIMD通道，供本轮并行比较或加减使用。
        __m128i eq=_mm_cmpeq_epi16(mag,_mm_loadu_si128((const __m128i *)(w->min1+t)));
        __m128i m1=_mm_loadu_si128((const __m128i *)(w->scaled1+t)),m2=_mm_loadu_si128((const __m128i *)(w->min2+t));
        // 使用位掩码组合各通道的符号或选择结果，避免改变通道之间的对应关系。
        __m128i base=_mm_or_si128(_mm_and_si128(eq,m2),_mm_andnot_si128(eq,m1));
        // 把连续元素装入SIMD通道，供本轮并行比较或加减使用。
        __m128i sg=_mm_xor_si128(neg,_mm_loadu_si128((const __m128i *)(w->sign+t)));
        __m128i msg=_mm_sub_epi16(_mm_xor_si128(base,sg),sg);
        // 将SIMD通道结果写回连续缓存；通道顺序必须与标量地址映射一致。
        _mm_storel_epi64((__m128i *)(r+t),_mm_packs_epi16(msg,msg));
        v=_mm_min_epi16(_mm_max_epi16(_mm_add_epi16(v,msg),lo),hi);
        // 将SIMD通道结果写回连续缓存；通道顺序必须与标量地址映射一致。
        _mm_storeu_si128((__m128i *)(q+t),v);
    }
    second_c(w,q,r,t,z,lim);
}
#endif
/*
 * 执行一帧分层归一化最小和译码。
 * 先用信道信息初始化APP，并清除本帧开始前的旧消息。
 * 每层先计算V2C、符号与两个最小幅值，再生成C2V并写回APP。
 * 层间立即使用更新结果，不能任意交换有数据依赖的层。
 * 返回实际完成的轮数；是否允许早停由传入配置决定。
 */
static int qc_decode(LdpcFastWorkspace *w,const int *input,int *app,const Args *a)
{
    // 更新局部量 m，供下面依赖该量的计算或存储访问使用。
    const LdpcMatrix *m=w->m;int z=m->z,al=a->app_limit,rl=a->c2v_limit,used=a->max_iter;
    // 为局部量 initial 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    const int initial=al>rl?al:rl;
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    w->transposed=1;memset(w->core.rmsg,0,w->core.msg_count);
    // 逐项推进局部量（i）；循环继续条件是 i<m->n，边界及步长决定本轮覆盖范围。
    for(int i=0;i<m->n;++i)w->app16[i]=(int16_t)clamp(input[i],al);
    // 逐项推进局部量（it）；循环继续条件是 it<a->max_iter，边界及步长决定本轮覆盖范围。
    for(int it=0;it<a->max_iter;++it){
        // 为归一化系数 alpha 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
        double alpha=(a->alpha_switch>0&&it>=a->alpha_switch)?a->alpha2:a->alpha;
        // 更新模式 mode，供下面依赖该量的计算或存储访问使用。
        int mode=alpha_mode(alpha);
        // 逐项推进校验行（row）；循环继续条件是 row<m->mb，边界及步长决定本轮覆盖范围。
        for(int row=0;row<m->mb;++row){
            // 更新行度数 deg，供下面依赖该量的计算或存储访问使用。
            int deg=m->row_degree[row];int8_t *r=w->core.rmsg+w->plan->row_base[row];
            // 逐项推进局部量（t）；循环继续条件是 t<z，边界及步长决定本轮覆盖范围。
            for(int t=0;t<z;++t){w->min1[t]=(int16_t)initial;w->min2[t]=(int16_t)initial;w->sign[t]=0;}
            // 逐项推进局部量（j）；循环继续条件是 j<deg，边界及步长决定本轮覆盖范围。
            for(int j=0;j<deg;++j){
                // 更新局部量 e，供下面依赖该量的计算或存储访问使用。
                Edge e=m->rows[row][j];int16_t *q=w->q+j*z;
                rotated_read(q,w->app16+e.col*z,z,e.shift);
#if HAS_SSE2
                first_sse2(w,q,r+j*z,z,al);
#else
                    first_c(w,q,r+j*z,0,z,al);
#endif
            }
#if HAS_SSE2
            normalize_sse2(w,z,mode,rl);
#else
                // 逐项推进局部量（t）；循环继续条件是 t<z，边界及步长决定本轮覆盖范围。
                for(int t=0;t<z;++t){w->scaled1[t]=(int16_t)scaled(w->min1[t],alpha,mode,rl);w->min2[t]=(int16_t)scaled(w->min2[t],alpha,mode,rl);}
#endif
            // 逐项推进局部量（j）；循环继续条件是 j<deg，边界及步长决定本轮覆盖范围。
            for(int j=0;j<deg;++j){
                // 更新局部量 e，供下面依赖该量的计算或存储访问使用。
                Edge e=m->rows[row][j];int16_t *q=w->q+j*z;
#if HAS_SSE2
                second_sse2(w,q,r+j*z,z,al);
#else
                    second_c(w,q,r+j*z,0,z,al);
#endif
                rotated_write(w->app16+e.col*z,q,z,e.shift);
            }
        }
        // 仅在 a->syndrome_check&&it+1>=a->early_stop_min_iter&&syndrome16(w) 成立时进入下面分支，决定迭代的处理路径。
        if(a->syndrome_check&&it+1>=a->early_stop_min_iter&&syndrome16(w)){used=it+1;break;}
    }
    // 逐项推进局部量（i）；循环继续条件是 i<m->n，边界及步长决定本轮覆盖范围。
    for(int i=0;i<m->n;++i)app[i]=w->app16[i];
    // 把 used 作为本次调用结果交回上层，调用者按接口约定解释。
    return used;
}
/*
 * 检查输入与配置后分派参考、通用C或SSE2译码。
 * 未满足快核前提时使用兼容路径，不改变对外数值规则。
 */
int ldpc_fast_decode(LdpcFastWorkspace *w,const int *input,int *app,const Args *a)
{
    // 检查对象或本分支的前提，条件为 !w||!input||!app||!a||a->app_limit<1||a->app_limit>32767||a->c2v_limit<0||a->c2v_limit>127||；不满足后续要求时不继续使用对应数据。
    if(!w||!input||!app||!a||a->app_limit<1||a->app_limit>32767||a->c2v_limit<0||a->c2v_limit>127||
       a->max_iter<1||a->early_stop_min_iter<1||a->early_stop_min_iter>a->max_iter||
       // 安排归一化系数 a->alpha 的非阻塞更新；右侧使用本次过程求值时的数据。
       !(a->alpha>=0&&a->alpha<=1.0000009)||!(a->alpha2>=0&&a->alpha2<=1.0000009))return -1;
    if(w->kernel==LDPC_KERNEL_REFERENCE){w->transposed=0;return decode_nms_plan(w->m,w->plan,&w->core,input,app,a);}
    // 检查分支条件；当 use_qc(w,a) 成立时走提前返回或错误处理分支。
    if(use_qc(w,a))return qc_decode(w,input,app,a);
    // 把 portable(w,input,app,a) 作为本次调用结果交回上层，调用者按接口约定解释。
    return portable(w,input,app,a);
}
/*
 * 把内部C2V数组导出为参考核的消息顺序。
 * QC快核按边连续存放，需要转换回逐展开校验节点的顺序。
 * 该入口用于逐位核对，不应把两种布局直接逐字节比较。
 */
int ldpc_fast_export_messages(const LdpcFastWorkspace *w,int8_t *messages,size_t capacity)
{
    // 检查对象或本分支的前提，条件为 !w||!messages||capacity<w->core.msg_count；不满足后续要求时不继续使用对应数据。
    if(!w||!messages||capacity<w->core.msg_count)return -1;
    if(!w->transposed){memcpy(messages,w->core.rmsg,w->core.msg_count);return 0;}
    // 更新局部量 z，供下面依赖该量的计算或存储访问使用。
    int z=w->m->z;
    for(int row=0;row<w->m->mb;++row){int deg=w->plan->row_degree[row];size_t base=w->plan->row_base[row];
        // 逐项推进局部量（t）；循环继续条件是 t<z，边界及步长决定本轮覆盖范围。
        for(int t=0;t<z;++t)for(int j=0;j<deg;++j)messages[base+(size_t)(t*deg+j)]=w->core.rmsg[base+(size_t)(j*z+t)];
    }
    return 0;
}
