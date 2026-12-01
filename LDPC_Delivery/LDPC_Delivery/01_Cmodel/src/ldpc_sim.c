/* LDPC BPSK/AWGN simulation and independent codec timing. */
#include "ldpc/decoder.h"
#include "ldpc/encoder.h"
#include "ldpc_float/decoder_float.h"
#include "ldpc_fast/decoder_fast.h"
#include <errno.h>
#include <ctype.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif

_Static_assert(sizeof(int)==sizeof(int32_t),"32-bit int required by the LDPC API");
typedef struct {
    int codec; /* LDPC worker identifier. */
    unsigned k,n,z,rate,app_bits,message_bits,input_bits,state_bits,scale;
    unsigned iterations,min_iterations,early,alpha_switch,frames,target,min_frames,warmup;
    enum ldpc_kernel ldpc_kernel;
    int ldpc_sse2_required;
    int floating,benchmark,noiseless,all_zero,verify;
    uint64_t seed;
    const char *matrix,*snrs,*input_bits_path;
} Options;
typedef struct {
    uint64_t state;int spare;double saved;
} Random;
typedef struct {
    Options o;Args la;LdpcMatrix matrix;EncoderPlan enc;DecoderPlan ld;DecoderWorkspace lw;
    LdpcFloatWorkspace lfw;float *float_app;
    LdpcFastWorkspace *ldpc_fast;
    uint8_t *source,*code,*decoded,*rhs,*verification_input;
    int32_t *q;int *app;float *f;
    unsigned M,groups;
    size_t plan_bytes,workspace_bytes,io_bytes,encoder_bytes,resident_bytes;
    size_t shared_bytes,encoder_total_bytes;
    double setup_seconds,frame_encode_seconds;
} Context;
typedef struct {
    uint64_t errors,error_squares,iterations;
    unsigned frames,frame_errors,check_failed,undetected;
    double decode_seconds,decode_max_us,encode_seconds,encode_max_us;
} Count;

typedef struct { unsigned k,n,z,rate; const char *matrix; } Mode;
static const Mode modes[11]={
    {128,1024,32,8,"qc_peg_28_32_L1024_R1-8_w3_12_11_5_2_2_2_3_2_3_3_3_3_2_3_2_2_3_3_2_2_3_3_2_2_3_2_3_3_3_2_2_invc6dplopt_shift_inv.txt"},
    {256,2048,64,8,"R1-8_N2048_atBER1e-5_3p047307dB_gain_0p179014dB_ace_swap_support_08_lift_707.txt"},
    {512,4096,128,8,"qc_peg_28_32_L4096_R1-8_w8_8_10_9_3_3_2_2_3_3_3_3_2_3_3_2_2_3_3_2_3_2_3_3_3_3_2_2_2_2_2_2_invc6dplopt_shift_inv.txt"},
    {128,512,16,4,"qc_peg_24_32_L512_R1-4_w5_3_6_5_3_8_9_2_3_3_2_3_3_2_2_3_2_2_2_2_3_2_3_3_3_3_3_3_3_2_3_2_invc6dplopt_shift_inv.txt"},
    {256,1024,32,4,"qc_peg_24_32_L1024_R1-4_w9_8_3_8_10_11_9_8_2_2_3_3_3_2_3_2_3_3_3_2_2_2_3_2_2_2_3_2_3_3_3_3_invc6dplopt_shift_inv.txt"},
    {512,2048,64,4,"qc_peg_24_32_L2048_R1-4_w12_5_11_3_4_5_10_10_3_2_2_3_3_2_3_3_2_3_3_3_3_2_2_2_2_2_2_2_3_3_3_2_invc6dplopt_shift_inv.txt"},
    {1024,4096,128,4,"qc_peg_24_32_L4096_R1-4_w8_5_10_6_5_5_12_3_2_2_2_2_3_2_2_3_3_2_2_3_2_3_2_2_2_2_3_2_3_3_3_3_invc6dplopt_shift_inv.txt"},
    {128,256,8,2,"qc_peg_16_32_L256_R1-2_w8_8_4_4_3_3_6_9_10_9_11_9_3_11_5_5_2_3_3_2_3_3_3_3_3_3_3_2_2_3_2_3_invc6dplopt_shift_inv.txt"},
    {256,512,16,2,"qc_peg_16_32_L512_R1-2_w2_3_5_5_4_5_10_9_4_3_6_11_2_12_10_2_3_2_2_3_3_3_3_2_2_2_3_3_3_3_2_2_invc6dplopt_shift_inv.txt"},
    {512,1024,32,2,"qc_peg_16_32_L1024_R1-2_w2_3_6_3_5_3_6_5_2_2_3_5_2_3_5_6_3_2_3_3_3_3_3_2_3_2_3_3_3_3_2_2_invc6dplopt_shift_inv.txt"},
    {1024,2048,64,2,"qc_peg_16_32_L2048_R1-2_w3_6_10_11_5_4_6_2_3_3_11_11_9_3_12_5_3_2_2_2_2_3_3_3_3_2_3_2_2_2_2_2_invc6dplopt_shift_inv.txt"},
};

/*
 * 读取高分辨率时间并统一换算为秒。
 * 仅用于平台计时，不参与编码或译码的数值计算。
 * Windows路径使用性能计数器及其频率，其他平台按对应时间接口换算。
 * 时间差才用于测量；绝对读数不是帧数或CPU周期数。
 */
static double now_seconds(void)
{
#ifdef _WIN32
    // 把局部量 inv 置为初始零值或空值，避免沿用未准备的状态。
    static double inv=0;LARGE_INTEGER t,f;
    // 仅在 inv==0 成立时进入下面分支，决定分支条件的处理路径。
    if(inv==0){QueryPerformanceFrequency(&f);inv=1.0/(double)f.QuadPart;}
    QueryPerformanceCounter(&t);return (double)t.QuadPart*inv;
#else
    struct timespec t;timespec_get(&t,TIME_UTC);return (double)t.tv_sec+(double)t.tv_nsec*1e-9;
#endif
}

/*
 * 推进伪随机发生器并返回一个随机字。
 * 状态通过参数保存在调用方，同一种子及相同调用顺序可以重现输入。
 */
static uint32_t rnd32(Random *r)
{
    // 更新旧值 old，供下面依赖该量的计算或存储访问使用。
    uint64_t old=r->state;uint32_t x,rot;
    r->state=old*UINT64_C(6364136223846793005)+UINT64_C(1442695040888963407);
    x=(uint32_t)(((old>>18u)^old)>>27u);rot=(uint32_t)(old>>59u);
    // 把 (x>>rot)|(x<<((0u-rot)&31u)) 作为本次调用结果交回上层，调用者按接口约定解释。
    return (x>>rot)|(x<<((0u-rot)&31u));
}

/*
 * 把外部种子转换为发生器使用的初始状态。
 * 相同种子用于复现实验，不表示各次调用可以共用可变状态。
 */
static Random seeded(uint64_t seed)
{Random r={seed+UINT64_C(0x9E3779B97F4A7C15),0,0};(void)rnd32(&r);return r;}

/*
 * 由均匀随机数生成高斯噪声样本。
 * 噪声方差由调用方另行缩放，此处不计算编码增益。
 */
static double normal(Random *r)
{
    // 把局部量 r->spare 置为初始零值或空值，避免沿用未准备的状态。
    double a,b,s,f;if(r->spare){r->spare=0;return r->saved;}
    do{a=2*((double)rnd32(r)+.5)/4294967296.0-1;b=2*((double)rnd32(r)+.5)/4294967296.0-1;s=a*a+b*b;}while(s>=1||s==0);
    // 更新局部量 f，供下面依赖该量的计算或存储访问使用。
    f=sqrt(-2*log(s)/s);r->saved=b*f;r->spare=1;return a*f;
}

/*
 * 把命令行文本转换为有限数值。
 * 同时检查格式和取值范围，拒绝未完整解析的输入。
 */
static int num(const char *s,uint64_t max,uint64_t *v)
{
    char *end;unsigned long long x;if(!*s||*s=='-')return 0;
    // 把局部量 errno 置为初始零值或空值，避免沿用未准备的状态。
    errno=0;x=strtoull(s,&end,10);if(errno||*end||x>max)return 0;*v=(uint64_t)x;return 1;
}


/*
 * 打印命令行入口及支持的参数。
 * 该说明不参与编译码计算。
 */
static void usage(void)
{
    // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
    puts("LDPC C simulation model\n"
         "  ldpc_sim --mode 0..10 [options]\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --matrix-dir PATH            default ../03_Matrix\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --matrix PATH --k K --n N --z Z --rate D  explicit matrix configuration\n"
         "  --quant 9/7|10/8|float32     default 10/8\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --kernel portable|sse2|reference|auto  default portable\n"
         "  --iterations N              default 27\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --alpha-switch N            default 20: first 20 rounds use 7/8, then 1\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --early 0|1 --min-iterations N\n"
         "  --snrs A,B,C                information-bit Eb/N0 in dB\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --frames N --min-frames N --target-fe N (0 disables error-count stop)\n"
         "  --seed N --warmup N --noiseless 0|1 --all-zero 0|1\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --verify 0|1                1..10 frames; target-fe=0, min-frames=frames\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --information-file PATH     verification input: exactly frames*K binary digits\n"
         "  --bench 0|1                 decoder timing using a pre-generated 64-frame corpus\n"
         // 接续前一段输出字符串，组成完整的使用说明；这里只描述参数，不执行所列操作。
         "  --app-bits N --message-bits N --scale N --float 0|1\n"
         "Output: one JSON event per line. BER counts K information bits only.");
}
/*
 * 读取仿真参数并检查配置边界。
 * 参数决定码长、码率、内核及统计预算，应在创建工作区前固定。
 */
static int parse(int argc,char **argv,Options *o)
{
    // 更新模式 mode，供下面依赖该量的计算或存储访问使用。
    int mode=-1;const char *dir="../03_Matrix";static char matrix_path[4096];
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    memset(o,0,sizeof(*o));o->codec=1;o->scale=8;o->app_bits=10;o->message_bits=8;o->input_bits=10;o->state_bits=16;
    // 更新局部量 o->iterations，供下面依赖该量的计算或存储访问使用。
    o->iterations=27;o->min_iterations=1;o->alpha_switch=20;o->frames=2000;o->target=100;o->min_frames=200;
    // 更新随机种子 o->seed，供下面依赖该量的计算或存储访问使用。
    o->seed=20260921;o->warmup=8;o->snrs="1.0";o->ldpc_kernel=LDPC_KERNEL_PORTABLE;
    // 逐项推进局部量（i）；循环继续条件是 i<argc，边界及步长决定本轮覆盖范围。
    for(int i=1;i<argc;i+=2){
        uint64_t v;const char *k=argv[i],*value;
        // 检查分支条件；当 i+1>=argc 成立时走提前返回或错误处理分支。
        if(i+1>=argc)return 0;
        // 从打包总线提取相应位段形成局部量 value，位段位置必须与接口打包定义一致。
        value=argv[i+1];
        // 仅在 !strcmp(k,"--matrix") 成立时进入下面分支，决定分支条件的处理路径。
        if(!strcmp(k,"--matrix")){o->matrix=value;continue;}
        // 仅在 !strcmp(k,"--matrix-dir") 成立时进入下面分支，决定分支条件的处理路径。
        if(!strcmp(k,"--matrix-dir")){dir=value;continue;}
        // 仅在 !strcmp(k,"--snrs") 成立时进入下面分支，决定分支条件的处理路径。
        if(!strcmp(k,"--snrs")){o->snrs=value;continue;}
        // 仅在 !strcmp(k,"--information-file") 成立时进入下面分支，决定信息的处理路径。
        if(!strcmp(k,"--information-file")){o->input_bits_path=value;continue;}
        // 检查分支条件；当 !strcmp(k,"--codec") 成立时走提前返回或错误处理分支。
        if(!strcmp(k,"--codec")){if(strcmp(value,"ldpc"))return 0;continue;}
        // 仅在 !strcmp(k,"--quant") 成立时进入下面分支，决定分支条件的处理路径。
        if(!strcmp(k,"--quant")){
            o->floating=!strcmp(value,"float32");
            // 仅在 !strcmp(value,"9/7") 成立时进入下面分支，决定分支条件的处理路径。
            if(!strcmp(value,"9/7")){o->app_bits=9;o->message_bits=7;o->scale=4;}
            // 仅在 !strcmp(value,"10/8")||o->floating 成立时进入下面分支，决定分支条件的处理路径。
            else if(!strcmp(value,"10/8")||o->floating){o->app_bits=10;o->message_bits=8;o->scale=8;}
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else return 0;
            continue;
        }
        // 仅在 !strcmp(k,"--kernel")||!strcmp(k,"--ldpc-kernel") 成立时进入下面分支，决定分支条件的处理路径。
        if(!strcmp(k,"--kernel")||!strcmp(k,"--ldpc-kernel")){
            // 把局部量 o->ldpc_sse2_required 置为初始零值或空值，避免沿用未准备的状态。
            o->ldpc_sse2_required=0;
            // 仅在 !strcmp(value,"portable") 成立时进入下面分支，决定分支条件的处理路径。
            if(!strcmp(value,"portable"))o->ldpc_kernel=LDPC_KERNEL_PORTABLE;
            // 仅在 !strcmp(value,"reference") 成立时进入下面分支，决定分支条件的处理路径。
            else if(!strcmp(value,"reference"))o->ldpc_kernel=LDPC_KERNEL_REFERENCE;
            // 仅在 !strcmp(value,"auto") 成立时进入下面分支，决定分支条件的处理路径。
            else if(!strcmp(value,"auto"))o->ldpc_kernel=LDPC_KERNEL_AUTO;
            else if(!strcmp(value,"sse2")){o->ldpc_kernel=LDPC_KERNEL_AUTO;o->ldpc_sse2_required=1;}
            // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
            else return 0;
            continue;
        }
        // 检查分支条件；当 !num(value,UINT64_MAX,&v) 成立时走提前返回或错误处理分支。
        if(!num(value,UINT64_MAX,&v))return 0;
        // 检查模式；当 !strcmp(k,"--mode") 成立时走提前返回或错误处理分支。
        if(!strcmp(k,"--mode")){if(v>10)return 0;mode=(int)v;continue;}
        // 仅在 !strcmp(k,"--seed") 成立时进入下面分支，决定随机种子的处理路径。
        if(!strcmp(k,"--seed")){o->seed=v;continue;}
        // 检查分支条件；当 v>UINT_MAX 成立时走提前返回或错误处理分支。
        if(v>UINT_MAX)return 0;
#define UOPT(key,field) if(!strcmp(k,key)){o->field=(unsigned)v;continue;}
#define BOPT(key,field) if(!strcmp(k,key)){if(v>1)return 0;o->field=(int)v;continue;}
        UOPT("--k",k) UOPT("--n",n) UOPT("--z",z) UOPT("--rate",rate)
        UOPT("--app-bits",app_bits) UOPT("--message-bits",message_bits) UOPT("--scale",scale)
        UOPT("--iterations",iterations) UOPT("--min-iterations",min_iterations) UOPT("--early",early)
        UOPT("--alpha-switch",alpha_switch) UOPT("--frames",frames) UOPT("--target-fe",target)
        UOPT("--min-frames",min_frames) UOPT("--warmup",warmup)
        BOPT("--float",floating) BOPT("--bench",benchmark) BOPT("--noiseless",noiseless)
        BOPT("--all-zero",all_zero) BOPT("--verify",verify)
#undef UOPT
#undef BOPT
        return 0;
    }
    // 仅在 mode>=0 成立时进入下面分支，决定模式的处理路径。
    if(mode>=0){
        // 检查分支条件；当 o->matrix 成立时走提前返回或错误处理分支。
        if(o->matrix)return 0;
        // 更新局部量 m，供下面依赖该量的计算或存储访问使用。
        const Mode *m=&modes[mode];o->k=m->k;o->n=m->n;o->z=m->z;o->rate=m->rate;
        int n=snprintf(matrix_path,sizeof(matrix_path),"%s/%s",dir,m->matrix);
        // 检查项数、容量、候选路径；当 n<0||(size_t)n>=sizeof(matrix_path) 成立时走提前返回或错误处理分支。
        if(n<0||(size_t)n>=sizeof(matrix_path))return 0;
        // 更新局部量 o->matrix，供下面依赖该量的计算或存储访问使用。
        o->matrix=matrix_path;
    }
    // 仅在 o->k<80||o->k>1024||!o->matrix||o->n<=o->k||o->n>8192||!o->z||o->n%o->z||o->k%o->z|| 成立时进入下面分支，决定项数的处理路径。
    if(o->k<80||o->k>1024||!o->matrix||o->n<=o->k||o->n>8192||!o->z||o->n%o->z||o->k%o->z||
       (o->rate!=2&&o->rate!=4&&o->rate!=8)||o->n!=o->k*o->rate||o->scale<1||o->scale>64||
       o->iterations<1||o->iterations>64||o->min_iterations<1||o->min_iterations>o->iterations||o->early>1||
       o->frames<1||o->frames>100000000||o->min_frames<1||o->min_frames>o->frames||
       o->app_bits<3||o->app_bits>12||o->message_bits<3||o->message_bits>8||o->warmup>10000)return 0;
    // 检查核对；当 o->verify&&(o->frames>10||o->benchmark||o->target||o->min_frames!=o->frames) 成立时走提前返回或错误处理分支。
    if(o->verify&&(o->frames>10||o->benchmark||o->target||o->min_frames!=o->frames))return 0;
    // 检查输入比特数组候选路径、核对；当 o->input_bits_path&&(!o->verify||o->all_zero) 成立时走提前返回或错误处理分支。
    if(o->input_bits_path&&(!o->verify||o->all_zero))return 0;
    return 1;
}

/*
 * 按对象所有权释放一条仿真链路的资源。
 * 允许初始化中途失败后调用，避免泄漏已经创建的计划和缓冲区。
 */
static void release(Context *c)
{
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    ldpc_fast_workspace_free(c->ldpc_fast);decoder_workspace_free(&c->lw);ldpc_float_workspace_free(&c->lfw);
    decoder_plan_free(&c->ld);free_encoder_plan(&c->enc);free_matrix(&c->matrix);
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    free(c->source);free(c->code);free(c->decoded);free(c->rhs);free(c->q);free(c->app);free(c->f);free(c->float_app);free(c->verification_input);
}

/*
 * 按编码类型建立矩阵或交织计划、工作区及输入输出缓冲。
 * 帧规格、实际发送长度和内存核算应来自同一配置。
 * 初始化失败时清理已取得的资源，不继续运行半初始化链路。
 */
static int setup(Context *c,const Options *o)
{
    // 批量设置这一段缓存；长度按字节计算，只初始化当前指定范围。
    double start=now_seconds();memset(c,0,sizeof(*c));c->o=*o;c->groups=1;
    if(o->codec==1){
        // 更新局部量 a，供下面依赖该量的计算或存储访问使用。
        Args *a=&c->la;a->matrix_path=o->matrix;a->matrix_dir=".";a->k=(int)o->k;a->n=(int)o->n;a->z=(int)o->z;
        // 更新迭代 a->max_iter，供下面依赖该量的计算或存储访问使用。
        a->max_iter=(int)o->iterations;a->app_limit=(1<<(o->app_bits-1))-1;a->c2v_limit=(1<<(o->message_bits-1))-1;
        a->alpha=.875;a->alpha2=1.0;a->alpha_switch=(int)o->alpha_switch;a->syndrome_check=(int)o->early;a->early_stop_min_iter=(int)o->min_iterations;
        // 更新局部量 c->matrix，供下面依赖该量的计算或存储访问使用。
        c->matrix=load_matrix(a);c->enc=build_encoder_plan(&c->matrix);c->ld=decoder_plan_create(&c->matrix);
        // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
        c->M=o->n;c->rhs=(uint8_t *)calloc(c->M-o->k,1);
        c->shared_bytes=sizeof(c->matrix)+(size_t)c->matrix.mb*(sizeof(int)+sizeof(Edge *))+(size_t)c->matrix.edge_count*sizeof(Edge);
        // 更新预计算计划字节数 c->plan_bytes，供下面依赖该量的计算或存储访问使用。
        c->plan_bytes=c->shared_bytes+sizeof(c->ld)+c->ld.msg_count*sizeof(uint16_t)+(size_t)c->matrix.mb*(sizeof(uint16_t)+sizeof(uint8_t));
        // 仅在 o->floating 成立时进入下面分支，决定分支条件的处理路径。
        if(o->floating){
            c->lfw=ldpc_float_workspace_create(&c->ld);c->float_app=(float *)calloc(c->M,sizeof(float));
            // 检查C2V缓存、V2C行缓存、后验软值；当 !c->lfw.rmsg||!c->lfw.q_cache||!c->float_app 成立时走提前返回或错误处理分支。
            if(!c->lfw.rmsg||!c->lfw.q_cache||!c->float_app)return 0;
            // 更新工作区字节数 c->workspace_bytes，供下面依赖该量的计算或存储访问使用。
            c->workspace_bytes=sizeof(c->lfw)+(c->lfw.msg_count+(size_t)c->lfw.q_cache_len+c->M)*sizeof(float);
        }else{
            c->app=(int *)calloc(c->M,sizeof(int));
            // 仅在 o->ldpc_kernel==LDPC_KERNEL_REFERENCE 成立时进入下面分支，决定分支条件的处理路径。
            if(o->ldpc_kernel==LDPC_KERNEL_REFERENCE){
                c->lw=decoder_workspace_create(&c->ld);
                // 更新工作区字节数 c->workspace_bytes，供下面依赖该量的计算或存储访问使用。
                c->workspace_bytes=sizeof(c->lw)+c->lw.msg_count*sizeof(int8_t)+(size_t)c->lw.q_cache_len*sizeof(int16_t)+(size_t)c->M*sizeof(int);
            }else{
                // 更新局部量 c->ldpc_fast，供下面依赖该量的计算或存储访问使用。
                c->ldpc_fast=ldpc_fast_workspace_create(&c->matrix,&c->ld,o->ldpc_kernel);
                if(!c->ldpc_fast)return 0;
                // 更新工作区字节数 c->workspace_bytes，供下面依赖该量的计算或存储访问使用。
                c->workspace_bytes=ldpc_fast_workspace_bytes(c->ldpc_fast)+(size_t)c->M*sizeof(int);
            }
            // 检查后验软值；当 !c->app 成立时走提前返回或错误处理分支。
            if(!c->app)return 0;
        }
        c->encoder_bytes=sizeof(c->enc)+(size_t)c->enc.op_cap*sizeof(RowOp)+(c->M-o->k);
        // 检查分支条件；当 !c->rhs 成立时走提前返回或错误处理分支。
        if(!c->rhs)return 0;
    }
    if(o->codec==1&&o->ldpc_sse2_required&&(o->floating||!c->ldpc_fast||strcmp(ldpc_fast_backend(c->ldpc_fast,&c->la),"sse2-qc-nms"))){
        // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
        fprintf(stderr,"Requested SSE2 is unavailable for this LDPC build/configuration. Select portable instead.\n");return 0;
    }
    c->source=(uint8_t *)calloc(o->k,1);c->code=(uint8_t *)calloc(c->M,1);c->decoded=(uint8_t *)calloc(o->k,1);
    // 仅在 o->codec==0||o->floating 成立时进入下面分支，决定分支条件的处理路径。
    if(o->codec==0||o->floating)c->f=(float *)calloc(c->M,sizeof(float));
    // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
    else c->q=(int32_t *)calloc(c->M,sizeof(int32_t));
    if(!c->source||!c->code||!c->decoded||((o->codec==0||o->floating)?!c->f:!c->q))return 0;
    // 更新字节数 c->io_bytes，供下面依赖该量的计算或存储访问使用。
    c->io_bytes=(size_t)c->M*sizeof(int32_t)+o->k;
    c->resident_bytes=c->plan_bytes+c->workspace_bytes+c->io_bytes+c->encoder_bytes+c->M+o->k;
    // 更新累计字节数 c->encoder_total_bytes，供下面依赖该量的计算或存储访问使用。
    c->encoder_total_bytes=c->shared_bytes+c->encoder_bytes+c->M+o->k;
    // 仅在 o->input_bits_path 成立时进入下面分支，决定输入比特数组候选路径的处理路径。
    if(o->input_bits_path){
        size_t count=(size_t)o->k*o->frames,pos=0;int ch;FILE *file=fopen(o->input_bits_path,"rb");
        // 检查对象或本分支的前提，条件为 !file；不满足后续要求时不继续使用对应数据。
        if(!file){fprintf(stderr,"Cannot open information-bit input\n");return 0;}
        // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
        c->verification_input=(uint8_t *)malloc(count);
        if(!c->verification_input){fclose(file);return 0;}
        // 在 (ch=fgetc(file))!=EOF 条件下继续推进；循环体负责改变判断所用的状态。
        while((ch=fgetc(file))!=EOF){
            // 仅在 isspace((unsigned char)ch) 成立时进入下面分支，决定分支条件的处理路径。
            if(isspace((unsigned char)ch))continue;
            if((ch!='0'&&ch!='1')||pos>=count){fclose(file);fprintf(stderr,"Information input must contain exactly frames*K binary digits\n");return 0;}
            // 更新输入 c->verification_input[pos++]，供下面依赖该量的计算或存储访问使用。
            c->verification_input[pos++]=(uint8_t)(ch-'0');
        }
        // 更新局部量 good，供下面依赖该量的计算或存储访问使用。
        int good=!ferror(file)&&pos==count;fclose(file);
        if(!good){fprintf(stderr,"Information input length mismatch\n");return 0;}
    }
    // 更新局部量 c->setup_seconds，供下面依赖该量的计算或存储访问使用。
    c->setup_seconds=now_seconds()-start;return 1;
}

/*
 * 使用已建立的计划对当前信息帧编码。
 * 不同码族的CRC、校验位和尾部开销由各自接口处理。
 */
static int encode(Context *c)
{memcpy(c->code,c->source,c->o.k);encode_systematic_with_rhs(&c->matrix,&c->enc,c->code,c->rhs);return 1;}

/*
 * 为当前统计帧准备信息、码字、信道观测及LLR。
 * 随机信息与噪声按确定种子推进，BER保留原始信息作比较。
 * 编码与加噪不应混入纯译码计时窗口。
 */
static int make_frame(Context *c,Random *source,Random *noise,double variance,unsigned frame)
{
    // 更新噪声标准差 sigma，供下面依赖该量的计算或存储访问使用。
    unsigned i;double sigma=sqrt(variance);int limit=(1<<((c->o.codec==1?c->o.app_bits:c->o.input_bits)-1))-1;
    if(c->verification_input)memcpy(c->source,c->verification_input+(size_t)frame*c->o.k,c->o.k);
    // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
    else{
        // 把局部量 ones 置为初始零值或空值，避免沿用未准备的状态。
        unsigned ones=0;
        for(i=0;i<c->o.k;++i){c->source[i]=c->o.all_zero?0:(uint8_t)(rnd32(source)&1u);ones+=c->source[i];}
        /* Verification random frames must be nontrivial; ordinary BER is unchanged. */
        // 检查对象或本分支的前提，条件为 c->o.verify&&!c->o.all_zero；不满足后续要求时不继续使用对应数据。
        if(c->o.verify&&!c->o.all_zero){if(!ones)c->source[0]=1;else if(ones==c->o.k)c->source[0]=0;}
    }
    // 为启动 encode_start 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    double encode_start=c->o.verify?now_seconds():0;
    if(!encode(c))return 0;
    // 仅在 c->o.verify 成立时进入下面分支，决定核对的处理路径。
    if(c->o.verify)c->frame_encode_seconds=now_seconds()-encode_start;
    if(c->o.codec==1&&frame<8&&!syndrome_bits_ok(&c->matrix,c->code))return 0;
    // 逐项推进局部量（i）；循环继续条件是 i<c->M，边界及步长决定本轮覆盖范围。
    for(i=0;i<c->M;++i){
        // 为未限幅 raw 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
        double raw=c->o.noiseless?(1-2.0*c->code[i])*32.0:2*((1-2.0*c->code[i])+sigma*normal(noise))/variance;
        if(c->f)c->f[i]=(float)raw;
        // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
        else{double v=raw*c->o.scale;int low=c->o.codec==3?-256:-limit;if(v>limit)v=limit;if(v<low)v=low;c->q[i]=round_away_from_zero(v);}
    }
    return 1;
}

/*
 * 运行当前帧译码并保存判决及诊断结果。
 * 输入、工作区和输出由已固定的配置匹配，不能跨规格复用错误长度。
 */
static int decode(Context *c,const int32_t *q,const float *f,unsigned *iterations,unsigned *valid)
{
    // 保留本步骤所需的局部量；声明类型决定中间计算和存储容量，不能只按接口位宽缩窄。
    unsigned i;
    // 仅在 c->o.codec==1 成立时进入下面分支，决定分支条件的处理路径。
    if(c->o.codec==1){
        // 仅在 c->o.floating 成立时进入下面分支，决定分支条件的处理路径。
        if(c->o.floating){
            // 更新已用 used，供下面依赖该量的计算或存储访问使用。
            int used=ldpc_float_decode(&c->matrix,&c->ld,&c->lfw,f,c->float_app,&c->la);
            // 检查已用；当 used<0 成立时走提前返回或错误处理分支。
            if(used<0)return 0;
            *iterations=(unsigned)used;
            // 逐项推进局部量（i）；循环继续条件是 i<c->o.k，边界及步长决定本轮覆盖范围。
            for(i=0;i<c->o.k;++i)c->decoded[i]=(uint8_t)(c->float_app[i]<=0.0f);
            *valid=(unsigned)ldpc_float_syndrome_ok(&c->matrix,&c->ld,c->float_app);
        }else{
        // 为已用 used 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
        int used=c->ldpc_fast?ldpc_fast_decode(c->ldpc_fast,(const int *)q,c->app,&c->la):decode_nms_plan(&c->matrix,&c->ld,&c->lw,(const int *)q,c->app,&c->la);
        // 检查已用；当 used<0 成立时走提前返回或错误处理分支。
        if(used<0)return 0;
        *iterations=(unsigned)used;
        // 逐项推进局部量（i）；循环继续条件是 i<c->o.k，边界及步长决定本轮覆盖范围。
        for(i=0;i<c->o.k;++i)c->decoded[i]=(uint8_t)(c->app[i]<=0);
        *valid=(unsigned)(c->ldpc_fast?ldpc_plan_syndrome_ok(&c->matrix,&c->ld,c->app):syndrome_ok(&c->matrix,c->app));
        }
    }
    return 1;
}

/*
 * 输出当前状态或帧结果的诊断记录。
 * 记录用于核对和统计；输出文件的耗时不代表纯译码运算时间。
 */
static void emit(const char *event,const Context *c,const Count *s,double eb,uint64_t seed,double elapsed,size_t corpus)
{
    // 为局部量 mean 选择分支结果；问号前的条件决定使用冒号两侧的哪一个值。
    double mean=s->frames?s->decode_seconds*1e6/s->frames:0;
    printf("{\"numeric_mode\":\"%s\",",c->o.codec==0?"ideal":c->o.floating?"float32":"fixed");
    // 序列化 verification、channel_mode 等结果字段；这些文本输出不参与译码状态更新。
    printf("\"verification\":%s,\"channel_mode\":\"%s\",",c->o.verify?"true":"false",c->o.noiseless?"noiseless":"awgn");
    // 仅在 c->o.verify 成立时进入下面分支，决定核对的处理路径。
    if(c->o.verify)printf("\"encode_seconds\":%.10g,\"encode_us_mean\":%.10g,\"encode_us_max\":%.10g,\"encoder_bytes\":%zu,\"encoder_private_bytes\":%zu,\"encoder_io_bytes\":%zu,\"shared_model_bytes\":%zu,",
                         s->encode_seconds,s->frames?s->encode_seconds*1e6/s->frames:0,s->encode_max_us,c->encoder_total_bytes,c->encoder_bytes,(size_t)c->M+c->o.k,c->shared_bytes);
    printf("\"event\":\"%s\",\"codec\":\"%s\",\"k\":%u,\"rate\":%u,\"code_bits\":%u,\"effective_rate\":%.12g,\"groups\":%u,\"ebn0_db\":%.10g,\"point_seed\":%" PRIu64 ",",event,"LDPC",c->o.k,c->o.codec?c->o.rate:1u,c->M,(double)c->o.k/c->M,c->groups,eb,seed);
    // 仅在 c->o.codec==1 成立时进入下面分支，决定分支条件的处理路径。
    if(c->o.codec==1)printf("\"decoder_backend\":\"%s\",\"model_version\":\"%s\",",c->o.floating?"float32":c->ldpc_fast?ldpc_fast_backend(c->ldpc_fast,&c->la):"reference",LDPC_FAST_VERSION);
    // 序列化 frames、information_bits、bit_errors、frame_errors 等结果字段；这些文本输出不参与译码状态更新。
    printf("\"frames\":%u,\"information_bits\":%" PRIu64 ",\"bit_errors\":%" PRIu64 ",\"frame_errors\":%u,\"error_square_sum\":%" PRIu64 ",",s->frames,(uint64_t)s->frames*c->o.k,s->errors,s->frame_errors,s->error_squares);
    if(c->o.benchmark)printf("\"ber\":null,\"fer\":null,");
    // 上一个条件不成立时采用此路径，避免两个互斥分支同时更新结果。
    else printf("\"ber\":%.12g,\"fer\":%.12g,",s->frames?(double)s->errors/((double)s->frames*c->o.k):0,s->frames?(double)s->frame_errors/s->frames:0);
    printf("\"iterations_total\":%" PRIu64 ",\"mean_iterations_per_block\":",s->iterations);
    // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
    printf("%.9g,",s->frames?(double)s->iterations/(s->frames*(double)c->groups):0);
    // 序列化 check_failed_frames、undetected_error_frames 等结果字段；这些文本输出不参与译码状态更新。
    printf("\"check_failed_frames\":%u,\"undetected_error_frames\":%u,",s->check_failed,s->undetected);
    printf("\"decode_seconds\":%.10g,\"decode_us_mean\":%.10g,\"decode_us_max\":%.10g,\"payload_mbps\":%.9g,\"elapsed_seconds\":%.10g,",s->decode_seconds,mean,s->decode_max_us,s->decode_seconds?(double)s->frames*c->o.k/s->decode_seconds/1e6:0,elapsed);
    // 序列化 decoder_plan_bytes、decoder_workspace_bytes、decoder_io_bytes、decoder_bytes 等结果字段；这些文本输出不参与译码状态更新。
    printf("\"decoder_plan_bytes\":%zu,\"decoder_workspace_bytes\":%zu,\"decoder_io_bytes\":%zu,\"decoder_bytes\":%zu,\"resident_model_bytes\":%zu,\"benchmark_corpus_bytes\":%zu,\"setup_seconds\":%.10g,\"benchmark\":%s}\n",c->plan_bytes,c->workspace_bytes,c->io_bytes,c->plan_bytes+c->workspace_bytes+c->io_bytes,c->resident_bytes,corpus,c->setup_seconds,c->o.benchmark?"true":"false");
}

/*
 * 按0/1顺序输出帧数据。
 * 输出顺序用于逐位比较，不执行额外的交织或码率匹配。
 */
static void json_bits(const uint8_t *bits,unsigned n)
{putchar('"');for(unsigned i=0;i<n;++i)putchar(bits[i]?'1':'0');putchar('"');}

/* Serialization happens AFTER the decode timer. Reuses existing frame buffers;
   files are written by the Python platform, never from the timed decoder. */

/*
 * 保存小批量核对需要的信息、码字、LLR及译码结果。
 * 将编码和译码的计时与内存分别记录，避免混入文件写入开销。
 */
static void emit_verification_frame(const Context *c,unsigned frame,unsigned errors,unsigned iterations,unsigned valid,double us)
{
    // 序列化 event、frame、k、code_bits 等结果字段；这些文本输出不参与译码状态更新。
    printf("{\"event\":\"verification_frame\",\"frame\":%u,\"k\":%u,\"code_bits\":%u,\"bit_errors\":%u,\"iterations\":%u,\"decode_us\":%.10g,",frame,c->o.k,c->M,errors,iterations,us);
    // 序列化 encode_us、encoder_bytes、encoder_private_bytes、encoder_io_bytes 等结果字段；这些文本输出不参与译码状态更新。
    printf("\"encode_us\":%.10g,\"encoder_bytes\":%zu,\"encoder_private_bytes\":%zu,\"encoder_io_bytes\":%zu,\"shared_model_bytes\":%zu,\"codec_pair_bytes\":%zu,",
           c->frame_encode_seconds*1e6,c->encoder_total_bytes,c->encoder_bytes,(size_t)c->M+c->o.k,c->shared_bytes,c->resident_bytes);
    // 序列化 decoder_plan_bytes、decoder_workspace_bytes、decoder_io_bytes、decoder_bytes 等结果字段；这些文本输出不参与译码状态更新。
    printf("\"decoder_plan_bytes\":%zu,\"decoder_workspace_bytes\":%zu,\"decoder_io_bytes\":%zu,\"decoder_bytes\":%zu,\"verification_input_bytes\":%zu,",
           c->plan_bytes,c->workspace_bytes,c->io_bytes,c->plan_bytes+c->workspace_bytes+c->io_bytes,
           c->verification_input?(size_t)c->o.k*c->o.frames:0);
    printf("\"check_pass\":%s,\"llr_type\":\"%s\",\"information\":",valid==2?"null":valid?"true":"false",c->q?"int32":"float32");
    json_bits(c->source,c->o.k);printf(",\"encoded\":");json_bits(c->code,c->M);
    // 序列化 decoded、llr 等结果字段；这些文本输出不参与译码状态更新。
    printf(",\"decoded\":");json_bits(c->decoded,c->o.k);printf(",\"llr\":[");
    // 逐项推进局部量（i）；循环继续条件是 i<c->M，边界及步长决定本轮覆盖范围。
    for(unsigned i=0;i<c->M;++i){if(i)putchar(',');if(c->q)printf("%" PRId32,c->q[i]);else printf("%.9g",(double)c->f[i]);}
    // 输出本步骤的参数或结果说明；该文本只供平台显示或结果文件读取。
    printf("]}\n");fflush(stdout);
}

/*
 * 运行一个或多个信噪比统计点。
 * 逐帧比较原始信息与译码结果，分别累积错误位数和错误帧数。
 * 达到已配置的停止条件后保存实际计数，不用目标预算替代实际分母。
 * 编码、信道和文件操作与译码计时窗口分开。
 */
static int point(Context *c,double eb)
{
    // 通过按位异或形成随机种子 seed；这里合并的是二进制关系，不产生算术进位。
    uint64_t seed=c->o.seed^((uint64_t)(int64_t)llround(eb*1000000.0)*UINT64_C(0x9E3779B97F4A7C15));
    Random source=seeded(seed),noise=seeded(seed^UINT64_C(0xA59B1374D0826CEF));
    // 更新局部量 variance，供下面依赖该量的计算或存储访问使用。
    double variance=1.0/(2.0*((double)c->o.k/c->M)*pow(10.0,eb/10.0)),start,last_emit;
    Count s={0};unsigned i,iterations,valid;int32_t *qc=NULL;float *fc=NULL;size_t corpus=0;
    // 仅在 c->o.benchmark 成立时进入下面分支，决定分支条件的处理路径。
    if(c->o.benchmark){
        // 更新局部量 corpus，供下面依赖该量的计算或存储访问使用。
        corpus=(size_t)64*c->M*sizeof(int32_t);
        if(c->q)qc=(int32_t *)malloc(corpus);else fc=(float *)malloc(corpus);
        // 检查对象或本分支的前提，条件为 !qc&&!fc；不满足后续要求时不继续使用对应数据。
        if(!qc&&!fc)return 0;
        for(i=0;i<64;++i){if(!make_frame(c,&source,&noise,variance,i)){free(qc);free(fc);return 0;}if(qc)memcpy(qc+(size_t)i*c->M,c->q,(size_t)c->M*sizeof(int32_t));else memcpy(fc+(size_t)i*c->M,c->f,(size_t)c->M*sizeof(float));}
    }
    /* Warmup uses no simulation RNG, so stopping/options do not alter channel prefixes. */
    // 逐项推进局部量（i）；循环继续条件是 i<c->M，边界及步长决定本轮覆盖范围。
    for(i=0;i<c->M;++i){if(c->q)c->q[i]=32;else c->f[i]=32;}
    for(i=0;i<c->o.warmup;++i){
        // 检查核对；当 c->o.verify&&!encode(c) 成立时走提前返回或错误处理分支。
        if(c->o.verify&&!encode(c)){free(qc);free(fc);return 0;}
        if(!decode(c,c->q,c->f,&iterations,&valid)){free(qc);free(fc);return 0;}
    }
    // 更新启动 start，供下面依赖该量的计算或存储访问使用。
    start=last_emit=now_seconds();emit("point_start",c,&s,eb,seed,0,corpus);
    // 在 s.frames<c->o.frames 条件下继续推进；循环体负责改变判断所用的状态。
    while(s.frames<c->o.frames){
        unsigned e=0;double t,dt;const int32_t *q=c->q;const float *f=c->f;
        // 仅在 c->o.benchmark 成立时进入下面分支，决定分支条件的处理路径。
        if(c->o.benchmark){size_t offset=(size_t)(s.frames%64u)*c->M;if(qc)q=qc+offset;else f=fc+offset;}
        else if(!make_frame(c,&source,&noise,variance,s.frames)){free(qc);free(fc);return 0;}
        // 仅在 c->o.verify 成立时进入下面分支，决定核对的处理路径。
        if(c->o.verify){double enc_us=c->frame_encode_seconds*1e6;s.encode_seconds+=c->frame_encode_seconds;if(enc_us>s.encode_max_us)s.encode_max_us=enc_us;}
        t=now_seconds();if(!decode(c,q,f,&iterations,&valid)){free(qc);free(fc);return 0;}dt=now_seconds()-t;
        // 对局部量 s.decode_seconds 执行累加，保留该变量此前的累计贡献。
        s.decode_seconds+=dt;if(dt*1e6>s.decode_max_us)s.decode_max_us=dt*1e6;
        if(!c->o.benchmark){for(i=0;i<c->o.k;++i)e+=(unsigned)(c->source[i]!=c->decoded[i]);s.errors+=e;s.error_squares+=(uint64_t)e*e;if(e){++s.frame_errors;if(valid==1&&c->o.codec)++s.undetected;}}
        // 仅在 c->o.verify 成立时进入下面分支，决定核对的处理路径。
        if(c->o.verify)emit_verification_frame(c,s.frames+1u,e,iterations,valid,dt*1e6);
        // 仅在 valid==0 成立时进入下面分支，决定有效标志的处理路径。
        if(valid==0)++s.check_failed;
        s.iterations+=iterations;++s.frames;
        // 仅在 (s.frames&63u)==0u 成立时进入下面分支，决定分支条件的处理路径。
        if((s.frames&63u)==0u){double tnow=now_seconds();if(tnow-last_emit>=.25){emit("progress",c,&s,eb,seed,tnow-start,corpus);last_emit=tnow;}}
        if(!c->o.benchmark&&c->o.target&&s.frames>=c->o.min_frames&&s.frame_errors>=c->o.target)break;
    }
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    emit("point_done",c,&s,eb,seed,now_seconds()-start,corpus);free(qc);free(fc);return 1;
}

/*
 * 组织平台的参数解析、对象创建、帧处理及结果输出。
 * 先固定本次配置，再运行仿真或文件核对，结束时统一清理资源。
 * 计数结果只代表实际完成的帧，不能把退出或失败帧当作成功样本。
 */
int main(int argc,char **argv)
{
    // 更新局部量 ok，供下面依赖该量的计算或存储访问使用。
    Options o;Context c;char *list,*token;int ok=1;unsigned points=0;
    if(argc==1||(argc==2&&!strcmp(argv[1],"--help"))){usage();return 0;}
    // 检查分支条件；当 !parse(argc,argv,&o) 成立时走提前返回或错误处理分支。
    if(!parse(argc,argv,&o)){fprintf(stderr,"Invalid LDPC options. Use --help.\n");return 2;}
    /* Small batches serialize full frames: buffer the text, then flush once per
       frame. This avoids one pipe write per bit; codec timers exclude it. */
    setvbuf(stdout,NULL,o.verify?_IOFBF:_IONBF,o.verify?65536u:0u);
    // 按当前规格取得所需存储；按分配接口处理失败，并由对应释放入口归还。
    list=(char *)malloc(strlen(o.snrs)+1);if(!list)return 3;strcpy(list,o.snrs);
    /* Validate the entire scan before creating plans or running a partial job. */
    for(token=strtok(list,",");token;token=strtok(NULL,",")){char *end;double v=strtod(token,&end);if(!*token||*end||!(v>=-20&&v<=30)||++points>201){free(list);return 2;}}
    // 检查对象或本分支的前提，条件为 !points||(o.verify&&points!=1)；不满足后续要求时不继续使用对应数据。
    if(!points||(o.verify&&points!=1)){free(list);return 2;}
    if(!setup(&c,&o)){release(&c);free(list);fprintf(stderr,"Codec setup failed\n");return 3;}
    strcpy(list,o.snrs);
    for(token=strtok(list,",");token;token=strtok(NULL,","))if(!point(&c,strtod(token,NULL))){ok=0;break;}
    // 释放这里持有的动态对象；释放后不能继续解引用对应地址。
    release(&c);free(list);if(!ok){fprintf(stderr,"Simulation failed\n");return 4;}return 0;
}
