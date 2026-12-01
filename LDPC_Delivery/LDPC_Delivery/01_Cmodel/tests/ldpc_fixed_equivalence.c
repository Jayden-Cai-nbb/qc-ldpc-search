/* Differential validation of complete APP/C2V arrays, not only hard decisions. */
#include "../src/ldpc_fast/decoder_fast.h"
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned rng=23092026u;
static unsigned rnd(void){rng=rng*1664525u+1013904223u;return rng;}
static int synthetic(void)
{
    const int lifts[]={1,2,3,5,7,9,15,17,31};int cases=0;
    for(unsigned zi=0;zi<sizeof(lifts)/sizeof(lifts[0]);++zi)for(int duplicate=0;duplicate<2;++duplicate){
        LdpcMatrix m={0};m.z=lifts[zi];m.nb=6;m.mb=3;m.n=6*m.z;m.k=3*m.z;m.edge_count=9;
        int degrees[]={1,3,5};Edge e0[1]={{0,0,0}},e1[3],e2[5];Edge *edges[]={e0,e1,e2};
        m.row_degree=degrees;m.rows=edges;
        for(int j=0;j<3;++j){e1[j].col=j;e1[j].shift=(j*3+1)%m.z;e1[j].global=j+1;}
        for(int j=0;j<5;++j){e2[j].col=j+1;e2[j].shift=(j*5+2)%m.z;e2[j].global=j+4;}
        if(duplicate)e2[2].col=e2[1].col;
        DecoderPlan p=decoder_plan_create(&m);DecoderWorkspace ref=decoder_workspace_create(&p);
        LdpcFastWorkspace *fast=ldpc_fast_workspace_create(&m,&p,LDPC_KERNEL_AUTO);
        if(!fast)return -1;
        int in[186],expected[186],actual[186];int8_t messages[279];
        Args a={0};a.app_limit=511;a.c2v_limit=127;a.alpha=.875;a.alpha2=1.0;a.alpha_switch=20;a.early_stop_min_iter=1;
        if(duplicate&&strcmp(ldpc_fast_backend(fast,&a),"portable-nms"))return -1;
        for(int trial=0;trial<20;++trial){
            a.max_iter=trial%2?27:1;a.syndrome_check=trial>9;
            for(int j=0;j<m.n;++j)in[j]=trial==0?0:trial==1?INT_MIN:trial==2?INT_MAX:(int)(rnd()%1023u)-511;
            int used=decode_nms_plan(&m,&p,&ref,in,expected,&a);
            if(ldpc_fast_decode(fast,in,actual,&a)!=used||memcmp(actual,expected,(size_t)m.n*sizeof(int)))return -1;
            if(ldpc_fast_export_messages(fast,messages,sizeof(messages))||memcmp(messages,ref.rmsg,p.msg_count))return -1;
            ++cases;
        }
        a.app_limit=0;if(ldpc_fast_decode(fast,in,actual,&a)!=-1)return -1;
        if(ldpc_fast_export_messages(fast,messages,0)!=-1)return -1;
        ldpc_fast_workspace_free(fast);decoder_workspace_free(&ref);decoder_plan_free(&p);
    }
    return cases;
}
int main(int argc,char **argv)
{
    if(argc==2&&!strcmp(argv[1],"--synthetic")){int count=synthetic();if(count<0)return 9;printf("{\"passed\":true,\"synthetic_cases\":%d}\n",count);return 0;}
    if(argc!=5)return 2;
    Args a={0};a.matrix_path=argv[1];a.matrix_dir=".";a.k=atoi(argv[2]);a.n=atoi(argv[3]);a.z=atoi(argv[4]);
    a.alpha=.875;a.alpha2=1.0;a.alpha_switch=20;a.max_iter=27;a.early_stop_min_iter=1;
    LdpcMatrix m=load_matrix(&a);DecoderPlan p=decoder_plan_create(&m);DecoderWorkspace ref=decoder_workspace_create(&p);
    LdpcFastWorkspace *fast[2]={ldpc_fast_workspace_create(&m,&p,LDPC_KERNEL_AUTO),ldpc_fast_workspace_create(&m,&p,LDPC_KERNEL_PORTABLE)};
    int *input=(int *)malloc((size_t)m.n*sizeof(int)),*expected=(int *)malloc((size_t)m.n*sizeof(int)),*actual=(int *)malloc((size_t)m.n*sizeof(int));
    int8_t *messages=(int8_t *)malloc(p.msg_count);int cases=0,early=0;
    if(!fast[0]||!fast[1]||!input||!expected||!actual||!messages)return 3;
    for(int quant=0;quant<2;++quant)for(int trial=0;trial<32;++trial){
        a.app_limit=quant?511:255;a.c2v_limit=quant?127:63;
        for(int i=0;i<m.n;++i){
            unsigned u=rnd();int v=(int)(u%1281u)-640;
            switch(trial%8){
                case 0:v=0;break;
                case 1:v=INT_MAX;break;
                case 2:v=INT_MIN;break;
                case 3:v=(int)(u%3u)-1;break;
                case 4:v=(i&1)?a.app_limit:-a.app_limit;break;
                case 5:v=(int)(u%21u)-10;break;
                case 6:v=(int)(u%1023u)-511;break;
                default:break;
            }input[i]=v;
        }
        static const int rounds[]={1,2,3,19,20,21,22,27};
        for(unsigned step=0;step<sizeof(rounds)/sizeof(rounds[0]);++step){
            a.max_iter=rounds[step];a.syndrome_check=trial>=16;a.early_stop_min_iter=trial%2?1:a.max_iter;
            int used=decode_nms_plan(&m,&p,&ref,input,expected,&a);
            if(used<a.max_iter)++early;
            for(int kernel=0;kernel<2;++kernel){
                int got=ldpc_fast_decode(fast[kernel],input,actual,&a);
                if(got!=used||memcmp(expected,actual,(size_t)m.n*sizeof(int))){fprintf(stderr,"APP/iteration mismatch trial=%d quant=%d iter=%d kernel=%d\n",trial,quant,a.max_iter,kernel);return 4;}
                if(ldpc_fast_export_messages(fast[kernel],messages,p.msg_count)||memcmp(ref.rmsg,messages,p.msg_count)){fprintf(stderr,"C2V mismatch trial=%d iter=%d kernel=%d\n",trial,a.max_iter,kernel);return 5;}
                if(syndrome_ok(&m,actual)!=ldpc_plan_syndrome_ok(&m,&p,actual))return 6;
            }++cases;
        }
    }
    /* Alternate limits and alpha settings exercise general C and fallback. */
    double alphas[]={0.0,.73,.749999,.75,.750001,.874999,.875,.875001,.999999,1.0};
    int limits[]={7,255,511,2047,4095,4096,32767};
    a.max_iter=4;a.syndrome_check=0;a.early_stop_min_iter=1;
    for(unsigned q=0;q<sizeof(limits)/sizeof(limits[0]);++q)for(unsigned v=0;v<sizeof(alphas)/sizeof(alphas[0]);++v){
        a.app_limit=limits[q];a.c2v_limit=127;a.alpha=alphas[v];a.alpha2=.75;a.alpha_switch=(int)(v%5u);
        for(int i=0;i<m.n;++i)input[i]=(int)(rnd()%65535u)-32767;
        int used=decode_nms_plan(&m,&p,&ref,input,expected,&a);
        for(int kernel=0;kernel<2;++kernel){
            if(ldpc_fast_decode(fast[kernel],input,actual,&a)!=used||memcmp(expected,actual,(size_t)m.n*sizeof(int)))return 7;
            if(ldpc_fast_export_messages(fast[kernel],messages,p.msg_count)||memcmp(ref.rmsg,messages,p.msg_count))return 8;
        }++cases;
    }
    /* In-place input/output is supported. Both reference and fast reset state. */
    a.app_limit=511;a.c2v_limit=127;a.alpha=.875;a.alpha2=1;a.alpha_switch=20;a.max_iter=27;
    for(int i=0;i<m.n;++i)input[i]=(int)(rnd()%1023u)-511;
    int used=decode_nms_plan(&m,&p,&ref,input,expected,&a);
    memcpy(actual,input,(size_t)m.n*sizeof(int));
    if(ldpc_fast_decode(fast[0],actual,actual,&a)!=used||memcmp(actual,expected,(size_t)m.n*sizeof(int)))return 10;
    printf("{\"passed\":true,\"k\":%d,\"n\":%d,\"cases\":%d,\"early_stop_cases\":%d,\"compared\":\"APP/C2V/iterations/syndrome\"}\n",m.k,m.n,cases+1,early);
    for(int k=0;k<2;++k)ldpc_fast_workspace_free(fast[k]);
    free(input);free(expected);free(actual);free(messages);decoder_workspace_free(&ref);decoder_plan_free(&p);free_matrix(&m);return 0;
}
