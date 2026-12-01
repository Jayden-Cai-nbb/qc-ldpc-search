/* A measurement frontend around the unchanged delivery implementation.
 * Baseline input is bitwise the original make_frame output. For candidate C,
 * q_C = sign(code_B)*sign(code_C)*q_B. The odd symmetric quantizer makes this
 * exactly a sign-aligned AWGN coupling, with unchanged marginal channel laws.
 */
#define main ldpc_original_delivery_main
#include "../LDPC_Delivery/LDPC_Delivery/01_Cmodel/src/ldpc_sim.c"
#undef main

typedef struct { uint64_t both,base_only,candidate_only,error_product,ufe_both,ufe_base_only,ufe_candidate_only; } PairCounts;

int main(int argc,char **argv)
{
    const char *paired[15];unsigned extra=0;int plain_argc=1,trace=0;
    char **plain=(char **)calloc((size_t)argc+1,sizeof(char *));
    if(!plain)return 3;
    plain[0]=argv[0];
    if(argc==2&&!strcmp(argv[1],"--help")){usage();puts("  --paired-matrix PATH (repeat up to 15 times)");free(plain);return 0;}
    for(int i=1;i<argc;i+=2){
        if(i+1>=argc){free(plain);return 2;}
        if(!strcmp(argv[i],"--trace-errors")){
            if(strcmp(argv[i+1],"0")&&strcmp(argv[i+1],"1")){free(plain);return 2;}
            trace=!strcmp(argv[i+1],"1");
        }else if(!strcmp(argv[i],"--paired-matrix")){
            if(extra>=15){free(plain);return 2;}
            paired[extra++]=argv[i+1];
        }else{plain[plain_argc++]=argv[i];plain[plain_argc++]=argv[i+1];}
    }
    Options o;
    if(!parse(plain_argc,plain,&o)||o.floating||o.benchmark||o.verify||o.early||o.target||o.warmup||
       o.all_zero||o.noiseless||o.iterations!=27||o.alpha_switch!=20||strchr(o.snrs,',')){
        fprintf(stderr,"Paired sampler requires fixed random-information 27-round NMS, one SNR, no early/error stop or warmup.\n");
        free(plain);return 2;
    }
    char *snr_end;double eb=strtod(o.snrs,&snr_end);
    if(*snr_end||!(eb>=-20&&eb<=30)){free(plain);return 2;}
    unsigned total=extra+1;
    Context *contexts=(Context *)calloc(total,sizeof(Context));
    Count *counts=(Count *)calloc(total,sizeof(Count));
    PairCounts *pairs=(PairCounts *)calloc(total,sizeof(PairCounts));
    unsigned *errors=(unsigned *)calloc(total,sizeof(unsigned));
    unsigned *ufes=(unsigned *)calloc(total,sizeof(unsigned));
    int32_t *channel=(int32_t *)malloc((size_t)o.n*sizeof(int32_t));
    uint8_t *base_code=(uint8_t *)malloc(o.n),*information=(uint8_t *)malloc(o.k);
    if(!contexts||!counts||!pairs||!errors||!ufes||!channel||!base_code||!information){free(plain);return 3;}
    for(unsigned j=0;j<total;++j){
        Options options=o;if(j)options.matrix=paired[j-1];
        if(!setup(&contexts[j],&options)){fprintf(stderr,"Paired codec setup failed at %u\n",j);return 3;}
    }
    uint64_t seed=o.seed^((uint64_t)(int64_t)llround(eb*1000000.0)*UINT64_C(0x9E3779B97F4A7C15));
    Random source=seeded(seed),noise=seeded(seed^UINT64_C(0xA59B1374D0826CEF));
    double variance=1.0/(2.0*((double)o.k/o.n)*pow(10.0,eb/10.0));
    double start=now_seconds();
    setvbuf(stdout,NULL,_IOFBF,65536u);
    for(unsigned frame=0;frame<o.frames;++frame){
        if(!make_frame(&contexts[0],&source,&noise,variance,frame)){fprintf(stderr,"Baseline frame generation failed\n");return 4;}
        /* The delivery decoder permits input/output aliasing: preserve channel. */
        memcpy(channel,contexts[0].q,(size_t)o.n*sizeof(int32_t));
        memcpy(base_code,contexts[0].code,o.n);memcpy(information,contexts[0].source,o.k);
        for(unsigned j=0;j<total;++j){
            Context *c=&contexts[j];unsigned iterations,valid;
            if(j){
                memcpy(c->source,information,o.k);
                if(!encode(c)){fprintf(stderr,"Paired encoder failed\n");return 4;}
                if(frame<8&&!syndrome_bits_ok(&c->matrix,c->code)){fprintf(stderr,"Paired codeword syndrome failed\n");return 4;}
                for(unsigned bit=0;bit<o.n;++bit)
                    c->q[bit]=c->code[bit]==base_code[bit]?channel[bit]:-channel[bit];
            }
            double before=now_seconds();
            if(!decode(c,c->q,NULL,&iterations,&valid)){fprintf(stderr,"Paired decode failed\n");return 4;}
            double dt=now_seconds()-before;
            unsigned e=0;for(unsigned bit=0;bit<o.k;++bit)e+=(unsigned)(c->source[bit]!=c->decoded[bit]);
            ufes[j]=(unsigned)(e!=0&&valid==1);
            if(trace&&e){
                unsigned full=0;
                for(unsigned bit=0;bit<o.n;++bit)full+=(unsigned)((c->app[bit]<=0)!=c->code[bit]);
                printf("{\"event\":\"error_trace\",\"context\":%u,\"frame\":%u,\"information_errors\":%u,\"valid\":%u,\"full_error_weight\":%u,\"positions\":[",j,frame,e,valid,full);
                int comma=0;
                for(unsigned bit=0;bit<o.n;++bit)if((c->app[bit]<=0)!=c->code[bit]){if(comma)putchar(',');printf("%u",bit);comma=1;}
                puts("]}");
            }
            errors[j]=e;Count *s=&counts[j];
            s->errors+=e;s->error_squares+=(uint64_t)e*e;s->iterations+=iterations;++s->frames;
            s->decode_seconds+=dt;if(dt*1e6>s->decode_max_us)s->decode_max_us=dt*1e6;
            if(e){++s->frame_errors;if(valid==1)++s->undetected;}
            if(valid==0)++s->check_failed;
            if(j){
                int b=errors[0]!=0,t=e!=0;
                pairs[j].both+=(unsigned)(b&&t);pairs[j].base_only+=(unsigned)(b&&!t);
                pairs[j].candidate_only+=(unsigned)(!b&&t);
                pairs[j].error_product+=(uint64_t)errors[0]*e;
                b=ufes[0]!=0;t=ufes[j]!=0;
                pairs[j].ufe_both+=(unsigned)(b&&t);pairs[j].ufe_base_only+=(unsigned)(b&&!t);
                pairs[j].ufe_candidate_only+=(unsigned)(!b&&t);
            }
        }
    }
    double elapsed=now_seconds()-start;
    for(unsigned j=0;j<total;++j)emit("point_done",&contexts[j],&counts[j],eb,seed,elapsed,0);
    printf("{\"event\":\"paired_statistics\",\"sampling\":\"sign_aligned_AWGN_v2_ufe\",\"pairs\":[");
    for(unsigned j=1;j<total;++j){
        if(j>1)putchar(',');
        printf("{\"index\":%u,\"both_fe\":%" PRIu64 ",\"base_only_fe\":%" PRIu64 ",\"candidate_only_fe\":%" PRIu64 ",\"sum_error_product\":%" PRIu64 ",\"both_ufe\":%" PRIu64 ",\"base_only_ufe\":%" PRIu64 ",\"candidate_only_ufe\":%" PRIu64 "}",
               j,pairs[j].both,pairs[j].base_only,pairs[j].candidate_only,pairs[j].error_product,pairs[j].ufe_both,pairs[j].ufe_base_only,pairs[j].ufe_candidate_only);
    }
    puts("]}");
    for(unsigned j=0;j<total;++j)release(&contexts[j]);
    free(contexts);free(counts);free(pairs);free(errors);free(ufes);free(channel);free(base_code);free(information);free(plain);return 0;
}
