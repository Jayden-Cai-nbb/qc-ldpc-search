/* Independent, deliberately slow per-edge NMS oracle. No shared min1/min2 logic. */
#include "../src/ldpc_float/decoder_float.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void reference(const LdpcMatrix *m, const float *input, float *app, const Args *a)
{
    float messages[128] = {0}, q[8];
    memcpy(app, input, (size_t)m->n*sizeof(float));
    for (int it = 0; it < a->max_iter; ++it) {
        float alpha = (float)((a->alpha_switch > 0 && it >= a->alpha_switch) ? a->alpha2 : a->alpha);
        int base = 0;
        for (int row = 0; row < m->mb; ++row) for (int bit = 0; bit < m->z; ++bit) {
            int degree = m->row_degree[row];
            for (int j = 0; j < degree; ++j) {
                Edge edge = m->rows[row][j];
                int v = edge.col*m->z+(bit+edge.shift)%m->z;
                q[j] = app[v]-messages[base+j];
            }
            for (int j = 0; j < degree; ++j) {
                float mag = FLT_MAX; unsigned negative = 0;
                for (int other = 0; other < degree; ++other) if (other != j) {
                    if (fabsf(q[other]) < mag) mag = fabsf(q[other]);
                    negative ^= (unsigned)(q[other] < 0);
                }
                float value = alpha*mag;
                if (negative) value = -value;
                Edge edge = m->rows[row][j];
                int v = edge.col*m->z+(bit+edge.shift)%m->z;
                messages[base+j] = value;
                app[v] = q[j]+value;
            }
            base += degree;
        }
    }
}

int main(void)
{
    int degrees[3] = {3,4,3};
    Edge row0[] = {{0,0,0},{1,1,1},{3,2,2}};
    Edge row1[] = {{0,2,3},{2,0,4},{3,1,5},{4,2,6}};
    Edge row2[] = {{1,2,7},{2,1,8},{4,0,9}};
    Edge *rows[] = {row0,row1,row2};
    LdpcMatrix m = {6,15,3,3,5,10,degrees,rows};
    DecoderPlan p = decoder_plan_create(&m);
    LdpcFloatWorkspace w = ldpc_float_workspace_create(&p);
    Args a = {0};
    a.alpha=.875; a.alpha2=1; a.alpha_switch=20; a.early_stop_min_iter=1;
    float input[15], app[15], expected[15], scaled[15], app_scaled[15];
    unsigned rng=13; int switch_witness=0;
    const int iterations[] = {1,2,19,20,21,27};
    for (int trial=0; trial<200; ++trial) {
        for (int i=0;i<15;++i) {
            rng=rng*1664525u+1013904223u;
            input[i] = trial==0 ? 0 : (float)((int)(rng%129u)-64)/8;
            scaled[i] = input[i]*8;
        }
        for (unsigned ii=0;ii<sizeof(iterations)/sizeof(iterations[0]);++ii) {
            a.max_iter=iterations[ii];
            if(ldpc_float_decode(&m,&p,&w,input,app,&a)!=a.max_iter)return 1;
            reference(&m,input,expected,&a);
            for(int i=0;i<15;++i)
                if(!isfinite(app[i])||fabsf(app[i]-expected[i])>2e-5f*(1+fabsf(expected[i])))return 2;
            if(ldpc_float_decode(&m,&p,&w,scaled,app_scaled,&a)!=a.max_iter)return 3;
            for(int i=0;i<15;++i)if(app_scaled[i]!=app[i]*8)return 4;
        }
        a.max_iter=21;a.alpha_switch=20;
        reference(&m,input,app,&a);a.alpha_switch=19;reference(&m,input,expected,&a);
        if(memcmp(app,expected,sizeof(app))!=0)switch_witness=1;
        a.alpha_switch=20;
    }
    if(!switch_witness)return 5;
    /* Large input must survive unclipped; zero ties keep the delivered LDPC decision. */
    for(int i=0;i<15;++i)input[i]=1000;
    a.max_iter=27;a.syndrome_check=1;a.early_stop_min_iter=3;
    if(ldpc_float_decode(&m,&p,&w,input,app,&a)!=3||app[0]<=511)return 6;
    memset(input,0,sizeof(input));
    if(ldpc_float_decode(&m,&p,&w,input,app,&a)!=27||ldpc_float_syndrome_ok(&m,&p,app))return 7;
    input[0]=NAN;if(ldpc_float_decode(&m,&p,&w,input,app,&a)!=-1)return 8;
    for(int i=0;i<15;++i)input[i]=FLT_MAX;
    if(ldpc_float_decode(&m,&p,&w,input,app,&a)!=-1)return 9;
    ldpc_float_workspace_free(&w);decoder_plan_free(&p);
    puts("Float32 NMS oracle, scaling, switch boundary, ties, early stop: PASS");return 0;
}
