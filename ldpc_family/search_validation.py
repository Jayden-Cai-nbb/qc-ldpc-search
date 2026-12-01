"""Independent paired-batch confidence analysis and reviewable search exports."""
from __future__ import annotations
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.stats import beta
from . import delivery
from .search_evaluation import aggregate,crossing,atomic_json


def binomial_interval(errors,frames,alpha):
    lower=0.0 if errors==0 else float(beta.ppf(alpha/2,errors,frames-errors+1))
    upper=1.0 if errors==frames else float(beta.ppf(1-alpha/2,errors+1,frames-errors))
    return lower,upper


def batch_arrays(records):
    by={}
    for record in records:
        identity=record['identity'];snr=float(record['point']['ebn0_db'])
        by.setdefault(snr,{})[(identity['family'],identity['batch'])]=record
    keys=sorted(by);ids=sorted(next(iter(by.values())))
    if any(sorted(by[s])!=ids for s in keys):raise ValueError('Incomplete paired curve batches')
    errors=np.array([[by[s][i]['point']['bit_errors'] for i in ids] for s in keys],dtype=np.float64)
    bits=np.array([[by[s][i]['point']['information_bits'] for i in ids] for s in keys],dtype=np.float64)
    if not np.all(bits==bits[0,0]):raise ValueError('Bootstrap requires equal fixed-frame batches')
    return np.array(keys),ids,errors,float(bits[0,0])


def roots(xs,ys,target=1e-5):
    a,b=ys[:,:-1],ys[:,1:]
    valid=(a>target)&(b<target)&(b>0)
    exact=(ys==target);exact_count=exact.sum(axis=1)
    count=valid.sum(axis=1)+exact_count;column=valid.argmax(axis=1);rows=np.arange(len(ys))
    low=a[rows,column];high=b[rows,column]
    with np.errstate(divide='ignore',invalid='ignore'):
        result=xs[column]+(np.log(target)-np.log(low))/(np.log(high)-np.log(low))*(xs[column+1]-xs[column])
    result[exact_count==1]=xs[exact.argmax(axis=1)[exact_count==1]]
    result[count!=1]=np.nan
    return result


def bootstrap_gain(reference,candidate,resamples=100000,seed=1,alpha=.05):
    xs,ids,b,bits=batch_arrays(reference);xc,idc,c,bitsc=batch_arrays(candidate)
    if not np.array_equal(xs,xc) or ids!=idc or bits!=bitsc:raise ValueError('Unpaired validation data')
    rng=np.random.default_rng(seed);deltas=[];n=b.shape[1]
    for start in range(0,resamples,256):
        size=min(256,resamples-start);rb=[];rc=[]
        # Independent SNR streams; preserve baseline/candidate pairing within SNR.
        for j in range(len(xs)):
            indices=rng.integers(0,n,size=(size,n))
            rb.append(b[j][indices].mean(axis=1)/bits)
            rc.append(c[j][indices].mean(axis=1)/bits)
        deltas.append(roots(xs,np.array(rb).T)-roots(xs,np.array(rc).T))
    deltas=np.concatenate(deltas);finite=np.sort(deltas[np.isfinite(deltas)])
    invalid=resamples-len(finite)
    def lower(p):
        index=max(0,math.ceil(p*resamples)-1)-invalid
        return None if index<0 else float(finite[min(index,len(finite)-1)])
    def upper(p):
        index=max(0,math.ceil(p*resamples)-1)
        return None if index>=len(finite) else float(finite[index])
    return dict(resamples=resamples,paired_batches=n,unbracketed_fraction=invalid/resamples,
                gain_ci95_db=[lower(.025),upper(.975)],
                gain_adjusted_ci_db=[lower(alpha/2),upper(1-alpha/2)],alpha_per_comparison=alpha,
                invalid_treatment='unbracketed replicates are unbounded for conservative interval endpoints')


def analyze(reference,candidate,min_fe=200,resamples=100000,seed=1,alpha=.05,max_bracket_width=None):
    base=aggregate(reference);trial=aggregate(candidate)
    b=crossing(base,min_fe=min_fe);c=crossing(trial,min_fe=min_fe)
    result=dict(baseline_points=base,candidate_points=trial,baseline_crossing=b,candidate_crossing=c,
                gain_db=None,status='insufficient_bracket_statistics')
    if b is None or c is None:return result
    if max_bracket_width is not None and any(x['bracket'][1]-x['bracket'][0]>max_bracket_width+1e-8 for x in [b,c]):
        result['status']='insufficient_fine_bracket';result['max_bracket_width']=max_bracket_width;return result
    result['gain_db']=b['ebn0_db']-c['ebn0_db']
    result.update(bootstrap_gain(reference,candidate,resamples,seed,alpha))
    lo=result['gain_adjusted_ci_db'][0]
    result['status']='gain_confirmed' if lo is not None and lo>0 and result['unbracketed_fraction']<=.05 else 'gain_not_confirmed'
    return result


def tail_review(reference,candidate,alpha=.05,margin=1.2):
    b=aggregate(reference)[0];c=aggregate(candidate)[0]
    bl,bu=binomial_interval(b['frame_errors'],b['frames'],alpha)
    cl,cu=binomial_interval(c['frame_errors'],c['frames'],alpha)
    ratio=cu/bl if bl>0 else None
    result=dict(baseline_frames=b['frames'],baseline_FE=b['frame_errors'],candidate_frames=c['frames'],candidate_FE=c['frame_errors'],
                baseline_FER_interval=[bl,bu],candidate_FER_interval=[cl,cu],FER_ratio_upper=ratio,
                margin=margin,status='noninferiority_confirmed' if ratio is not None and ratio<=margin else 'inconclusive')
    from .paired_tail import paired_tail_bounds
    paired=paired_tail_bounds(candidate,alpha,margin)
    if paired:
        if paired['both_fe']+paired['base_only_fe']!=b['frame_errors'] or paired['both_fe']+paired['candidate_only_fe']!=c['frame_errors']:
            raise ValueError('Tail pairs do not match the supplied baseline/candidate records')
        result['marginal_CP_ratio_upper']=ratio;result.update(paired)
        result['marginal_CP_note']='Pointwise reference intervals; the decision uses the paired anytime confidence sequence'
        upper=paired['FER_ratio_upper']
        result['status']='noninferiority_confirmed' if upper is not None and upper<=margin else 'inconclusive'
    return result


def export(root,baseline,finalists,analyses,run_info):
    root=Path(root);out=root/'finalists';out.mkdir(exist_ok=True)
    primary_only=run_info.get('primary_only',False)
    from .io_utils import write_aff3ct_qc,write_matrix
    for item in [baseline]+list(finalists):
        label='baseline' if item.sha256==baseline.sha256 else item.name
        # Keep exact LF identity of the evaluated headerless matrix.
        from .matrix_search import matrix_text
        path=out/(label+'.txt');path.write_text(matrix_text(item.qc),encoding='ascii',newline='\n')
        if delivery.digest(path)!=item.sha256:raise ValueError('Export differs from evaluated matrix')
        write_aff3ct_qc(out/(label+'.qc'),item.qc,delivery.entries()[item.mode]['z'])
        write_matrix(out/(label+'_base.txt'),[[int(s>=0) for s in row] for row in item.qc])
        atomic_json(out/(label+'.json'),item.record())
    rows=[]
    for item in finalists:
        data=analyses.get(item.sha256,{})
        primary=data.get('10/8',{});review=data.get('9/7',{});tail=data.get('tail',{})
        p=primary.get('gain_adjusted_ci_db',[None,None]);q=review.get('gain_adjusted_ci_db',[None,None])
        accepted=(primary.get('status')=='gain_confirmed' and (primary_only or (q[0] is not None and q[0]>=-.05)) and tail.get('status')=='noninferiority_confirmed')
        rows.append(dict(candidate=item.name,sha256=item.sha256,mode=item.mode,edges=item.edges,baseline_edges=baseline.edges,
                         work_ratio=item.edges/baseline.edges,max_row=item.max_row,distance_upper=item.distance_upper,
                         expanded_edges=item.edges*delivery.entries()[item.mode]['z'],
                         edge_updates_per_frame=27*item.edges*delivery.entries()[item.mode]['z'],
                         baseline_distance_upper=baseline.distance_upper,primary_gain_db=primary.get('gain_db'),
                         primary_gain_ci_low=p[0],primary_gain_ci_high=p[1],review_gain_db=review.get('gain_db'),
                         review_gain_ci_low=q[0],review_gain_ci_high=q[1],tail_FER_ratio_upper=tail.get('FER_ratio_upper'),
                         status=('validated_10_8_only' if primary_only else 'validated_under_contract') if accepted else 'not_fully_validated',
                         primary_status=primary.get('status','not_evaluated'),review_status='not_requested' if primary_only else review.get('status','not_evaluated')))
    if rows:
        with (root/'summary.csv').open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    atomic_json(root/'validation_analysis.json',analyses)
    atomic_json(root/'run_summary.json',dict(run_info,finalists=rows))
    description='仅10/8；9/7未运行' if primary_only else '10/8主评、9/7复核'
    lines=['# 单模式矩阵搜索结果','',f"模式 {baseline.mode}；固定27轮交付NMS，{description}。原固化矩阵未被覆盖。",'',
           f"运行状态：{run_info.get('status')}。本阶段用时：{run_info.get('elapsed_seconds',0)/3600:.3f}小时。",'',
           '| 候选 | 边数 | 信息重量≤2的距离上界 | 10/8增益dB | 校正区间dB | '+('' if primary_only else '9/7增益dB | ')+'尾部FER比上界 | 状态 |',
           '|---|---|---|---|---|'+('' if primary_only else '---|')+'---|---|']
    for row in rows:
        lines.append(f"| {row['candidate']} | {row['edges']} | {row['distance_upper']} | {row['primary_gain_db']} | [{row['primary_gain_ci_low']}, {row['primary_gain_ci_high']}] | "+('' if primary_only else f"{row['review_gain_db']} | ")+f"{row['tail_FER_ratio_upper']} | {row['status']} |")
    lines+=['','探索评分与验证数据分离；缺少可靠括点、错误帧不足或区间无界时不确认增益。',
            '同边数结果与增减边结果分别记录；工作量比不等同于实测时延。完整原始批次、命令和哈希见measurements目录。',
            '低权码字只给出最小距离上界，不能作为实测增益。候选晋升仍需人工决定。']
    (root/'RESULTS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        quants=['10/8'] if primary_only else ['10/8','9/7']
        fig,axes=plt.subplots(1,len(quants),figsize=(6*len(quants),4.5))
        for ax,quant in zip(np.atleast_1d(axes),quants):
            references=[analyses.get(item.sha256,{}).get(quant,{}).get('baseline_points',[]) for item in finalists]
            points=max(references,key=lambda ps:sum(p['frames'] for p in ps),default=[])
            plotted=bool(points)
            if points:
                n=min(p['frames'] for p in points)
                ax.semilogy([p['ebn0_db'] for p in points],[p['ber'] if p['bit_errors'] else np.nan for p in points],'k.-',label=f'Baseline E={baseline.edges}, n={n/1e6:g}M/point')
            for item in finalists:
                data=analyses.get(item.sha256,{}).get(quant,{})
                if data.get('candidate_points'):
                    points=data['candidate_points'];n=min(p['frames'] for p in points)
                    ax.semilogy([p['ebn0_db'] for p in points],[p['ber'] if p['bit_errors'] else np.nan for p in points],'.-',label=f'{item.name[2:10]} E={item.edges}, n={n/1e6:g}M/point')
            ax.axhline(1e-5,color='gray',linestyle='--',linewidth=.8);ax.grid(True,which='both',alpha=.3)
            ax.set(xlabel='Information-bit Eb/N0 (dB)',ylabel='Information BER',title=f'27-round NMS {quant}')
            if plotted:ax.legend(fontsize=8)
        fig.tight_layout();fig.savefig(root/'validation_BER.png',dpi=170);plt.close(fig)
    except ImportError:pass
    return rows
