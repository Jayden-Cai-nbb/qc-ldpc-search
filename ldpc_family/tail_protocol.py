"""Multi-SNR FER/UFE constraints, separate from independent BER validation."""
import hashlib,json,math,time
from pathlib import Path
from .dynamic_workers import ScheduledPairedEvaluator
from .search_validation import tail_review
from .search_evaluation import atomic_json


class TailPairedEvaluator(ScheduledPairedEvaluator):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        metadata=json.loads(self.exe.with_suffix('.json').read_text(encoding='utf-8'))
        if not metadata.get('capabilities',{}).get('joint_ufe'):
            raise ValueError('Joint-UFE sampling is required; legacy missing joints are not zero events')

    def group(self,*args,**kwargs):
        records=super().group(*args,**kwargs)
        for record in records[1:]:
            p=record['paired_counts'];anchor=record['anchor_point'];point=record['point']
            required=['both_ufe','base_only_ufe','candidate_only_ufe']
            if any(k not in p or p[k]<0 for k in required):raise ValueError('Missing/invalid UFE joint counts')
            if p['both_ufe']+p['base_only_ufe']!=anchor['undetected_error_frames'] or p['both_ufe']+p['candidate_only_ufe']!=point['undetected_error_frames']:
                raise ValueError('UFE joint counts do not match marginals')
            if p['both_ufe']>p['both_fe']:raise ValueError('Joint UFE is not a subset of joint frame errors')
            if anchor['undetected_error_frames']>anchor['frame_errors'] or point['undetected_error_frames']>point['frame_errors']:
                raise ValueError('UFE marginal is not a subset of information-frame errors')
        return records


def load_profile(path,mode,ufe_margin):
    profile=json.loads(Path(path).read_text(encoding='utf-8'))
    if profile['mode']!=mode or mode not in (0,1,2,3,4,5,6,8,10):raise ValueError('Use a matching explicitly supported family profile')
    if ufe_margin is None or not math.isfinite(ufe_margin) or ufe_margin<=0:raise ValueError('Specify --ufe-margin explicitly; hardware UFE tolerance is not assumed')
    offsets=profile['tail_offsets_db']
    if len(offsets)<2 or offsets!=sorted(set(offsets)) or not all(math.isfinite(x) and x>0 for x in offsets):raise ValueError('Invalid tail offsets')
    if not math.isfinite(profile['FER_margin']) or profile['FER_margin']<=0 or not 0<profile['selection_alpha']<1 or type(profile['selection_cohort']) is not int or not 1<=profile['selection_cohort']<=15:raise ValueError('Invalid tail profile or paired-frontend cohort capacity')
    looks=profile['selection_looks']
    if not looks or looks!=sorted(set(looks)) or any(type(n) is not int or n<40000 or n%40000 for n in looks):raise ValueError('Tail looks require increasing complete8-family batches')
    if not math.isfinite(profile['selection_minutes']) or profile['selection_minutes']<=0 or not 0<profile['selection_budget_fraction']<1:raise ValueError('Invalid selection budget')
    if 'search_policy' in profile:
        c=profile['search_policy']
        if c['version'] not in (6,7,8,9) or (mode==10 and c['version'] not in (7,8)) or (mode in (3,4,5,6) and c['version']!=8) or (mode in (0,1,2) and c['version']!=9):raise ValueError('Unknown or incompatible selection policy')
        for key in ['training_tail_candidates','training_tail_cohort','selection_max_cohorts']:
            if type(c[key]) is not int or c[key]<1:raise ValueError('Invalid coverage bound: '+key)
        if c['training_tail_cohort']>15 or c['training_tail_candidates']<c['training_tail_cohort']:raise ValueError('Invalid training cohort capacity')
        if not 0<c['training_tail_fraction']<.5 or not 0<c['training_tail_alpha']<1:raise ValueError('Invalid training risk budget')
        if any(not math.isfinite(c[k]) or c[k]<=0 for k in ['training_tail_slice_seconds','formal_reserve_seconds']):raise ValueError('Invalid wall-time reserves')
        if c.get('training_tail_accrual') and (not math.isfinite(c.get('training_tail_initial_seconds',30)) or c.get('training_tail_initial_seconds',30)<0):raise ValueError('Invalid accrued training budget')
        if 'max_formal_finalists' in c and (type(c['max_formal_finalists']) is not int or not 1<=c['max_formal_finalists']<=profile['selection_cohort']):raise ValueError('Invalid formal finalist cap')
        values=c['training_tail_looks']
        if not values or values!=sorted(set(values)) or any(type(n) is not int or n<40000 or n%40000 for n in values):raise ValueError('Invalid training risk looks')
    return dict(profile,UFE_margin=float(ufe_margin))


def tail_grid(profile,center):
    values=sorted({round(center+d,1) for d in profile['tail_offsets_db']})
    if len(values)<2:raise ValueError('Tail offsets collapse after SNR rounding')
    return values


def event_views(records,event):
    if event=='FER':return records
    if event!='UFE':raise ValueError('Unknown tail event')
    result=[]
    for record in records:
        count=record['point']['undetected_error_frames'];nf=record['point']['frames']
        row=dict(record,point=dict(record['point'],frame_errors=count,bit_errors=count,error_square_sum=count,information_bits=nf))
        p=record.get('paired_counts',{})
        if 'both_ufe' in p:row['paired_counts']=dict(both_fe=p['both_ufe'],base_only_fe=p['base_only_ufe'],candidate_only_fe=p['candidate_only_ufe'])
        else:row.pop('paired_counts',None)
        result.append(row)
    return result


def multi_tail_review(reference,candidate,snrs,alpha,fer_margin,ufe_margin):
    checks={};fer=[];ufe=[];frames=[];rejected=False
    for snr in snrs:
        b=[r for r in reference if abs(r['point']['ebn0_db']-snr)<1e-8]
        c=[r for r in candidate if abs(r['point']['ebn0_db']-snr)<1e-8];by_event={}
        for event,margin in [('FER',fer_margin),('UFE',ufe_margin)]:
            if not b or not c:r=dict(status='inconclusive',FER_ratio_upper=None,FER_ratio_lower=0.,candidate_frames=0,baseline_frames=0,margin=margin)
            else:
                if sum(x['point']['frames'] for x in b)!=sum(x['point']['frames'] for x in c):raise ValueError('Unmatched tail prefixes')
                if event=='UFE' and any('both_ufe' not in x.get('paired_counts',{}) for x in c):raise ValueError('Joint UFE events are required')
                r=tail_review(event_views(b,event),event_views(c,event),alpha,margin)
            if r.get('FER_ratio_lower',0)>margin:rejected=True
            by_event[event]=dict(r,event=event);(fer if event=='FER' else ufe).append(r)
        checks[str(snr)]=by_event;frames.append(by_event['FER']['candidate_frames'])
    all_pass=all(r['status']=='noninferiority_confirmed' for r in fer+ufe)
    def upper(rows):return None if any(r['FER_ratio_upper'] is None for r in rows) else max(r['FER_ratio_upper'] for r in rows)
    return dict(status='noninferiority_confirmed' if all_pass else 'inconclusive',degradation_confirmed=rejected,
        FER_ratio_upper=upper(fer),FER_ratio_lower=max(r.get('FER_ratio_lower',0) for r in fer),
        UFE_ratio_upper=upper(ufe),UFE_ratio_lower=max(r.get('FER_ratio_lower',0) for r in ufe),candidate_frames=min(frames),
        checks_by_snr=checks,summary_scope='Worst FER/UFE bounds across mandatory SNRs; counts remain per-SNR')


def alpha_allocation(family_alpha,finalists,looks,snrs,curves=2):
    if not 0<family_alpha<1 or min(finalists,looks,snrs)<1:raise ValueError('Invalid family allocation')
    if curves not in (1,2):raise ValueError('Supported curve counts are one or two')
    return family_alpha*.5/(finalists*curves*looks),family_alpha*.5/(finalists*snrs*2)


def choose_after_veto(rows,baseline_edges):
    eligible=sorted((r for r in rows if not r.get('multi_tail_training',{}).get('degradation_confirmed',False)),key=lambda r:(r['score'],r['edges'],r['sha256']))
    groups=[('primary_best',eligible),('same_edge_best',[r for r in eligible if r['edges']==baseline_edges]),
        ('tail_confirmed_training',[r for r in eligible if r.get('multi_tail_training',{}).get('status')=='noninferiority_confirmed'])];selected={}
    for role,values in groups:
        if values:
            row=values[0];selected.setdefault(row['sha256'],dict(row,selection_roles=[]))['selection_roles'].append(role)
    return list(selected.values())


def preselect_frontier(rows,baseline,materialize,profile,snrs,master,exe,workers,deadline,out,worker_plan=None):
    """Spend a capped training budget on a small, fixed frontier, then veto clear risks."""
    if profile.get('search_policy'):
        from .k256_policy import preselect_policy_frontier
        return preselect_policy_frontier(rows,baseline,materialize,profile,snrs,master,exe,workers,deadline,out,worker_plan)
    out=Path(out);ranked=sorted(rows,key=lambda r:(r['score'],r['edges'],r['sha256']));limit=profile['selection_cohort']
    cohort=ranked[:max(1,limit-2)]+[r for r in ranked if r['edges']==baseline.edges][:2]
    cohort=list({r['sha256']:r for r in cohort}.values())
    cohort.extend(r for r in ranked if r['sha256'] not in {x['sha256'] for x in cohort});cohort=[dict(r) for r in cohort[:limit]]
    if not cohort:return [],dict(status='empty_training_frontier')
    directory=out/'selection_training';directory.mkdir(parents=True,exist_ok=True)
    seconds=min(profile['selection_minutes']*60,max(0,deadline-time.monotonic())*profile['selection_budget_fraction'])
    cut=time.monotonic()+seconds;stage='selection_tail_'+hashlib.sha256((str(out)+str(time.time_ns())).encode()).hexdigest()[:12]
    ev=TailPairedEvaluator(directory,master,baseline,exe,workers,cut,worker_plan=worker_plan)
    alpha=profile['selection_alpha']/(len(cohort)*len(snrs)*2);status='completed';items={r['sha256']:materialize(r) for r in cohort}
    def update(row,b,c):
        prior=row.get('multi_tail_training',{}).get('degradation_confirmed',False)
        value=multi_tail_review(b,c,snrs,alpha,profile['FER_margin'],profile['UFE_margin'])
        value['degradation_confirmed']|=prior;row['multi_tail_training']=value
    def progress(n,total):
        value=dict(phase='selection_tail_training',completed_jobs=n,total_jobs=total,simulated_frames=ev.frames_executed,remaining_selection_seconds=max(0,cut-time.monotonic()))
        atomic_json(out/'progress.json',value);print(json.dumps(value),flush=True)
    try:
        for total in profile['selection_looks']:
            active=[r for r in cohort if not r.get('multi_tail_training',{}).get('degradation_confirmed',False) and r.get('multi_tail_training',{}).get('status')!='noninferiority_confirmed']
            if not active:break
            records=ev.measure([baseline]+[items[r['sha256']] for r in active],snrs,stage,5000,range(8),total//40000,'10/8',progress)
            for row in active:update(row,records[baseline.sha256],records[row['sha256']])
    except TimeoutError:
        status='selection_budget_exhausted'
        for row in cohort:
            b=[];c=[]
            for snr in snrs:
                x,y=ev.tail_prefix(items[row['sha256']],snr,stage);b+=x;c+=y
            update(row,b,c)
    summary=dict(status=status,stage=stage,snrs=snrs,alpha_per_event_anytime=alpha,simulated_frames=ev.frames_executed,cohort=cohort,
        scope='Training-only veto. Missing/inconclusive bounds are provisional; only clear degradation is vetoed. Independent formal validation must pass all constraints.')
    atomic_json(directory/'selection_report.json',summary)
    return choose_after_veto(cohort,baseline.edges),summary
