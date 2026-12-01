"""Freeze BER/same-edge/tail-balanced alternatives, then validate fresh streams."""
from __future__ import annotations
import argparse,csv,hashlib,json,sys,time
from datetime import datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family import delivery
from ldpc_family.matrix_search import candidate
from ldpc_family.search_evaluation import Evaluator,aggregate,crossing,atomic_json
from ldpc_family.search_validation import analyze,tail_review,export
from ldpc_family.paired_evaluation import PairedEvaluator


def choose_alternatives(rows,baseline_edges,baseline_tail,margin=1.2,known_weight_floor=None,guard_same_edge=False):
    rows=sorted(rows,key=lambda x:(x['score'],x['edges'],x['sha256']))
    selected={}
    groups=[('primary_best',rows),('same_edge_best',[x for x in rows if x['edges']==baseline_edges]),
            ('tail_balanced',[x for x in rows if x.get('tail_training',{}).get('fer',float('inf'))<=margin*baseline_tail
                             and (known_weight_floor is None or x['distance_upper']>=known_weight_floor)])]
    if guard_same_edge:
        guarded=[x for x in groups[2][1] if x['edges']==baseline_edges]
        if guarded:groups[1]=('same_edge_guarded',guarded)
    for name,group in groups:
        if not group:continue
        row=group[0]
        if row['sha256'] not in selected:selected[row['sha256']]=dict(row,selection_roles=[])
        selected[row['sha256']]['selection_roles'].append(name)
    return list(selected.values())


def pending_tail_groups(items,analyses,snrs):
    # Stopping a confirmed event/SNR sequence uses its original anytime bound.
    return [(snr,[item for item in items if any(
        analyses.get(item.sha256,{}).get('tail',{}).get('checks_by_snr',{}).get(str(snr),{}).get(event,{}).get('status')!='noninferiority_confirmed'
        for event in ['FER','UFE'])]) for snr in snrs]


def matched_tail_prefix(ev,item,snrs,stage):
    baseline=[];candidate=[]
    for snr in snrs:
        b,c=ev.tail_prefix(item,snr,stage);baseline+=b;candidate+=c
    return baseline,candidate


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--search-run',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--deadline',required=True);p.add_argument('--workers',type=int,default=8)
    p.add_argument('--bootstrap',type=int,default=100000);p.add_argument('--min-fe',type=int,default=200)
    p.add_argument('--max-frames',type=int,default=16000000)
    p.add_argument('--paired-exe',type=Path)
    p.add_argument('--max-tail-frames',type=int,default=64000000)
    p.add_argument('--family-alpha',type=float,default=.05)
    p.add_argument('--looks',default='1000000,4000000,16000000')
    p.add_argument('--guard-same-edge',action='store_true')
    p.add_argument('--locate-both-quants',action='store_true')
    p.add_argument('--primary-only',action='store_true',help='Only10/8; never sample or certify9/7')
    p.add_argument('--max-bracket-width',type=float,default=.05)
    p.add_argument('--worker-plan',type=Path)
    p.add_argument('--tail-profile',type=Path,help='Optional multi-SNR FER/UFE protocol; changes the declared acceptance contract')
    p.add_argument('--ufe-margin',type=float,help='Explicit UFE ratio margin for a multi-event profile')
    a=p.parse_args();a.search_run=a.search_run.resolve();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True)
    if a.primary_only and a.locate_both_quants:p.error('--primary-only cannot request both-quant localization')
    if a.max_frames<40000:p.error('Validation requires at least eight fixed 5000-frame batches')
    if not 0<a.family_alpha<1:p.error('Invalid comparison family alpha')
    if (a.out/'run_manifest.json').exists():p.error('Validation output already has a run identity')
    end=datetime.fromisoformat(a.deadline);seconds=(end-datetime.now(end.tzinfo)).total_seconds()
    if seconds<=0:p.error('Original experiment budget is exhausted')
    start=time.monotonic();deadline=start+seconds
    parent=json.loads((a.search_run/'run_manifest.json').read_text(encoding='utf-8'))
    if parent['status'] in ('running','validation_running'):p.error('Stop the search phase before freezing the frontier')
    mode=parent['mode'];spec,path=delivery.baseline(mode);band=tuple(parent['edge_band'])
    source_matrix_sha256=delivery.digest(path)
    baseline=candidate(delivery.read_matrix(path,spec['z'],spec['rows']),mode,'baseline','delivery',band)
    if parent.get('baseline',{}).get('sha256')!=baseline.sha256 or parent.get('executable_sha256')!=delivery.digest(delivery.EXE) or parent.get('contract')!=delivery.CONFIG:
        p.error('Parent search baseline, decoder or scoring contract differs from the active frozen configuration')
    profile=None
    if a.tail_profile:
        from ldpc_family.tail_protocol import load_profile,tail_grid,preselect_frontier,TailPairedEvaluator,multi_tail_review,alpha_allocation
        if not a.paired_exe:p.error('Multi-event profile requires a verified joint-UFE frontend')
        profile=load_profile(a.tail_profile,mode,a.ufe_margin)
    source=a.out/'source_snapshot';source.mkdir(exist_ok=True)
    source_files=['scripts/validate_search_frontier.py','ldpc_family/matrix_search.py','ldpc_family/search_evaluation.py',
                  'ldpc_family/search_validation.py','ldpc_family/paired_evaluation.py','ldpc_family/paired_tail.py',
                  'tools/paired_delivery_sampler.c','ldpc_family/delivery.py','baseline/config.json','matrices/index.json']
    if a.worker_plan:source_files+=['ldpc_family/dynamic_workers.py']
    if profile:source_files+=['ldpc_family/tail_protocol.py','ldpc_family/dynamic_workers.py','tools/paired_delivery_sampler_tail.c']
    if profile and profile.get('search_policy'):source_files+=['ldpc_family/k256_policy.py']
    if profile and profile.get('search_policy',{}).get('development_exclusions'):
        catalog=ROOT/profile['search_policy']['development_exclusions']
        (source/'development_exclusions.json').write_bytes(catalog.read_bytes())
    hashes={}
    for relative in source_files:
        dest=source/relative;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes((ROOT/relative).read_bytes());hashes[relative]=delivery.digest(dest)
    pool={}
    for name in ['refine_archive.json','quality_archive.json','refine_ranking.json','mechanism_probe_archive.json','fine_voltage_archive.json']:
        if not (a.search_run/name).exists():continue
        data=(a.search_run/name).read_bytes();(source/name).write_bytes(data);value=json.loads(data)
        rows=value['candidates'].values() if isinstance(value,dict) else value
        for row in rows:
            if row.get('ranking_status')!='usable' or row['sha256']==baseline.sha256:continue
            prior=pool.get(row['sha256'],{})
            pool[row['sha256']]=dict(row,**{k:v for k,v in prior.items() if k in ['tail_training','tail_ratio_training','training_risk','restricted_spectrum','spectrum_key','repair_lineage']})
    def materialize(row):
        qc=delivery.read_matrix(Path(row.get('matrix_path',a.search_run/'matrices'/(row['candidate']+'.txt'))),spec['z'],spec['rows'])
        item=candidate(qc,mode,row['branch'],row['parent'],band)
        if item is None or item.sha256!=row['sha256']:raise ValueError('Training candidate identity changed')
        return item
    training=Evaluator(a.search_run,int(parent.get('arguments',{}).get('seed',20261029)),a.workers,deadline)
    pilot=json.loads((a.search_run/'training_design.json').read_text(encoding='utf-8'))['pilot_crossing']
    tail_snr=round(pilot['ebn0_db']+.3,1)
    tail_snrs=tail_grid(profile,pilot['ebn0_db']) if profile else [tail_snr]
    ranked=sorted(pool.values(),key=lambda x:x['score'])
    # Predeclared training-only tail completion; no formal data participates.
    probe=ranked[:12]+[x for x in ranked if x['distance_upper']>=baseline.distance_upper][:6]
    same=[x for x in ranked if x['edges']==baseline.edges]
    if same:probe.append(same[0])
    if a.guard_same_edge:probe.extend([x for x in same if x['distance_upper']>=baseline.distance_upper][:6])
    probe=list({x['sha256']:x for x in probe}.values())
    selection_summary=None
    if profile:
        chosen,selection_summary=preselect_frontier(ranked,baseline,materialize,profile,tail_snrs,int(parent.get('arguments',{}).get('seed',20261029)),a.paired_exe,a.workers,deadline,a.out,a.worker_plan)
        base_tail=dict(summary_scope='Per-candidate matched training prefixes are in selection_training/selection_report.json')
        if not chosen:
            result=dict(status='no_surviving_frontier',mode=mode,finalists=[],selection_summary=selection_summary,tail_protocol=profile,
                baseline_evaluated_sha256=baseline.sha256,baseline_source_sha256=source_matrix_sha256,
                executable_sha256=delivery.digest(delivery.EXE),contract=delivery.CONFIG,formal_validation_started=False,
                baseline_unchanged=delivery.digest(path)==source_matrix_sha256)
            result.update(primary_only=a.primary_only,review_quantization_status='not_requested' if a.primary_only else 'required')
            atomic_json(a.out/'run_manifest.json',result);atomic_json(a.out/'run_summary.json',result);return
    else:
        data=training.measure([baseline]+[materialize(x) for x in probe],[tail_snr],'training_tail_probe',250000,families=range(4))
        base_tail=aggregate(data[baseline.sha256])[0]
        for row in probe:
            point=aggregate(data[row['sha256']])[0];pool[row['sha256']]['tail_training']=point
            pool[row['sha256']]['tail_ratio_training']=point['fer']/base_tail['fer'] if base_tail['fer'] else None
        chosen=choose_alternatives(list(pool.values()),baseline.edges,base_tail['fer'],known_weight_floor=baseline.distance_upper,guard_same_edge=a.guard_same_edge)
    finalists=[materialize(x) for x in chosen];items=[baseline]+finalists
    if not finalists:raise ValueError('No precisely refined finalist')
    now=datetime.now(end.tzinfo).isoformat(timespec='seconds')
    frozen=dict(at=now,roles={x['sha256']:x['selection_roles'] for x in chosen},finalists=[x.record() for x in finalists],
                training_selection=chosen,baseline_tail_training=base_tail,
                policy='target-best, same-E best (prefer weight/tail guarded when requested), and best target score among training tail FER <=1.2 baseline with enumerated info-weight<=2 minimum >=baseline; no holdout inspected',
                source_sha256=hashes,deadline=a.deadline,guard_same_edge=a.guard_same_edge)
    if profile:frozen.update(policy='Fixed BER/same-edge frontier after multi-SNR training veto; provisional survivors require fresh confirmation of every FER/UFE constraint',tail_protocol=profile,selection_summary=selection_summary)
    atomic_json(a.out/'frozen_finalists.json',frozen)
    namespace=hashlib.sha256((str(a.out)+now+json.dumps([x.sha256 for x in finalists])).encode()).hexdigest()[:12]
    if profile:ev=TailPairedEvaluator(a.out,20261029,baseline,a.paired_exe,a.workers,deadline,worker_plan=a.worker_plan)
    elif a.worker_plan:
        from ldpc_family.dynamic_workers import ScheduledEvaluator,ScheduledPairedEvaluator
        ev=(ScheduledPairedEvaluator(a.out,20261029,baseline,a.paired_exe,a.workers,deadline,worker_plan=a.worker_plan) if a.paired_exe else ScheduledEvaluator(a.out,20261029,a.workers,deadline,worker_plan=a.worker_plan))
    else:ev=(PairedEvaluator(a.out,20261029,baseline,a.paired_exe,a.workers,deadline) if a.paired_exe else Evaluator(a.out,20261029,a.workers,deadline))
    info=dict(status='running',started_at=now,mode=mode,parent_search=str(a.search_run),frozen_finalists=[x.record() for x in finalists],
              source_sha256=hashes,deadline=a.deadline,validation_namespace=namespace,contract=delivery.CONFIG,
              executable_sha256=delivery.digest(delivery.EXE),baseline_source_sha256=source_matrix_sha256,
              baseline_evaluated_sha256=baseline.sha256,scope='fresh independent validation; no matrix promotion')
    info.update(primary_only=a.primary_only,formal_validation_started=True,quantizations_run=['10/8'] if a.primary_only else ['10/8','9/7'],
                review_quantization_status='not_requested' if a.primary_only else 'required')
    if a.paired_exe:info.update(paired_frontend_sha256=delivery.digest(a.paired_exe.resolve()),sampling='sign-aligned AWGN, original baseline stream and decoder preserved')
    if profile:
        info.update(tail_protocol=profile,selection_summary=selection_summary,tail_profile_sha256=delivery.digest(a.tail_profile),acceptance='All mandatory SNR FER/UFE constraints and10/8 primary gain;9/7 not requested' if a.primary_only else 'All mandatory SNR FER/UFE constraints, primary gain and original review tolerance')
        (source/'tail_profile.json').write_bytes(a.tail_profile.read_bytes())
    atomic_json(a.out/'run_manifest.json',info);analyses={};states={x.sha256:'active' for x in finalists}
    def progress(phase,**more):
        state=dict(phase=phase,at=datetime.now(end.tzinfo).isoformat(timespec='seconds'),elapsed_seconds=time.monotonic()-start,
                   remaining_seconds=max(0,deadline-time.monotonic()),simulated_frames=ev.frames_executed,states=states,**more)
        atomic_json(a.out/'progress.json',state);print(json.dumps(state,ensure_ascii=False),flush=True)
    def publish():
        info.update(elapsed_seconds=time.monotonic()-start,candidate_states=states,simulated_frames=ev.frames_executed)
        rows=export(a.out,baseline,finalists,analyses,info)
        if profile:
            text=['','## Mandatory multi-SNR FER/UFE contract','',f'Profile: {profile["profile"]}; FER margin={profile["FER_margin"]}; UFE margin={profile["UFE_margin"]}. Every event/SNR must pass.','',
                '| candidate | SNR | event | lower ratio | upper ratio | status |','|---|---:|---|---|---|---|']
            for item in finalists:
                for snr,events in analyses.get(item.sha256,{}).get('tail',{}).get('checks_by_snr',{}).items():
                    for event,r in events.items():text.append(f'| {item.name} | {snr} | {event} | {r.get("FER_ratio_lower")} | {r["FER_ratio_upper"]} | {r["status"]} |')
            with (a.out/'RESULTS.md').open('a',encoding='utf-8') as f:f.write('\n'.join(text)+'\n')
        return rows
    def review_tail(b,c):
        return multi_tail_review(b,c,tail_snrs,tail_alpha,profile['FER_margin'],profile['UFE_margin']) if profile else tail_review(b,c,tail_alpha)
    fer_margin=profile['FER_margin'] if profile else 1.2
    try:
        centers=[pilot['ebn0_db']]+[x['exploratory_crossing']['ebn0_db'] for x in chosen if x.get('exploratory_crossing')]
        snrs=sorted({round(round(c*20)/20+d,2) for c in centers for d in [-.05,0,.05]})
        for _ in range(8):
            locate=ev.measure(items,snrs,'locate_'+namespace,100000)
            location_sets=[locate]
            if a.locate_both_quants:location_sets.append(ev.measure(items,snrs,'locate_'+namespace,100000,quant='9/7'))
            missing=[]
            for located in location_sets:
                for item in items:
                    points=aggregate(located[item.sha256])
                    root=crossing(points,min_fe=3)
                    if root is not None and root['bracket'][1]-root['bracket'][0]>a.max_bracket_width+1e-8:
                        missing.append(round(round(sum(root['bracket'])/2*20)/20,2))
                    elif root is None:
                        if min(x['ber'] for x in points)>1e-5:missing.append(round(max(snrs)+.1,2))
                        elif max(x['ber'] for x in points)<1e-5:missing.append(round(min(snrs)-.1,2))
            if not missing:break
            snrs=sorted(set(snrs+missing))
        requested_looks=sorted(set(int(x) for x in a.looks.split(',')))
        if not requested_looks or any(n<40000 or n%40000 for n in requested_looks):p.error('Looks require complete40000-frame blocks')
        looks=[n for n in requested_looks if n<=a.max_frames]
        if not looks:looks=[a.max_frames]
        comparisons=2 if a.primary_only else 3
        alpha=a.family_alpha/(len(finalists)*comparisons*len(looks));tail_alpha=a.family_alpha/(len(finalists)*comparisons) if a.paired_exe else alpha
        if profile:alpha,tail_alpha=alpha_allocation(a.family_alpha,len(finalists),len(looks),len(tail_snrs),curves=1 if a.primary_only else 2)
        atomic_json(a.out/'validation_design.json',dict(snrs=snrs,spacing_db=.05,tail_snr=tail_snr,planned_looks=looks,
                  min_FE=a.min_fe,batch_frames=5000,seed_families=8,family_alpha=a.family_alpha,alpha_per_comparison_per_look=alpha,
                  paired_tail_alpha_anytime=tail_alpha if a.paired_exe else None,max_bracket_width=a.max_bracket_width,
                  early_stop='Only predeclared frozen candidates may stop for clear inferiority or full success; no replacements',
                  interpolation_note='Confidence intervals cover sampling under the stated log interpolation; grid/model bias is not included'))
        if a.primary_only:
            design=json.loads((a.out/'validation_design.json').read_text(encoding='utf-8'));design.update(primary_only=True,quantizations_run=['10/8'],review_quantization_status='not_requested')
            atomic_json(a.out/'validation_design.json',design)
        if profile:
            design=json.loads((a.out/'validation_design.json').read_text(encoding='utf-8'));design.update(tail_snrs=tail_snrs,mandatory_events=['FER','UFE'],tail_protocol=profile,alpha_split=('Half to one requested BER comparison across planned looks; half to all anytime event/SNR sequences' if a.primary_only else 'Half to two BER comparisons across planned looks; half to all anytime event/SNR sequences'))
            atomic_json(a.out/'validation_design.json',design)
        previous=0;seconds_per_frame=None
        for look,total in enumerate(looks,1):
            active=[x for x in finalists if states[x.sha256]=='active']
            if not active:break
            before=time.monotonic()
            curve_active=[x for x in active if not analyses.get(x.sha256,{}).get('curves_fixed',False)]
            weight=((1 if a.primary_only else 2)*len(snrs)*(len(curve_active)+1) if curve_active else 0)+len(tail_snrs)*(len(active)+1)
            if seconds_per_frame is not None and not (profile and profile.get('search_policy',{}).get('finish_planned_looks_until_deadline')) and deadline-before<seconds_per_frame*(total-previous)*weight*1.15+180:
                progress('budget_limited_before_next_look',requested_frames=total);break
            group=[baseline]+active;batches=total//(8*5000)
            curve_group=[baseline]+curve_active
            frames_before=ev.frames_executed
            if curve_active:
                primary=ev.measure(curve_group,snrs,'validation_'+namespace,5000,range(8),batches,'10/8',
                           progress=lambda n,k:progress('validation_10_8',look=look,completed_jobs=n,total_jobs=k))
                review={} if a.primary_only else ev.measure(curve_group,snrs,'validation_'+namespace,5000,range(8),batches,'9/7',
                           progress=lambda n,k:progress('validation_9_7',look=look,completed_jobs=n,total_jobs=k))
            else:primary,review={},{}
            selective_tails=profile and profile.get('search_policy',{}).get('stop_confirmed_tail_points')
            if selective_tails:
                for snr,pending in pending_tail_groups(active,analyses,tail_snrs):
                    if pending:ev.measure([baseline]+pending,[snr],'tail_'+namespace,5000,range(8),batches,'10/8',
                        progress=lambda n,k:progress('tail_validation',look=look,completed_jobs=n,total_jobs=k))
            else:
                tails=ev.measure(group,tail_snrs,'tail_'+namespace,5000,range(8),batches,'10/8',
                           progress=lambda n,k:progress('tail_validation',look=look,completed_jobs=n,total_jobs=k))
            for item in active:
                seed=int(item.sha256[:8],16)^20261029
                if item in curve_active:
                    p=analyze(primary[baseline.sha256],primary[item.sha256],a.min_fe,a.bootstrap,seed,alpha,a.max_bracket_width)
                    q=dict(status='not_requested',gain_db=None,gain_adjusted_ci_db=[None,None]) if a.primary_only else analyze(review[baseline.sha256],review[item.sha256],a.min_fe,a.bootstrap,seed+1,alpha,a.max_bracket_width)
                else:p,q=analyses[item.sha256]['10/8'],analyses[item.sha256]['9/7']
                t=review_tail(*matched_tail_prefix(ev,item,tail_snrs,'tail_'+namespace)) if selective_tails else review_tail(tails[baseline.sha256],tails[item.sha256])
                if not a.paired_exe:t['FER_ratio_lower']=t['candidate_FER_interval'][0]/t['baseline_FER_interval'][1] if t['baseline_FER_interval'][1]>0 else None
                qlo=q.get('gain_adjusted_ci_db',[None,None])[0]
                fixed=p['status']=='gain_confirmed' and (a.primary_only or (qlo is not None and qlo>=-.05))
                analyses[item.sha256]={'10/8':p,'9/7':q,'tail':t,'curves_fixed':fixed,'selection_roles':frozen['roles'][item.sha256]}
                pl,pu=p.get('gain_adjusted_ci_db',[None,None]);ql,qu=q.get('gain_adjusted_ci_db',[None,None])
                if t.get('degradation_confirmed',False) or (t['FER_ratio_lower'] is not None and t['FER_ratio_lower']>fer_margin):states[item.sha256]='tail_degradation_confirmed'
                elif not a.primary_only and qu is not None and qu<-.05:states[item.sha256]='review_degradation_confirmed'
                elif pu is not None and pu<=0:states[item.sha256]='primary_gain_not_positive'
                elif p['status']=='gain_confirmed' and (a.primary_only or (ql is not None and ql>=-.05)) and t['status']=='noninferiority_confirmed':states[item.sha256]='validated_10_8_only' if a.primary_only else 'validated_under_contract'
            atomic_json(a.out/f'validation_look_{look}.json',dict(analyses=analyses,states=states))
            rows=publish();progress('validation_analysis',look=look,results=rows)
            seconds_per_frame=(time.monotonic()-before)/max(1,ev.frames_executed-frames_before);previous=total
        # An anytime-valid tail sequence can use remaining budget without spending
        # more frames on already-conclusive BER curves or adding new finalists.
        if a.paired_exe:
            target=max(previous,1000000)
            while target<a.max_tail_frames and deadline-time.monotonic()>90:
                eligible=[x for x in finalists if states[x.sha256]=='active' and analyses.get(x.sha256,{}).get('curves_fixed',False)]
                if not eligible:break
                target=min(a.max_tail_frames,target*2)
                if selective_tails:
                    for snr,pending in pending_tail_groups(eligible,analyses,tail_snrs):
                        if pending:ev.measure([baseline]+pending,[snr],'tail_'+namespace,5000,range(8),target//40000,'10/8',
                            progress=lambda n,k:progress('tail_only_extension',requested_frames=target,completed_jobs=n,total_jobs=k))
                else:
                    tails=ev.measure([baseline]+eligible,tail_snrs,'tail_'+namespace,5000,range(8),target//40000,'10/8',
                          progress=lambda n,k:progress('tail_only_extension',requested_frames=target,completed_jobs=n,total_jobs=k))
                for item in eligible:
                    t=review_tail(*matched_tail_prefix(ev,item,tail_snrs,'tail_'+namespace)) if selective_tails else review_tail(tails[baseline.sha256],tails[item.sha256]);analyses[item.sha256]['tail']=t
                    if t.get('degradation_confirmed',False) or t['FER_ratio_lower']>fer_margin:states[item.sha256]='tail_degradation_confirmed'
                    elif t['status']=='noninferiority_confirmed':states[item.sha256]='validated_10_8_only' if a.primary_only else 'validated_under_contract'
                publish();progress('tail_extension_analysis',requested_frames=target)
        info['status']='completed'
    except TimeoutError:
        info['status']='budget_exhausted'
        if a.paired_exe:
            for item in finalists:
                if not analyses.get(item.sha256,{}).get('curves_fixed',False):continue
                b=[];c=[]
                for snr in tail_snrs:
                    x,y=ev.tail_prefix(item,snr,'tail_'+namespace);b+=x;c+=y
                old=analyses[item.sha256].get('tail',{}).get('candidate_frames',0)
                if c and (profile or sum(x['point']['frames'] for x in c)>old):
                    t=review_tail(b,c);analyses[item.sha256]['tail']=t
                    if t.get('degradation_confirmed',False):states[item.sha256]='tail_degradation_confirmed'
                    elif t['status']=='noninferiority_confirmed':states[item.sha256]='validated_10_8_only' if a.primary_only else 'validated_under_contract'
    except Exception as error:
        info.update(status='failed',error=str(error));raise
    finally:
        info.update(finished_at=datetime.now(end.tzinfo).isoformat(timespec='seconds'),elapsed_seconds=time.monotonic()-start,
                    baseline_unchanged=delivery.digest(path)==source_matrix_sha256,candidate_states=states)
        publish();atomic_json(a.out/'run_manifest.json',info);progress(info['status'])


if __name__=='__main__':main()
