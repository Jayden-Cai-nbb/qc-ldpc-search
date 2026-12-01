"""Time-budgeted concrete-QC search followed by independent dual-quant validation."""
from __future__ import annotations
import argparse,csv,hashlib,json,random,sys,time,traceback
from collections import Counter,defaultdict
from datetime import datetime,timezone,timedelta
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family import delivery
from ldpc_family.matrix_search import candidate,mutate,de_shift,save
from ldpc_family.search_evaluation import Evaluator,aggregate,screen_score,crossing,atomic_json
from ldpc_family.search_validation import analyze,tail_review,export
from ldpc_family.search_precision import refine_target
from ldpc_family.extension_search import protected_population,precision_elites
from ldpc_family.search_resume import load_refined_rows,retain_precision_parents


def local_time():return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec='seconds')


def pilot_csv(path,baseline):
    manifest=json.loads((path.parent/'manifest.json').read_text(encoding='utf-8'))
    if manifest['matrix_sha256']!=baseline.sha256:raise ValueError('Pilot used a different baseline')
    rows=[]
    with path.open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f):
            if row['quant']!='10/8':continue
            rows.append({key:float(row[key]) if key in ('ber','fer','ebn0_db') else int(row[key])
                         for key in ('ber','fer','ebn0_db','frame_errors','frames','information_bits','bit_errors')})
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',type=int,choices=range(11),default=7)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--hours',type=float,default=4)
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--seed',type=int,default=20261029)
    p.add_argument('--proposal-seed',type=int,help='Independent proposal RNG; measurement master remains --seed')
    p.add_argument('--generation-offset',type=int,default=0,help='Continuation label; exact prior RNG/population state was not checkpointed')
    p.add_argument('--pilot-csv',type=Path)
    p.add_argument('--population',type=int,default=28)
    p.add_argument('--offspring',type=int,default=40)
    p.add_argument('--initial',type=int,default=96)
    p.add_argument('--search-fraction',type=float,default=.65)
    p.add_argument('--candidate-cap',type=int,default=50000)
    p.add_argument('--screen-frames',type=int,default=5000)
    p.add_argument('--refine-frames',type=int,default=50000)
    p.add_argument('--refine-every',type=int,default=5)
    p.add_argument('--refine-per-stratum',type=int,default=2)
    p.add_argument('--target-refine-frames',type=int,default=50000)
    p.add_argument('--target-refine-families',type=int,default=8)
    p.add_argument('--target-refine-max-families',type=int,default=16)
    p.add_argument('--local-refine-grid',action='store_true')
    p.add_argument('--validation-max-frames',type=int,default=16000000)
    p.add_argument('--validation-min-fe',type=int,default=200)
    p.add_argument('--seed-families',type=int,default=8)
    p.add_argument('--bootstrap',type=int,default=100000)
    p.add_argument('--reuse-run',type=Path,action='append',default=[])
    p.add_argument('--seed-dir',type=Path)
    p.add_argument('--target-screen',action='store_true')
    p.add_argument('--training-only',action='store_true')
    p.add_argument('--stop-at',help='Absolute ISO training deadline, within the registered overall budget')
    p.add_argument('--edge-band',help='Explicit finite-length experiment band low,high')
    p.add_argument('--reuse-refined',action='store_true',help='Restore compatible completed training precision statistics')
    p.add_argument('--persistent-elites',action='store_true',help='Keep precisely ranked parents between refinement generations')
    p.add_argument('--worker-plan',type=Path,help='Optional shared dynamic worker allocation')
    p.add_argument('--repair-orbits',type=Path,help='Observed error motifs used only to target proposals')
    p.add_argument('--selection-profile',type=Path,help='Opt-in mode8/10 parent/refinement coverage and measured risk feedback')
    p.add_argument('--tail-paired-exe',type=Path)
    p.add_argument('--ufe-margin',type=float)
    args=p.parse_args()
    if args.hours<=0 or not .1<args.search_fraction<.9 or min(args.workers,args.population,args.offspring)<1:p.error('Invalid budget')
    if min(args.refine_every,args.refine_per_stratum,args.refine_frames,args.target_refine_frames,args.target_refine_families)<1 or args.target_refine_max_families<args.target_refine_families:p.error('Invalid staged refinement parameters')
    args.out=args.out.resolve();args.out.mkdir(parents=True,exist_ok=True)
    if (args.out/'run_manifest.json').exists():p.error('Use a fresh experiment directory; existing measurements can be copied explicitly')
    start=time.monotonic();deadline=start+args.hours*3600;search_end=start+args.hours*3600*args.search_fraction
    if args.stop_at:
        stop=datetime.fromisoformat(args.stop_at);seconds=(stop-datetime.now(stop.tzinfo)).total_seconds()
        if seconds<=0:p.error('Training deadline already elapsed')
        deadline=start+seconds;search_end=deadline
    bands=list(csv.DictReader((ROOT/'references/research_20261028/edge_budget_proposals.csv').open(encoding='utf-8-sig')))
    bandrow=next(x for x in bands if int(x['mode'])==args.mode);band=(int(bandrow['proposed_total_low']),int(bandrow['proposed_total_high']))
    if args.edge_band:band=tuple(map(int,args.edge_band.split(',')))
    spec,path=delivery.baseline(args.mode)
    source_matrix_sha256=delivery.digest(path)
    baseline=candidate(delivery.read_matrix(path,spec['z'],spec['rows']),args.mode,'baseline','delivery',band)
    if baseline is None:raise ValueError('Baseline matrix violates the experiment constraints')
    policy=None;selection_profile=None;risk_gate=None
    if args.selection_profile:
        from ldpc_family.tail_protocol import load_profile
        from ldpc_family.k256_policy import K256Policy,TrainingRiskGate
        if not args.tail_paired_exe:p.error('Measured risk feedback requires --tail-paired-exe')
        selection_profile=load_profile(args.selection_profile,args.mode,args.ufe_margin)
        if not selection_profile.get('search_policy'):p.error('Selection profile needs an explicit search_policy')
        policy=K256Policy(baseline,selection_profile)
    orbit_repair=None
    if args.repair_orbits:
        from ldpc_family.error_orbits import OrbitRepair
        orbit_repair=OrbitRepair(args.repair_orbits,args.mode)
    sources=['scripts/search_matrix_gain.py','ldpc_family/matrix_search.py','ldpc_family/search_evaluation.py','ldpc_family/search_validation.py','ldpc_family/search_precision.py',
             'ldpc_family/delivery.py','ldpc_family/io_utils.py','ldpc_family/extension_search.py','ldpc_family/search_resume.py','baseline/config.json','matrices/index.json',
             'references/research_20261028/edge_budget_proposals.csv']
    if args.worker_plan:sources+=['ldpc_family/dynamic_workers.py']
    if args.repair_orbits:sources+=['ldpc_family/error_orbits.py']
    if policy:sources+=['ldpc_family/k256_policy.py','ldpc_family/tail_protocol.py','ldpc_family/dynamic_workers.py','ldpc_family/paired_evaluation.py','ldpc_family/paired_tail.py']
    for relative in sources:
        snapshot=args.out/'source_snapshot'/relative;snapshot.parent.mkdir(parents=True,exist_ok=True)
        snapshot.write_bytes((ROOT/relative).read_bytes())
    info=dict(status='running',started_at=local_time(),mode=args.mode,hours=args.hours,workers=args.workers,
              effective_training_seconds=deadline-start,absolute_training_cutoff=args.stop_at,
              source_sha256={x:delivery.digest(ROOT/x) for x in sources},baseline=baseline.record(),contract=delivery.CONFIG,
              executable_sha256=delivery.digest(delivery.EXE),edge_band=band,python_version=sys.version,
              baseline_source_sha256=source_matrix_sha256,baseline_evaluated_sha256=baseline.sha256,
              matrix_identity_note='Delivered bytes stay frozen; evaluated headerless matrices use canonical LF without numeric changes',
              algorithm_version='calibrated_protected_v4' if args.persistent_elites else 'calibrated_protected_v3' if args.target_screen else 'target_precision_v2',
              arguments={k:str(v) if isinstance(v,Path) else [str(p) for p in v] if k=='reuse_run' else v for k,v in vars(args).items()},
              distinction='Exploratory scores are not measured coding gains; finalists are frozen before validation')
    atomic_json(args.out/'run_manifest.json',info)
    if args.repair_orbits:
        (args.out/'source_snapshot/error_orbits.json').write_bytes(args.repair_orbits.read_bytes());info['error_orbits_sha256']=delivery.digest(args.repair_orbits)
        info['algorithm_version']='targeted_error_orbit_repair_v5';atomic_json(args.out/'run_manifest.json',info)
    if policy:
        (args.out/'source_snapshot/selection_profile.json').write_bytes(args.selection_profile.read_bytes())
        info.update(algorithm_version='measured_risk_coverage_v'+str(selection_profile['search_policy']['version']),selection_profile=selection_profile,
                    selection_profile_sha256=delivery.digest(args.selection_profile),tail_frontend_sha256=delivery.digest(args.tail_paired_exe))
        if selection_profile['search_policy'].get('development_exclusions'):
            catalog=ROOT/selection_profile['search_policy']['development_exclusions']
            (args.out/'source_snapshot/development_exclusions.json').write_bytes(catalog.read_bytes())
            info.update(development_exclusions_sha256=delivery.digest(catalog),development_exclusion_count=policy.development_exclusion_count)
        atomic_json(args.out/'run_manifest.json',info)
    reuse_measurements=args.reuse_run+([args.pilot_csv.parent] if args.pilot_csv else [])
    if args.worker_plan:
        from ldpc_family.dynamic_workers import ScheduledEvaluator
        ev=ScheduledEvaluator(args.out,args.seed,args.workers,deadline,reuse_measurements,worker_plan=args.worker_plan)
    else:ev=Evaluator(args.out,args.seed,args.workers,deadline,reuse_measurements)
    rng=random.Random(args.seed if args.proposal_seed is None else args.proposal_seed)
    holdout_namespace=hashlib.sha256((str(args.out)+info['started_at']).encode()).hexdigest()[:12]
    registry={};by_canon={};by_support=defaultdict(list);branches=Counter();generation=args.generation_offset;refined={};analyses={};finalists=[]
    def register(item):
        if item is None or item.canonical_sha256 in by_canon:return False
        if policy:policy.note(item)
        save(item,args.out/'matrices');registry[item.sha256]=item;by_canon[item.canonical_sha256]=item;by_support[item.support_key].append(item)
        branches[item.branch]+=1
        with (args.out/'candidates.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(item.record())+'\n')
        return True
    def progress(phase,extra=None):
        value=dict(phase=phase,at=local_time(),elapsed_seconds=time.monotonic()-start,generation=generation,
                   unique_candidates=len(registry),branches=dict(branches),simulated_frames=ev.frames_executed,
                   simulation_jobs=ev.jobs_executed,normalized_edge_updates=ev.edge_updates,
                   search_remaining_seconds=max(0,search_end-time.monotonic()),total_remaining_seconds=max(0,deadline-time.monotonic()))
        if extra:value.update(extra)
        atomic_json(args.out/'progress.json',value)
        print(json.dumps(value,ensure_ascii=False),flush=True)
    register(baseline)
    if args.seed_dir:
        for metadata in sorted(args.seed_dir.glob('*.json')):
            row=json.loads(metadata.read_text(encoding='utf-8'))
            if row['mode']!=args.mode:raise ValueError('Seed mode does not match the destination')
            item=candidate(delivery.read_matrix(metadata.with_suffix('.txt'),spec['z'],spec['rows']),args.mode,row['branch'],row['parent'],band)
            if item is None or item.sha256!=row['sha256']:raise ValueError('Seed identity/constraints mismatch')
            register(item)
    restored=[]
    for old_root in args.reuse_run:
        old_manifest=json.loads((old_root/'run_manifest.json').read_text(encoding='utf-8'))
        if old_manifest['baseline']['sha256']!=baseline.sha256 or old_manifest['executable_sha256']!=info['executable_sha256']:
            raise ValueError('Cannot reuse a different baseline or decoder')
        if not (old_root/'refine_ranking.json').exists():continue
        ranking=json.loads((old_root/'refine_ranking.json').read_text(encoding='utf-8'))
        for row in ranking[:60]:
            matrix=old_root/'matrices'/(row['candidate']+'.txt')
            item=candidate(delivery.read_matrix(matrix,spec['z'],spec['rows']),args.mode,row['branch'],row['parent'],band)
            if item and item.sha256==row['sha256']:register(item)
        if args.reuse_refined:
            measurement_sources={name:info['source_sha256'][name] for name in ['ldpc_family/matrix_search.py','ldpc_family/search_evaluation.py','ldpc_family/delivery.py','baseline/config.json']}
            rows=load_refined_rows(old_root,baseline.sha256,info['executable_sha256'],delivery.CONFIG,measurement_sources,spec['k'])
            for row in rows:
                item=candidate(delivery.read_matrix(old_root/'matrices'/(row['candidate']+'.txt'),spec['z'],spec['rows']),args.mode,row['branch'],row['parent'],band)
                if item is None or item.sha256!=row['sha256']:raise ValueError('Restored precision candidate identity differs')
                register(item)
                if item.sha256 not in registry or item.sha256 in refined:continue
                refined[item.sha256]=dict(item=registry[item.sha256],score=row['score'],points=row['points'],score_kind=row['score_kind'],ranking_status=row['ranking_status'])
                restored.append(dict(sha256=item.sha256,source=row['training_reused_from']))
    atomic_json(args.out/'warm_start.json',dict(restored_refined=len(restored),candidates=restored,policy='Training archives only; exact baseline/decoder/measurement sources/counters/score verified. First compatible archive wins; formal validation is never imported.'))
    # Reuse the recorded small operator cohort as training data/parents only.
    for metadata in sorted((args.out/'matrices').glob('*.json')):
        row=json.loads(metadata.read_text(encoding='utf-8'))
        if row['mode']!=args.mode:continue
        matrix=metadata.with_suffix('.txt')
        item=candidate(delivery.read_matrix(matrix,spec['z'],spec['rows']),args.mode,row['branch'],row['parent'],band)
        if item and item.sha256==row['sha256']:register(item)
    kinds=['shift','h1_move','h1_swap','h2_move','coupled','add','delete']
    def propose(parent):
        if orbit_repair:
            repaired=orbit_repair.propose(parent,rng,band)
            if repaired is not None:return repaired
        roll=rng.random()
        if roll<.3:
            donors=by_support[parent.support_key]
            if policy:donors=[x for x in donors if not policy.blocked(x.sha256)]
            item=de_shift(parent,donors,rng,band)
            if item:return item
        kind=rng.choices(kinds,weights=[20,16,12,20,16,8,8])[0]
        return mutate(parent,rng,band,kind)
    while len(registry)<args.initial:
        if time.monotonic()>search_end:break
        register(mutate(baseline,rng,band,rng.choice(kinds)))
    if args.pilot_csv:
        pilot=pilot_csv(args.pilot_csv.resolve(),baseline)
    else:
        from ldpc_family.mode_settings import DEFAULT_SNR_CENTERS
        hint=DEFAULT_SNR_CENTERS[args.mode]
        snrs=[round(hint+i*.25,2) for i in range(-3,5)]
        pilot=aggregate(ev.measure([baseline],snrs,'pilot',20000)[baseline.sha256])
    pcross=crossing(pilot)
    if pcross is None:raise ValueError('Pilot does not bracket BER=1e-5; localize baseline before launching search')
    center=round(pcross['ebn0_db']*10)/10
    screen_snrs=[round(center-.9,2),round(center-.5,2)]
    if args.target_screen:
        if not args.pilot_csv:raise ValueError('Target-calibrated screening requires an explicit baseline pilot')
        screen_snrs=json.loads((args.pilot_csv.parent/'manifest.json').read_text(encoding='utf-8'))['screen_snrs']
    refine_snrs=[round(center+x,2) for x in [-.6,-.4,-.2,0,.2]]
    if args.local_refine_grid:refine_snrs=[round(center+x,2) for x in [-.15,0,.15]]
    atomic_json(args.out/'training_design.json',dict(pilot=pilot,pilot_crossing=pcross,screen_snrs=screen_snrs,refine_snrs=refine_snrs,
                seed_policy='four rotating screen families; two coarse-refine and8..16 target-refine families; validation is separate',
                screen_policy=('baseline-calibrated '+str(json.loads((args.pilot_csv.parent/'manifest.json').read_text(encoding='utf-8')).get('screen_target_metric','BER'))+' targets '+str(json.loads((args.pilot_csv.parent/'manifest.json').read_text(encoding='utf-8')).get('screen_targets',[1e-4,3e-5]))) if args.target_screen else 'legacy fixed offsets',
                refinement=dict(every=args.refine_every,per_stratum=args.refine_per_stratum,frames_per_family=args.target_refine_frames,initial_families=args.target_refine_families,max_families=args.target_refine_max_families)))
    population=list(registry.values());last_progress=0;last_best=None
    if args.persistent_elites:population=retain_precision_parents(population,refined,baseline,args.population)
    if policy:
        population=policy.population(list(registry.values()),refined,args.population)
        from ldpc_family.tail_protocol import tail_grid
        risk_gate=TrainingRiskGate(args.out/'training_tail_gate',baseline,selection_profile,args.seed,args.tail_paired_exe,args.workers,
            deadline,deadline-start,tail_grid(selection_profile,pcross['ebn0_db'])[0],policy,args.worker_plan)
    def publish_refined():
        ranked=sorted(refined.values(),key=lambda x:x['score'])
        records=[dict(x['item'].record(),score=x['score'],score_kind=x['score_kind'],ranking_status=x['ranking_status'],points=x['points'],
                    exploratory_crossing=crossing(x['points'],min_fe=5)) for x in ranked]
        if policy:records=[policy.annotate(row,x['item']) for row,x in zip(records,ranked)]
        atomic_json(args.out/'refine_ranking.json',records[:60]);atomic_json(args.out/'refine_archive.json',records)
        return ranked
    if restored:publish_refined()
    def refine(items):
        data=ev.measure(items,refine_snrs,'refine',args.refine_frames,families=(0,1),
                        progress=lambda n,total:progress('refine',dict(completed_jobs=n,total_jobs=total)))
        for item in items:
            records=data[item.sha256]
            precise=refine_target(ev,item,aggregate(records),
                       progress=lambda n,total:progress('target_refine',dict(candidate=item.name,completed_jobs=n,total_jobs=total)),
                       max_families=args.target_refine_max_families,frames_per_family=args.target_refine_frames,initial_families=args.target_refine_families)
            refined[item.sha256]=dict(item=item,score=precise['score'],points=precise['points'],
                                     score_kind=precise['score_kind'],ranking_status=precise['ranking_status'])
        return publish_refined()
    try:
        while time.monotonic()<search_end and len(registry)<args.candidate_cap:
            generation+=1;children=[];attempts=0
            parents=population[:args.population]
            while len(children)<args.offspring and attempts<args.offspring*100 and time.monotonic()<search_end:
                attempts+=1
                parent=rng.choice(parents)
                item=propose(parent)
                if register(item):children.append(item)
            items=list({x.sha256:x for x in [baseline]+population+children}.values())
            data=ev.measure(items,screen_snrs,'screen',args.screen_frames,families=(generation%4,),
                            progress=lambda n,total:progress('screen',dict(completed_jobs=n,total_jobs=total)))
            ranked=sorted(items,key=lambda x:screen_score(data[x.sha256]))
            selected=[baseline]
            for condition,limit in [(lambda x:x.edges==baseline.edges,10),(lambda x:x.edges<baseline.edges,7),(lambda x:x.edges>baseline.edges,7)]:
                selected.extend(x for x in [y for y in ranked if condition(y) and y.sha256!=baseline.sha256][:limit])
            selected=list({x.sha256:x for x in selected}.values())
            selected.extend(x for x in ranked if x not in selected)
            population=selected[:args.population]
            if args.target_screen:population=protected_population(ranked,baseline,args.population)
            if args.persistent_elites:population=retain_precision_parents(ranked,refined,baseline,args.population)
            if policy:population=policy.population(ranked,refined,args.population)
            if generation==args.generation_offset+1 or generation%args.refine_every==0:
                todo=[]
                if baseline.sha256 not in refined:todo.append(baseline)
                for condition in [lambda x:x.edges==baseline.edges,lambda x:x.edges!=baseline.edges]:
                    group=[x for x in ranked if condition(x) and x.sha256 not in refined]
                    todo.extend(group[:args.refine_per_stratum])
                if args.target_screen:
                    for same in [True,False]:
                        guarded=[x for x in ranked if (x.edges==baseline.edges)==same and x.distance_upper>=baseline.distance_upper and x.sha256 not in refined]
                        todo.extend(guarded[:1])
                if policy:todo.extend(policy.refinement_additions(ranked,refined))
                if policy:todo=[x for x in todo if not policy.blocked(x.sha256)]
                if todo:
                    rr=refine(list({x.sha256:x for x in todo}.values()))
                    elites=precision_elites(rr,baseline) if args.target_screen else [x['item'] for x in rr[:6]]
                    population=list({x.sha256:x for x in [baseline]+elites+population}.values())[:args.population]
                    if policy:
                        rows=[policy.annotate(dict(x['item'].record(),score=x['score']),x['item']) for x in rr if x['item'].sha256!=baseline.sha256]
                        risk_gate.refresh(rows,lambda row:registry[row['sha256']])
                        population=policy.population(ranked,refined,args.population)
                        publish_refined()
                    best=rr[0]
                    if best['item'].sha256!=last_best:
                        last_best=best['item'].sha256
                        progress('new_training_best',dict(best=best['item'].record(),score=best['score'],points=best['points'],
                                 exploratory_crossing=crossing(best['points'],min_fe=5)))
            if time.monotonic()-last_progress>45:
                progress('search');last_progress=time.monotonic()
            if not children:
                # Start another local voltage neighbourhood; no new scoring algorithm.
                population=[baseline]+rng.sample(list(registry.values()),min(args.population-1,len(registry)))
                if args.persistent_elites:population=retain_precision_parents(population,refined,baseline,args.population)
                if policy:population=policy.population(population,refined,args.population)

        if args.training_only:
            info['status']='training_complete';return
        if len(refined)<2:refine(population[:6])
        rr=sorted((x for x in refined.values() if x['item'].sha256!=baseline.sha256),key=lambda x:x['score'])
        for same in (True,False):
            choices=[x for x in rr if (x['item'].edges==baseline.edges)==same]
            if choices:finalists.append(choices[0]['item'])
        if not finalists:raise RuntimeError('No candidate reached refinement')
        atomic_json(args.out/'frozen_finalists.json',dict(at=local_time(),finalists=[x.record() for x in finalists],
                    selection='lowest target Eb/N0 with frame-uncertainty penalty separately at baseline E and different E; validation has not been inspected',
                    source_sha256=info['source_sha256']))
        progress('finalists_frozen',dict(finalists=[x.record() for x in finalists]))
        all_items=[baseline]+finalists
        centers=[pcross['ebn0_db']]
        for item in finalists:
            estimate=crossing(refined[item.sha256]['points'],min_fe=3)
            centers.append(estimate['ebn0_db'] if estimate else min(refine_snrs)-.1)
        snrs=sorted({round(round(c*10)/10+delta,2) for c in centers for delta in [-.1,0,.1]})
        for _ in range(8):
            locate=ev.measure(all_items,snrs,'locate_final_'+holdout_namespace,100000)
            missing=[]
            for item in all_items:
                points=aggregate(locate[item.sha256]);root=crossing(points,min_fe=3)
                if root is None:
                    if min(p['ber'] for p in points)>1e-5:missing.append(round(max(snrs)+.2,2))
                    elif max(p['ber'] for p in points)<1e-5:missing.append(round(min(snrs)-.2,2))
            if not missing:break
            snrs=sorted(set(snrs+missing))
        tail_snr=round(pcross['ebn0_db']+.3,1)
        atomic_json(args.out/'validation_design.json',dict(snrs=snrs,tail_snr=tail_snr,batch_frames=5000,
                    seed_families=args.seed_families,min_error_frames=args.validation_min_fe,
                    independent_stage='validation_'+holdout_namespace,planned_looks=[1000000,4000000,16000000],
                    alpha_per_comparison_per_look=.05/(len(finalists)*3*3),
                    statement='locate_final is pilot-only; no finalist identity is changed after frozen_finalists'))
        max_frames=args.validation_max_frames;looks=[n for n in [1000000,4000000,16000000] if n<=max_frames]
        if not looks:looks=[max_frames]
        batch_frames=min(5000,max(1,max_frames//args.seed_families))
        previous=0;seconds_per_frame=None
        alpha=.05/(len(finalists)*3*3)
        for look,total_frames in enumerate(looks,1):
            batches=max(1,total_frames//(args.seed_families*batch_frames))
            before=time.monotonic()
            if seconds_per_frame is not None:
                estimated=seconds_per_frame*(total_frames-previous)
                if deadline-before<estimated*1.15+120:
                    progress('validation_budget_limit',dict(next_total_frames=total_frames,estimated_seconds=estimated));break
            primary=ev.measure(all_items,snrs,'validation_'+holdout_namespace,batch_frames,range(args.seed_families),batches,'10/8',
                        progress=lambda n,total:progress('validation_10_8',dict(look=look,completed_jobs=n,total_jobs=total)))
            review=ev.measure(all_items,snrs,'validation_'+holdout_namespace,batch_frames,range(args.seed_families),batches,'9/7',
                        progress=lambda n,total:progress('validation_9_7',dict(look=look,completed_jobs=n,total_jobs=total)))
            tails=ev.measure(all_items,[tail_snr],'tail_validation_'+holdout_namespace,batch_frames,range(args.seed_families),batches,'10/8',
                        progress=lambda n,total:progress('tail_validation',dict(look=look,completed_jobs=n,total_jobs=total)))
            for item in finalists:
                seed=int(item.sha256[:8],16)^args.seed
                analyses[item.sha256]={
                    '10/8':analyze(primary[baseline.sha256],primary[item.sha256],args.validation_min_fe,args.bootstrap,seed,alpha),
                    '9/7':analyze(review[baseline.sha256],review[item.sha256],args.validation_min_fe,args.bootstrap,seed+1,alpha),
                    'tail':tail_review(tails[baseline.sha256],tails[item.sha256],alpha)}
            atomic_json(args.out/f'validation_look_{look}.json',analyses)
            info.update(status='validation_running',elapsed_seconds=time.monotonic()-start,unique_candidates=len(registry),branches=dict(branches))
            rows=export(args.out,baseline,finalists,analyses,info)
            progress('validation_analysis',dict(look=look,results=rows))
            if all(x['status']=='validated_under_contract' for x in rows):break
            seconds_per_frame=(time.monotonic()-before)/(total_frames-previous);previous=total_frames
        info['status']='completed'
    except TimeoutError:
        info['status']='training_complete_budget' if args.training_only else 'budget_exhausted';progress(info['status'])
    except Exception as error:
        info.update(status='failed',error=str(error),traceback=traceback.format_exc());raise
    finally:
        if refined:publish_refined()
        info.update(finished_at=local_time(),elapsed_seconds=time.monotonic()-start,unique_candidates=len(registry),
                    branches=dict(branches),simulated_frames=ev.frames_executed,simulation_jobs=ev.jobs_executed,
                    normalized_edge_updates=ev.edge_updates,baseline_matrix_unchanged=delivery.digest(path)==source_matrix_sha256)
        if risk_gate:info.update(training_tail_frames=risk_gate.ev.frames_executed,training_tail_seconds=risk_gate.spent,
            training_tail_vetoes=sum(v['degradation_confirmed'] and not v.get('development_exclusion',False) for v in policy.risks.values()),
            total_matrix_frames_including_training_tail=ev.frames_executed+risk_gate.ev.frames_executed)
        if finalists:export(args.out,baseline,finalists,analyses,info)
        atomic_json(args.out/'run_manifest.json',info);progress(info['status'])


if __name__=='__main__':main()
