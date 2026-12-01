"""Configured family selection coverage and training-risk feedback; no new decoder."""
from __future__ import annotations
import hashlib,json,math,time
from collections import Counter
from pathlib import Path
from .matrix_search import rotate
from .search_evaluation import atomic_json
from . import delivery


def restricted_spectrum(qc,z,max_weight):
    """Exact counts for information weights1/2, including QC stabilizers."""
    ic=len(qc[0])-len(qc);basis=[];rotations=[];one=Counter();two=Counter()
    for source in range(ic):
        blocks=[int(c==source) for c in range(ic)]
        for r,row in enumerate(qc):
            rhs=0
            for c,value in enumerate(blocks):
                if row[c]>=0:rhs^=rotate(value,-row[c],z)
            blocks.append(rotate(rhs,row[ic+r],z))
        word=sum(value<<(c*z) for c,value in enumerate(blocks));basis.append(word)
        rotations.append([sum(rotate(value,t,z)<<(c*z) for c,value in enumerate(blocks)) for t in range(z)])
        one[word.bit_count()]+=z
    for c,a in enumerate(basis):
        for d in range(c,ic):
            for t in (range(1,z//2+1) if c==d else range(z)):
                # The information support {0,z/2} has an orbit of size z/2.
                two[(a^rotations[d][t]).bit_count()]+=z//2 if c==d and 2*t==z else z
    assert sum(one.values())==ic*z and sum(two.values())==(ic*z)*(ic*z-1)//2
    return {str(w):dict(info_weight1=one[w],info_weight2=two[w],total=one[w]+two[w])
            for w in sorted(set(one)|set(two)) if w<=max_weight}


class K256Policy:
    def __init__(self,baseline,profile):
        if baseline.mode not in (0,1,2,3,4,5,6,8,10):raise ValueError('This policy needs an explicitly supported family mode')
        self.baseline=baseline;self.config=profile['search_policy'];self.cache={};self.risks={};self.repair_lineage=set()
        self.z=delivery.entries()[baseline.mode]['z']
        self.max_weight=baseline.distance_upper+4
        self.features(baseline)
        self.development_exclusion_count=0
        if self.config.get('development_exclusions'):
            path=delivery.ROOT/self.config['development_exclusions']
            if delivery.digest(path)!=self.config['development_exclusions_sha256']:raise ValueError('Development exclusions changed')
            data=json.loads(path.read_text(encoding='utf-8'))
            if data['schema_version']!=1 or data['mode']!=baseline.mode or data['baseline_sha256']!=baseline.sha256 or data['executable_sha256']!=delivery.digest(delivery.EXE) or data['contract_sha256']!=delivery.digest(delivery.ROOT/'baseline/config.json'):
                raise ValueError('Development exclusions have a different baseline or decoder')
            if baseline.sha256 in data['entries']:raise ValueError('Cannot exclude the frozen baseline')
            self.risks={sha:dict(degradation_confirmed=True,development_exclusion=True,evidence=events,
                scope='Past outcomes used for development exclusion only; never a new independent result') for sha,events in data['entries'].items()}
            self.development_exclusion_count=len(self.risks)

    def features(self,item):
        if item.sha256 not in self.cache:
            if item.mode!=self.baseline.mode:raise ValueError('Cannot mix matrix modes in one spectrum cache')
            spectrum=restricted_spectrum(item.qc,self.z,self.max_weight)
            self.cache[item.sha256]=dict(restricted_spectrum=spectrum,
                spectrum_key=[spectrum.get(str(w),{}).get('total',0) for w in range(1,self.max_weight+1)])
        return self.cache[item.sha256]

    def blocked(self,sha):
        return sha!=self.baseline.sha256 and self.risks.get(sha,{}).get('degradation_confirmed',False)

    def note(self,item):
        if item.branch=='error_orbit_repair' or item.parent in self.repair_lineage:self.repair_lineage.add(item.sha256)

    def is_repair(self,item):return item.branch=='error_orbit_repair' or item.sha256 in self.repair_lineage

    def spectrum_key(self,item):return tuple(self.features(item)['spectrum_key'])

    def annotate(self,row,item):
        return dict(row,**self.features(item),repair_lineage=self.is_repair(item) or row.get('repair_lineage',False),
                    training_risk=self.risks.get(item.sha256,row.get('training_risk',{})))

    def population(self,ranked,refined,limit):
        items=list({x.sha256:x for x in list(ranked)+[r['item'] for r in refined.values()]}.values())
        items=[x for x in items if not self.blocked(x.sha256)]
        ranks={x.sha256:i for i,x in enumerate(ranked)}
        order=lambda x:(refined.get(x.sha256,{}).get('score',100.),ranks.get(x.sha256,10**9),x.sha256)
        candidates=[x for x in items if x.sha256!=self.baseline.sha256]
        repair=sorted((x for x in candidates if self.is_repair(x)),key=order)[:2]
        spectrum=sorted(candidates,key=lambda x:(self.spectrum_key(x),order(x)))[:2]
        precision=sorted((r['item'] for r in refined.values() if not self.blocked(r['item'].sha256)),key=order)[:3]
        same=sorted((x for x in candidates if x.edges==self.baseline.edges),key=order)[:2]
        return list({x.sha256:x for x in [self.baseline]+repair+spectrum+precision+same+items}.values())[:limit]

    def refinement_additions(self,ranked,refined):
        pending=[x for x in ranked if x.sha256 not in refined and not self.blocked(x.sha256)]
        return list({x.sha256:x for x in [x for x in pending if self.is_repair(x)][:2]+
                     sorted(pending,key=lambda x:self.spectrum_key(x))[:1]}.values())


def diverse_cohort(rows,limit,baseline_edges):
    """Reserve roles before filling by distinct support; no weighted fitness."""
    rows=sorted((r for r in rows if not r.get('training_risk',{}).get('degradation_confirmed',False)),key=lambda r:(r['score'],r['sha256']))
    selected=[];used=set()
    def add(group,count):
        n=0
        for row in group:
            if len(selected)>=limit or n>=count:break
            if row['sha256'] not in used:selected.append(dict(row));used.add(row['sha256']);n+=1
    add(rows,1);add([r for r in rows if r['edges']==baseline_edges],1)
    add([r for r in rows if r.get('repair_lineage') or r['branch']=='error_orbit_repair'],2)
    add(sorted(rows,key=lambda r:(tuple(r['spectrum_key']),r['score'],r['sha256'])),2)
    supports={r['support_key'] for r in selected}
    for row in rows:
        if row['support_key'] not in supports:
            add([row],1);supports.add(row['support_key'])
    add(rows,limit)
    return selected


def validation_roles(rows,baseline_edges):
    eligible=sorted((r for r in rows if not r['multi_tail_training']['degradation_confirmed']),key=lambda r:(r['score'],r['sha256']))
    groups=[('primary_best',eligible),('same_edge_best',[r for r in eligible if r['edges']==baseline_edges]),
            ('repair_representative',[r for r in eligible if r.get('repair_lineage') or r['branch']=='error_orbit_repair']),
            ('restricted_spectrum_representative',sorted(eligible,key=lambda r:(tuple(r['spectrum_key']),r['score'],r['sha256'])))]
    result={}
    for role,group in groups:
        if group:result.setdefault(group[0]['sha256'],dict(group[0],selection_roles=[]))['selection_roles'].append(role)
    return list(result.values())


class TrainingRiskGate:
    """Capped single-SNR development data. Pending is never a safety certificate."""
    def __init__(self,out,baseline,profile,master,exe,workers,deadline,training_seconds,snr,policy,worker_plan=None):
        from .tail_protocol import TailPairedEvaluator
        self.out=Path(out);self.profile=profile;self.policy=policy;self.baseline=baseline;self.deadline=deadline;self.snr=snr
        self.config=profile['search_policy'];self.budget=training_seconds*self.config['training_tail_fraction'];self.spent=0.;self.members={};self.stages={};self.enrollments=0
        self.started=time.monotonic()
        self.stage='training_risk_'+hashlib.sha256((str(out)+str(time.time_ns())).encode()).hexdigest()[:12]
        self.ev=TailPairedEvaluator(self.out,master,baseline,exe,workers,deadline,worker_plan=worker_plan)
        self.alpha=self.config['training_tail_alpha']/(self.config['training_tail_candidates']*2)

    def _review(self,items):
        from .tail_protocol import multi_tail_review
        for item in items:
            b,c=self.ev.tail_prefix(item,self.snr,self.stages[item.sha256])
            value=multi_tail_review(b,c,[self.snr],self.alpha,self.profile['FER_margin'],self.profile['UFE_margin'])
            value['degradation_confirmed']|=self.policy.blocked(item.sha256)
            value.update(scope='Training-only, single-SNR risk feedback; not full-tail certification',snr=self.snr,stage=self.stages[item.sha256])
            self.policy.risks[item.sha256]=value

    def refresh(self,rows,materialize):
        remaining=min(self.budget-self.spent,self.deadline-time.monotonic())
        if self.config.get('training_tail_accrual'):
            credit=(time.monotonic()-self.started)*self.config['training_tail_fraction']+self.config.get('training_tail_initial_seconds',30)
            remaining=min(remaining,max(0,credit-self.spent))
        if remaining<=0:return
        selected=diverse_cohort(rows,self.config['training_tail_cohort'],self.baseline.edges)
        items=[];new=[]
        for row in selected:
            if self.policy.blocked(row['sha256']):continue
            if row['sha256'] not in self.members and len(self.members)>=self.config['training_tail_candidates']:continue
            item=materialize(row)
            if item.sha256 not in self.members:new.append(item)
            self.members[item.sha256]=item;items.append(item)
        if not items:return
        # New matrices may depend on earlier risk outcomes. Never reuse those
        # outcomes' channel stream for an adaptively generated enrolment.
        if new:
            self.enrollments+=1;stage=self.stage+'_enrol_'+str(self.enrollments)
            for item in new:self.stages[item.sha256]=stage
        groups={}
        for item in items:groups.setdefault(self.stages[item.sha256],[]).append(item)
        groups=sorted(groups.items(),key=lambda pair:sum(self.policy.risks.get(x.sha256,{}).get('candidate_frames',0) for x in pair[1]))
        started=time.monotonic();self.ev.deadline=min(self.deadline,started+remaining,started+self.config['training_tail_slice_seconds'])
        try:
            for stage,group in groups:
                for total in self.config['training_tail_looks']:
                    active=[x for x in group if not self.policy.blocked(x.sha256)]
                    if not active:break
                    self.ev.measure([self.baseline]+active,[self.snr],stage,5000,range(8),total//40000,'10/8')
                    self._review(active)
        except TimeoutError:
            self._review(items)
        finally:
            self.spent+=time.monotonic()-started;self.ev.deadline=self.deadline
            atomic_json(self.out/'risk_report.json',dict(stage=self.stage,baseline_sha256=self.baseline.sha256,
                alpha_per_event_anytime=self.alpha,max_candidates=self.config['training_tail_candidates'],
                wall_seconds=self.spent,wall_cap_seconds=self.budget,simulated_frames=self.ev.frames_executed,
                risks=self.policy.risks,enrollment_stages=self.stages,
                scope='Training feedback only. Each new enrollment has a fresh stream. Formal acceptance uses fresh streams at all mandatory SNRs.'))


def preselect_policy_frontier(rows,baseline,materialize,profile,snrs,master,exe,workers,deadline,out,worker_plan=None):
    """Predeclare multiple diverse cohorts; a vetoed cohort cannot end the pool."""
    from .tail_protocol import TailPairedEvaluator,multi_tail_review
    out=Path(out);config=profile['search_policy'];policy=K256Policy(baseline,profile);annotated=[]
    for row in rows:
        item=materialize(row);policy.note(item)
        annotated.append(policy.annotate(row,item))
    remaining=annotated[:];plan=[]
    for _ in range(config['selection_max_cohorts']):
        cohort=diverse_cohort(remaining,profile['selection_cohort'],baseline.edges)
        if not cohort:break
        plan.append(cohort);used={r['sha256'] for r in cohort};remaining=[r for r in remaining if r['sha256'] not in used]
    maximum=sum(map(len,plan));screen_snrs=[snrs[0]]
    seconds_left=max(0,deadline-time.monotonic())
    seconds=max(0,min(profile['selection_minutes']*60,seconds_left*profile['selection_budget_fraction'],
                      seconds_left-config['formal_reserve_seconds']))
    stage='selection_policy_'+hashlib.sha256((str(out)+str(time.time_ns())).encode()).hexdigest()[:12]
    directory=out/'selection_training';directory.mkdir(parents=True,exist_ok=True)
    atomic_json(directory/'cohort_plan.json',dict(stage=stage,cohorts=[[r['sha256'] for r in c] for c in plan],
        screen_snrs=screen_snrs,mandatory_formal_snrs=snrs,budget_seconds=seconds,formal_reserve_seconds=config['formal_reserve_seconds']))
    if not maximum:return [],dict(status='empty_training_frontier',cohort=[],waves=[])
    alpha=profile['selection_alpha']/(maximum*2);cut=time.monotonic()+seconds
    ev=TailPairedEvaluator(directory,master,baseline,exe,workers,cut,worker_plan=worker_plan)
    waves=[];seen=[];chosen=[]
    for index,cohort in enumerate(plan):
        if time.monotonic()>=cut:break
        wave_end=time.monotonic()+(cut-time.monotonic())/(len(plan)-index);ev.deadline=wave_end
        items={r['sha256']:materialize(r) for r in cohort};status='completed'
        def update():
            for row in cohort:
                b,c=ev.tail_prefix(items[row['sha256']],screen_snrs[0],stage)
                review=multi_tail_review(b,c,snrs,alpha,profile['FER_margin'],profile['UFE_margin'])
                review['degradation_confirmed']|=row.get('multi_tail_training',{}).get('degradation_confirmed',False)
                row['multi_tail_training']=review
        def progress(n,total):
            atomic_json(out/'progress.json',dict(phase='selection_policy_training',wave=index+1,
                completed_jobs=n,total_jobs=total,simulated_frames=ev.frames_executed,remaining_selection_seconds=max(0,cut-time.monotonic())))
        try:
            for total in profile['selection_looks']:
                active=[r for r in cohort if not r.get('multi_tail_training',{}).get('degradation_confirmed',False)]
                if not active:break
                ev.measure([baseline]+[items[r['sha256']] for r in active],screen_snrs,stage,5000,range(8),total//40000,'10/8',progress)
                update()
        except TimeoutError:status='wave_budget_exhausted'
        update();seen+=cohort;chosen=validation_roles(cohort,baseline.edges)
        if config.get('max_formal_finalists'):chosen=chosen[:config['max_formal_finalists']]
        waves.append(dict(wave=index+1,status=status,cohort=cohort,survivors=[r['sha256'] for r in chosen]))
        if chosen:break
    summary=dict(status='provisional_frontier_ready' if chosen else 'no_survivor_in_measured_cohorts',stage=stage,
        snrs=screen_snrs,mandatory_formal_snrs=snrs,alpha_per_event_anytime=alpha,predeclared_candidates=maximum,
        planned_cohorts=len(plan),measured_cohorts=len(waves),cohort=seen,waves=waves,simulated_frames=ev.frames_executed,
        scope='Single-SNR training veto with reserved coverage. Missing mandatory SNRs remain inconclusive; fresh formal data must pass every constraint.')
    atomic_json(directory/'selection_report.json',summary)
    return chosen,summary
