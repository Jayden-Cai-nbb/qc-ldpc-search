"""Fixed-deadline configured family controller for a Windows scheduled task."""
from __future__ import annotations
import argparse,ctypes,hashlib,json,os,subprocess,sys,time,traceback
from datetime import datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family.search_evaluation import atomic_json


def worker_allocation(active,capacity=8,weights=None):
    active=set(active)
    if weights is not None:
        weights={int(k):v for k,v in weights.items()}
        if not active<=set(weights) or len(active)>capacity or any(not isinstance(v,(int,float)) or v<=0 for v in weights.values()):raise ValueError('Invalid configured worker allocation')
        result={mode:0 for mode in weights}
        if not active:return result
        free=capacity-len(active);total=sum(weights[m] for m in active);shares={m:free*weights[m]/total for m in active}
        for mode in active:result[mode]=1+int(shares[mode])
        remainder=capacity-sum(result.values())
        for mode in sorted(active,key=lambda m:(shares[m]-int(shares[m]),weights[m],m),reverse=True)[:remainder]:result[mode]+=1
        return result
    if not active<=set([8,10]):raise ValueError('This experiment explicitly covers modes8/10')
    if active=={8,10}:return {8:3,10:5}
    return {mode:capacity if mode in active else 0 for mode in [8,10]}


def search_command(config,item,out,workers,worker_plan,now):
    end=datetime.fromisoformat(item['training_deadline'])
    seconds=(end-now).total_seconds()
    if seconds<=0:raise ValueError('Search allocation has expired')
    command=[sys.executable,'-u',str(ROOT/'scripts/search_matrix_gain.py'),'--mode',str(item['mode']),
        '--out',str(out),'--workers',str(workers),'--seed',str(config['master_seed']),
        '--hours',str(seconds/3600),'--stop-at',end.isoformat(),'--training-only','--target-screen',
        '--population',str(item['population']),'--offspring',str(item['offspring']),'--initial',str(item['initial']),
        '--screen-frames',str(item['screen_frames']),'--edge-band',','.join(map(str,item['edge_band'])),
        '--pilot-csv',item['pilot_csv'],'--seed-dir',item['seed_dir'],'--reuse-refined','--persistent-elites',
        '--worker-plan',str(worker_plan),'--selection-profile',item['profile'],'--tail-paired-exe',config['tail_exe'],
        '--ufe-margin',str(config['ufe_margin'])]
    for history in item.get('reuse_searches',[]):command+=['--reuse-run',history]
    if item.get('repair_orbits'):command+=['--repair-orbits',item['repair_orbits']]
    for key,flag in [('refine_every','--refine-every'),('refine_per_stratum','--refine-per-stratum'),
                     ('refine_frames','--refine-frames'),('target_refine_frames','--target-refine-frames'),
                     ('target_refine_families','--target-refine-families'),('target_refine_max_families','--target-refine-max-families')]:
        if key in item:command+=[flag,str(item[key])]
    for key,flag in [('proposal_seed','--proposal-seed'),('generation_offset','--generation-offset')]:
        if key in item:command+=[flag,str(item[key])]
    if item.get('local_refine_grid'):command+=['--local-refine-grid']
    return command


def validation_command(config,item,search,out,workers,worker_plan):
    command=[sys.executable,'-u',str(ROOT/'scripts/validate_search_frontier.py'),'--search-run',str(search),
        '--out',str(out),'--deadline',config['validation_deadline'],'--workers',str(workers),'--worker-plan',str(worker_plan),
        '--paired-exe',config['tail_exe'],'--tail-profile',item['profile'],'--ufe-margin',str(config['ufe_margin']),
        '--bootstrap',str(config.get('bootstrap',100000)),'--family-alpha',str(config['family_alpha_per_mode']),
        '--looks',config.get('validation_looks','1000000,4000000,8000000,16000000'),
        '--max-frames',str(config.get('validation_max_frames',16000000)),
        '--max-tail-frames',str(config.get('tail_max_frames',64000000))]
    command+=['--primary-only'] if config.get('primary_only') else ['--locate-both-quants']
    return command


def stop_child(child):
    if child.poll() is not None:return
    if os.name=='nt':
        subprocess.run(['taskkill','/PID',str(child.pid),'/T','/F'],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,creationflags=0x08000000)
    else:child.terminate()
    try:child.wait(timeout=10)
    except subprocess.TimeoutExpired:child.kill();child.wait(timeout=5)


def main():
    p=argparse.ArgumentParser();p.add_argument('--config',type=Path,required=True);a=p.parse_args()
    cfg=json.loads(a.config.read_text(encoding='utf-8'));out=Path(cfg['out']);end=datetime.fromisoformat(cfg['deadline'])
    now=lambda:datetime.now(end.tzinfo)
    if now()>=end:raise ValueError('Registered experiment budget expired; no clock reset is allowed')
    for name,value in cfg['source_sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=value:raise ValueError('Sealed dependency changed: '+name)
    if (out/'controller_manifest.json').exists():raise ValueError('Experiment already activated; inspect its existing state before any recovery')
    state=dict(status='running',pid=os.getpid(),parent_pid=os.getppid(),started_at=now().isoformat(),
        registered_started_at=cfg['started_at'],deadline=cfg['deadline'],validation_deadline=cfg['validation_deadline'],
        modes={},scope='One registered wall budget across calibration, configured family search and independent validation; no promotion',
        primary_only=cfg.get('primary_only',False))
    processes={};logs={};launches=[];plan=out/'worker_plan.json';last=0.;awake=False
    def publish():atomic_json(out/'controller_manifest.json',state)
    def workers(active):
        allocation=worker_allocation(active,weights=cfg.get('worker_weights'))
        if allocation!=state.get('workers'):
            state['workers']=allocation
            value=dict(capacity=8,workers={str(k):v for k,v in allocation.items()},at=now().isoformat())
            atomic_json(plan,value)
            with (out/'worker_plan_history.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(value)+'\n')
    def launch(mode,phase,command):
        folder=out/f'mode{mode}'/phase;folder.mkdir(parents=True,exist_ok=True)
        handles=[(folder/'stdout.log').open('w',encoding='utf-8'),(folder/'stderr.log').open('w',encoding='utf-8')]
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
        proc=subprocess.Popen(command,cwd=ROOT,env=env,stdout=handles[0],stderr=handles[1],creationflags=0x08000000 if os.name=='nt' else 0)
        processes[mode]=proc;logs[mode]=handles;state['modes'][str(mode)]=dict(phase=phase,pid=proc.pid,command=command,at=now().isoformat())
        launches.append(dict(mode=mode,**state['modes'][str(mode)]));atomic_json(out/'controller_launches.json',launches);publish()
    try:
        if os.name=='nt':
            api=ctypes.windll.kernel32.SetThreadExecutionState;api.argtypes=[ctypes.c_uint];api.restype=ctypes.c_uint
            if not api(0x80000001):raise OSError('Cannot request system-awake state for this bounded computation')
            awake=True
        workers([item['mode'] for item in cfg['modes']]);publish()
        for item in cfg['modes']:
            mode=item['mode'];launch(mode,'search',search_command(cfg,item,out/f'mode{mode}/search',state['workers'][mode],plan,now()))
        while processes:
            if (out/'STOP').exists():state['status']='stopped_by_user_marker';break
            if now()>=end:state['status']='registered_deadline_exhausted';break
            for mode,child in list(processes.items()):
                code=child.poll()
                if code is None:continue
                for handle in logs.pop(mode):handle.close()
                phase=state['modes'][str(mode)]['phase'];state['modes'][str(mode)].update(exit_code=code,finished_at=now().isoformat())
                if code:
                    state['modes'][str(mode)]['phase']='failed_'+phase;processes.pop(mode);continue
                item=next(x for x in cfg['modes'] if x['mode']==mode)
                if phase=='search' and now()<datetime.fromisoformat(cfg['validation_deadline']):
                    launch(mode,'validation',validation_command(cfg,item,out/f'mode{mode}/search',out/f'mode{mode}/validation',state['workers'][mode],plan))
                else:
                    state['modes'][str(mode)]['phase']='finished';processes.pop(mode)
            workers(processes)
            if time.monotonic()-last>=30:
                state['heartbeat_at']=now().isoformat();publish();print(json.dumps(dict(at=state['heartbeat_at'],modes=state['modes']),ensure_ascii=False),flush=True);last=time.monotonic()
            time.sleep(3)
        if state['status']=='running':state['status']='completed_with_failures' if any(x['phase'].startswith('failed') for x in state['modes'].values()) else 'completed'
    except BaseException as error:
        state.update(status='failed',error=str(error),traceback=traceback.format_exc())
        raise
    finally:
        for child in processes.values():stop_child(child)
        for handles in logs.values():
            for handle in handles:handle.close()
        if awake:ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)
        workers([]);state['finished_at']=now().isoformat();publish()
        summaries={}
        for item in cfg['modes']:
            path=out/f"mode{item['mode']}/validation/run_summary.json"
            if path.exists():
                result=json.loads(path.read_text(encoding='utf-8'));summaries[str(item['mode'])]=dict(status=result['status'],finalists=result['finalists'])
        atomic_json(out/'run_summary.json',dict(controller=state,mode_results=summaries,baseline_unchanged=True))


if __name__=='__main__':main()
