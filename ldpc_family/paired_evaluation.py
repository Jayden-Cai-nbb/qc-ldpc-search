"""Fresh holdout measurements with a verified, sign-aligned AWGN frontend."""
import hashlib,json,os,subprocess,time
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from threading import Lock
from . import delivery
from .matrix_search import save
from .search_evaluation import atomic_json,stream_seed


class PairedEvaluator:
    def __init__(self,root,master,baseline,exe,workers=8,deadline=None):
        self.root=Path(root);self.master=master;self.baseline=baseline;self.exe=Path(exe).resolve()
        self.workers=workers;self.deadline=deadline;self.cache={};self.lock=Lock()
        self.frames_executed=0;self.jobs_executed=0;self.edge_updates=0
        self.binary_sha256=delivery.digest(self.exe);self.original_sha256=delivery.digest(delivery.EXE)
        verification=json.loads(self.exe.with_name('verification.json').read_text(encoding='utf-8'))
        if not verification['passed'] or verification['binary_sha256']!=self.binary_sha256 or verification['original_executable_sha256']!=self.original_sha256:
            raise ValueError('Paired frontend has no matching original-counter verification')
        metadata=json.loads(self.exe.with_suffix('.json').read_text(encoding='utf-8'))
        for path,expected in metadata['source_sha256'].items():
            if delivery.digest(delivery.ROOT/path)!=expected:raise ValueError('Paired frontend source changed after build')
        self.contract_sha256=delivery.digest(delivery.ROOT/'baseline/config.json')

    def identity(self,item,snr,stage,frames,family,batch,quant,seed):
        return dict(version='paired_sign_aligned_AWGN_v1',baseline_sha256=self.baseline.sha256,matrix_sha256=item.sha256,
                    mode=item.mode,quant=quant,original_executable_sha256=self.original_sha256,
                    paired_frontend_sha256=self.binary_sha256,contract_sha256=self.contract_sha256,
                    snr=snr,stage=stage,frames=frames,family=family,batch=batch,seed=str(seed))

    def group(self,items,snr,stage,frames,family,batch,quant):
        if items[0].sha256!=self.baseline.sha256:raise ValueError('The anchor must be the frozen baseline')
        seed=stream_seed(self.master,self.baseline.mode,stage,snr,family,batch)
        identities=[self.identity(x,snr,stage,frames,family,batch,quant,seed) for x in items]
        keys=[hashlib.sha256(json.dumps(v,sort_keys=True).encode()).hexdigest() for v in identities]
        paths=[self.root/'measurements'/k[:2]/(k+'.json') for k in keys]
        if all(k in self.cache for k in keys):return [self.cache[k] for k in keys]
        if all(p.exists() for p in paths):
            records=[json.loads(p.read_text(encoding='utf-8')) for p in paths]
            for record,identity,item in zip(records,identities,items):
                if record['identity']!=identity:raise ValueError('Paired cache identity mismatch')
                delivery.validate_point(record['point'],item.mode,snr,frames)
        else:
            if self.deadline is not None and time.monotonic()>=self.deadline:raise TimeoutError('Holdout deadline reached')
            matrix_paths=[self.root/'matrices'/(x.name+'.txt') for x in items]
            command=delivery.command(self.baseline.mode,matrix_paths[0],quant,[snr],frames,seed);command[0]=str(self.exe)
            for path in matrix_paths[1:]:command+=['--paired-matrix',os.path.relpath(path,delivery.MODEL)]
            group_key=hashlib.sha256(json.dumps([keys,command]).encode()).hexdigest()
            log=self.root/'paired_logs'/group_key[:2]/(group_key+'.jsonl');log.parent.mkdir(parents=True,exist_ok=True)
            timeout=900 if self.deadline is None else max(1,min(900,self.deadline-time.monotonic()))
            try:
                with log.open('w',encoding='utf-8') as out:
                    result=subprocess.run(command,cwd=delivery.MODEL,stdout=out,stderr=subprocess.PIPE,text=True,encoding='utf-8',
                         timeout=timeout,creationflags=0x08000000 if os.name=='nt' else 0)
            except subprocess.TimeoutExpired as error:
                if self.deadline is not None and time.monotonic()>=self.deadline-1:raise TimeoutError('Holdout sampling budget exhausted') from error
                raise
            if result.returncode:raise RuntimeError(result.stderr)
            events=[json.loads(line) for line in log.read_text(encoding='utf-8').splitlines() if line.startswith('{')]
            points=[x for x in events if x['event']=='point_done'];pairs=next(x['pairs'] for x in events if x['event']=='paired_statistics')
            if len(points)!=len(items) or len(pairs)!=len(items)-1:raise ValueError('Incomplete paired point group')
            records=[]
            for index,(item,point,identity,path) in enumerate(zip(items,points,identities,paths)):
                delivery.validate_point(point,item.mode,snr,frames)
                pair=(dict(both_fe=point['frame_errors'],base_only_fe=0,candidate_only_fe=0,sum_error_product=point['error_square_sum'])
                      if index==0 else pairs[index-1])
                if pair['both_fe']+pair['base_only_fe']!=points[0]['frame_errors'] or pair['both_fe']+pair['candidate_only_fe']!=point['frame_errors']:
                    raise ValueError('Paired failure counts do not match marginal counters')
                record=dict(identity=identity,command=command,command_cwd=str(delivery.MODEL),point=point,
                            paired_counts=pair,anchor_point=points[0],sampling_note='same original NMS; candidate marginal AWGN preserved; only cross-matrix noise correlation changed')
                if path.exists():
                    old=json.loads(path.read_text(encoding='utf-8'))
                    numeric=['frames','information_bits','bit_errors','frame_errors','error_square_sum','iterations_total','check_failed_frames','undetected_error_frames']
                    if any(old['point'][k]!=point[k] for k in numeric):raise ValueError('Grouping changed numerical samples')
                    record=old
                else:atomic_json(path,record)
                records.append(record)
            with self.lock:
                self.frames_executed+=frames*len(items);self.jobs_executed+=1
                self.edge_updates+=frames*27*delivery.entries()[self.baseline.mode]['z']*sum(x.edges for x in items)
        with self.lock:
            for k,r in zip(keys,records):self.cache[k]=r
        return records

    def measure(self,items,snrs,stage,frames,families=(0,),batches=1,quant='10/8',progress=None):
        items=list({x.sha256:x for x in items}.values())
        if items[0].sha256!=self.baseline.sha256:raise ValueError('Frozen baseline must be first')
        for item in items:save(item,self.root/'matrices')
        results={x.sha256:[] for x in items};jobs=[(s,f,b) for s in snrs for b in range(batches) for f in families]
        completed=0;last=time.monotonic()
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            futures=[pool.submit(self.group,items,s,stage,frames,f,b,quant) for s,f,b in jobs]
            for future in as_completed(futures):
                records=future.result()
                for item,record in zip(items,records):results[item.sha256].append(record)
                completed+=1
                if progress and (time.monotonic()-last>30 or completed==len(jobs)):
                    progress(completed,len(jobs));last=time.monotonic()
        return results

    def tail_prefix(self,item,snr,stage,families=8):
        """Recover only the deterministic complete prefix, never fastest batches."""
        available={}
        for record in self.cache.values():
            x=record['identity']
            if x['matrix_sha256']==item.sha256 and x['stage']==stage and x['quant']=='10/8' and abs(x['snr']-snr)<1e-8:
                available[(x['batch'],x['family'])]=record
        result=[];batch=0
        while True:
            for family in range(families):
                if (batch,family) not in available:
                    reference=[dict(identity=r['identity'],point=r['anchor_point']) for r in result]
                    return reference,result
                result.append(available[(batch,family)])
            batch+=1
