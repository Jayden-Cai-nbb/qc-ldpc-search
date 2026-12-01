"""Immutable matrix/command caches and fixed-frame delivery NMS measurements."""
from __future__ import annotations
import hashlib,json,math,os,subprocess,time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from threading import Lock
from . import delivery
from .matrix_search import save

VERSION='concrete_QC_delivery_NMS_v1'


def stream_seed(master,mode,stage,snr,family,batch):
    # Candidate and quantization are intentionally absent: paired channel samples.
    identity=[VERSION,master,mode,stage,round(snr*1000000),family,batch]
    return int.from_bytes(hashlib.sha256(json.dumps(identity,separators=(',',':')).encode()).digest()[:8],'little')


def atomic_json(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for attempt in range(6):
        try:
            os.replace(temp,path);break
        except PermissionError:
            if attempt==5:raise
            time.sleep(.05*(attempt+1))


def aggregate(records):
    by=defaultdict(list)
    for record in records:by[float(record['point']['ebn0_db'])].append(record)
    points=[]
    for snr,group in sorted(by.items()):
        fields=['frames','information_bits','bit_errors','frame_errors','error_square_sum','iterations_total',
                'check_failed_frames','undetected_error_frames','decode_seconds']
        point={f:sum(r['point'][f] for r in group) for f in fields}
        point.update(ebn0_db=snr,ber=point['bit_errors']/point['information_bits'],
                     fer=point['frame_errors']/point['frames'],batches=len(group),event='point_done')
        if point['frames']>1:
            variance=max(0,(point['error_square_sum']-point['bit_errors']**2/point['frames'])/(point['frames']-1))
            k=point['information_bits']/point['frames']
            point['ber_standard_error_frame']=math.sqrt(variance/point['frames'])/k
        points.append(point)
    return points


def crossing(points,target=1e-5,min_fe=0):
    points=sorted(points,key=lambda r:r['ebn0_db']);cross=[]
    for point in points:
        if point['ber']==target and point['frame_errors']>=min_fe:
            cross.append(dict(ebn0_db=point['ebn0_db'],bracket=[point['ebn0_db'],point['ebn0_db']],
                              bracket_error_frames=[point['frame_errors'],point['frame_errors']]))
    for a,b in zip(points,points[1:]):
        if a['ber']>target>b['ber']>0:
            if min(a['frame_errors'],b['frame_errors'])<min_fe:continue
            t=(math.log(target)-math.log(a['ber']))/(math.log(b['ber'])-math.log(a['ber']))
            cross.append(dict(ebn0_db=a['ebn0_db']+t*(b['ebn0_db']-a['ebn0_db']),
                              bracket=[a['ebn0_db'],b['ebn0_db']],
                              bracket_error_frames=[a['frame_errors'],b['frame_errors']]))
    return cross[0] if len(cross)==1 else None


class Evaluator:
    def __init__(self,root,master,workers=8,deadline=None,reuse_roots=()):
        self.root=Path(root);self.master=master;self.workers=workers;self.deadline=deadline
        self.cache={};self.lock=Lock();self.frames_executed=0;self.jobs_executed=0;self.edge_updates=0
        self.executable_sha256=delivery.digest(delivery.EXE)
        self.contract_sha256=delivery.digest(delivery.ROOT/'baseline/config.json')
        self.reuse_roots=[Path(p) for p in reuse_roots]

    def point(self,item,snr,stage,frames,family=0,batch=0,quant='10/8'):
        seed=stream_seed(self.master,item.mode,stage,snr,family,batch)
        identity=dict(version=VERSION,matrix_sha256=item.sha256,mode=item.mode,quant=quant,
                      executable_sha256=self.executable_sha256,contract_sha256=self.contract_sha256,
                      snr=snr,stage=stage,frames=frames,family=family,batch=batch,seed=str(seed))
        key=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
        with self.lock:
            if key in self.cache:return self.cache[key]
        path=self.root/'measurements'/key[:2]/(key+'.json')
        if not path.exists() and stage in ('screen','refine','initial_screen','diagnostic_training','target_refine','training_tail_probe'):
            for old_root in self.reuse_roots:
                source=old_root/'measurements'/key[:2]/(key+'.json')
                if not source.exists():continue
                old=json.loads(source.read_text(encoding='utf-8'))
                if old['identity']!=identity:continue
                delivery.validate_point(old['point'],item.mode,snr,frames)
                record=dict(old,reused_from=str(source.resolve()))
                atomic_json(path,record)
                break
        if path.exists():
            record=json.loads(path.read_text(encoding='utf-8'))
            if record['identity']!=identity:raise ValueError('Simulation identity collision')
            delivery.validate_point(record['point'],item.mode,snr,frames)
        else:
            if self.deadline is not None and time.monotonic()>=self.deadline:raise TimeoutError('Experiment deadline reached')
            matrix=save(item,self.root/'matrices')
            command=delivery.command(item.mode,matrix,quant,[snr],frames,seed)
            if delivery.digest(matrix)!=item.sha256:raise ValueError('Candidate changed before simulation')
            path.parent.mkdir(parents=True,exist_ok=True);log=path.with_suffix('.jsonl')
            timeout=900 if self.deadline is None else max(1,min(900,self.deadline-time.monotonic()))
            with log.open('w',encoding='utf-8') as out:
                try:
                    result=subprocess.run(command,cwd=delivery.MODEL,stdout=out,stderr=subprocess.PIPE,
                                          text=True,encoding='utf-8',timeout=timeout,
                                          creationflags=0x08000000 if os.name=='nt' else 0)
                except subprocess.TimeoutExpired as error:
                    if self.deadline is not None and time.monotonic()>=self.deadline-1:
                        raise TimeoutError('Simulation stopped at the experiment deadline') from error
                    raise
            if result.returncode:raise RuntimeError(f'Delivery simulation failed: {result.stderr}')
            points=delivery.completed_events(log.read_text(encoding='utf-8'))
            if len(points)!=1:raise RuntimeError('Missing completed simulation point')
            delivery.validate_point(points[0],item.mode,snr,frames)
            record=dict(identity=identity,command=command,command_cwd=str(delivery.MODEL),point=points[0])
            atomic_json(path,record)
            with self.lock:
                self.frames_executed+=frames;self.jobs_executed+=1
                z=delivery.entries()[item.mode]['z'];self.edge_updates+=frames*27*item.edges*z
        with self.lock:self.cache[key]=record
        return record

    def measure(self,items,snrs,stage,frames,families=(0,),batches=1,quant='10/8',progress=None):
        unique={x.sha256:x for x in items};results={key:[] for key in unique}
        # Publish immutable inputs before concurrent SNR jobs read their hashes.
        for item in unique.values():save(item,self.root/'matrices')
        jobs=[(item,snr,f,b) for item in unique.values() for snr in snrs for f in families for b in range(batches)]
        completed=0;last=time.monotonic()
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            futures={pool.submit(self.point,item,snr,stage,frames,f,b,quant):item.sha256 for item,snr,f,b in jobs}
            for future in as_completed(futures):
                results[futures[future]].append(future.result());completed+=1
                if progress and (time.monotonic()-last>30 or completed==len(jobs)):
                    progress(completed,len(jobs));last=time.monotonic()
        return results


def screen_score(records):
    # Pseudocount only for exploratory ranking; never use it as a measured BER.
    return sum(math.log10((p['bit_errors']+.5)/p['information_bits']) for p in aggregate(records))/len(aggregate(records))
