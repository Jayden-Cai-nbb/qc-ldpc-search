"""Bounded queues with a shared worker-allocation file; measurement laws unchanged."""
import json,time
from concurrent.futures import FIRST_COMPLETED,ThreadPoolExecutor,wait
from pathlib import Path
from .matrix_search import save
from .search_evaluation import Evaluator
from .paired_evaluation import PairedEvaluator


class WorkerBudget:
    def __init__(self,workers,mode,path=None):
        self.default=workers;self.mode=str(mode);self.path=Path(path) if path else None;self.capacity=workers
        self._last=-1.;self._limit=workers
        if self.path:self.capacity=int(json.loads(self.path.read_text(encoding='utf-8'))['capacity'])
        if self.capacity<1:raise ValueError('Worker capacity must be positive')

    def limit(self):
        now=time.monotonic()
        if self.path and now-self._last>=.1:
            plan=json.loads(self.path.read_text(encoding='utf-8'));values=plan['workers']
            if int(plan['capacity'])!=self.capacity or any(not isinstance(v,int) or v<0 for v in values.values()) or sum(values.values())>self.capacity:
                raise ValueError('Invalid shared worker allocation')
            if self.mode not in values:raise ValueError('Mode is absent from worker allocation')
            self._limit=values[self.mode];self._last=now
        return self._limit


def bounded_completed(jobs,function,budget):
    iterator=iter(jobs);pending={};exhausted=False
    with ThreadPoolExecutor(max_workers=budget.capacity) as pool:
        try:
            while pending or not exhausted:
                limit=budget.limit()
                if limit==0 and not pending:raise RuntimeError('Mode deactivated with unfinished work')
                while not exhausted and len(pending)<limit:
                    try:job=next(iterator)
                    except StopIteration:exhausted=True;break
                    pending[pool.submit(function,job)]=job
                if not pending:continue
                done,_=wait(pending,timeout=.1,return_when=FIRST_COMPLETED)
                for future in done:
                    job=pending.pop(future);yield job,future.result()
        except BaseException:
            for future in pending:future.cancel()
            raise


class ScheduledEvaluator(Evaluator):
    def __init__(self,*args,worker_plan=None,**kwargs):
        super().__init__(*args,**kwargs);self.worker_plan=worker_plan

    def measure(self,items,snrs,stage,frames,families=(0,),batches=1,quant='10/8',progress=None):
        items=list({x.sha256:x for x in items}.values());results={x.sha256:[] for x in items}
        if not items:return results
        if len({x.mode for x in items})!=1:raise ValueError('A scheduled measurement must use one mode')
        for item in items:save(item,self.root/'matrices')
        jobs=[(item,s,f,b) for item in items for s in snrs for f in families for b in range(batches)]
        budget=WorkerBudget(self.workers,items[0].mode,self.worker_plan);last=time.monotonic();completed=0
        def run(job):
            item,s,f,b=job;return self.point(item,s,stage,frames,f,b,quant)
        for job,record in bounded_completed(jobs,run,budget):
            results[job[0].sha256].append(record);completed+=1
            if progress and (time.monotonic()-last>30 or completed==len(jobs)):
                progress(completed,len(jobs));last=time.monotonic()
        return results


class ScheduledPairedEvaluator(PairedEvaluator):
    def __init__(self,*args,worker_plan=None,**kwargs):
        super().__init__(*args,**kwargs);self.worker_plan=worker_plan

    def measure(self,items,snrs,stage,frames,families=(0,),batches=1,quant='10/8',progress=None):
        items=list({x.sha256:x for x in items}.values())
        if not items or items[0].sha256!=self.baseline.sha256:raise ValueError('Frozen baseline must be first')
        for item in items:save(item,self.root/'matrices')
        results={x.sha256:[] for x in items};jobs=[(s,f,b) for s in snrs for b in range(batches) for f in families]
        budget=WorkerBudget(self.workers,self.baseline.mode,self.worker_plan);last=time.monotonic();completed=0
        def run(job):
            s,f,b=job;return self.group(items,s,stage,frames,f,b,quant)
        for _,records in bounded_completed(jobs,run,budget):
            for item,record in zip(items,records):results[item.sha256].append(record)
            completed+=1
            if progress and (time.monotonic()-last>30 or completed==len(jobs)):
                progress(completed,len(jobs));last=time.monotonic()
        return results
