"""Interleaved, serial timing of frozen matrices with the original delivery exe."""
import argparse,csv,json,os,platform,random,statistics,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family import delivery
from ldpc_family.search_evaluation import atomic_json


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--validation-run',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--frames',type=int,default=10000);p.add_argument('--repeats',type=int,default=5)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    manifest=json.loads((a.validation_run/'run_manifest.json').read_text(encoding='utf-8'))
    mode=manifest['mode'];spec,baseline=delivery.baseline(mode)
    matrices=[('baseline',baseline)]+[(r['candidate'],a.validation_run/'finalists'/(r['candidate']+'.txt')) for r in manifest['frozen_finalists']]
    expected={r['candidate']:r['sha256'] for r in manifest['frozen_finalists']}
    for name,path in matrices:
        if name!='baseline' and delivery.digest(path)!=expected[name]:raise ValueError('Finalist identity changed')
    rows=[];rng=random.Random(20261029)
    for quant in ['10/8','9/7']:
        for repeat in range(a.repeats):
            order=list(matrices);rng.shuffle(order)
            for position,(name,path) in enumerate(order):
                command=delivery.command(mode,path,quant,[3.6],a.frames,20261029+repeat)
                command[command.index('--warmup')+1]='256'
                run=subprocess.run(command,cwd=delivery.MODEL,text=True,encoding='utf-8',capture_output=True,check=True,timeout=60,
                                   creationflags=0x08000000 if os.name=='nt' else 0)
                point=delivery.completed_events(run.stdout)[0];delivery.validate_point(point,mode,3.6,a.frames)
                label=f'{quant.replace("/","_")}_{repeat}_{name}'
                (a.out/(label+'.jsonl')).write_text(run.stdout,encoding='utf-8')
                atomic_json(a.out/(label+'.command.json'),dict(command=command,cwd=str(delivery.MODEL)))
                qc=delivery.read_matrix(path,spec['z'],spec['rows']);edges=sum(s>=0 for row in qc for s in row)
                rows.append(dict(candidate=name,quant=quant,repeat=repeat,position=position,edges=edges,
                                 frames=a.frames,decode_us_mean=point['decode_us_mean']))
    with (a.out/'timing.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    summary=[]
    for quant in ['10/8','9/7']:
        base={r['repeat']:r['decode_us_mean'] for r in rows if r['candidate']=='baseline' and r['quant']==quant}
        for name,_ in matrices:
            values=[r for r in rows if r['candidate']==name and r['quant']==quant]
            summary.append(dict(candidate=name,quant=quant,median_decode_us=statistics.median(r['decode_us_mean'] for r in values),
                                paired_median_time_ratio=statistics.median(r['decode_us_mean']/base[r['repeat']] for r in values),
                                min_decode_us=min(r['decode_us_mean'] for r in values),max_decode_us=max(r['decode_us_mean'] for r in values)))
    atomic_json(a.out/'summary.json',dict(results=summary,mode=mode,frames=a.frames,repeats=a.repeats,
                executable_sha256=delivery.digest(delivery.EXE),source_sha256=delivery.digest(Path(__file__)),
                platform=platform.platform(),processor=platform.processor(),
                method='Serial original SSE2 decoder, fixed27 rounds, interleaved order,256 warmup frames; host timing, not RTL latency'))
    print(json.dumps(summary,ensure_ascii=False))


if __name__=='__main__':main()
