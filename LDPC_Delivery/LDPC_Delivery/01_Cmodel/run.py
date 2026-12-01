"""LDPC simulation, timing and small-batch verification artifact entry."""
from pathlib import Path
import argparse,csv,datetime,hashlib,json,math,os,subprocess,sys,uuid
from metrics import target_gain,ber_curve,uncoded_ber
ROOT=Path(__file__).resolve().parent
MODES=json.loads((ROOT/'modes.json').read_text(encoding='utf-8'))
def dump(path,data):path.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def table(path,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser(description='LDPC软件仿真与数据验证')
    p.add_argument('action',choices=['sim','verify','bench'])
    p.add_argument('--mode',type=int,choices=range(11),default=9)
    p.add_argument('--quant',choices=['9/7','10/8','float32'],default='10/8')
    p.add_argument('--kernel',choices=['portable','sse2','reference'],default='portable')
    p.add_argument('--portable-build',action='store_true')
    p.add_argument('--frames',type=int,default=None)
    p.add_argument('--min-frames',type=int,default=2000)
    p.add_argument('--target-fe',type=int,default=100)
    p.add_argument('--iterations',type=int,default=27)
    p.add_argument('--early',type=int,choices=[0,1],default=0)
    p.add_argument('--min-iterations',type=int,default=1)
    p.add_argument('--seed',type=int,default=20260921)
    p.add_argument('--warmup',type=int,default=128)
    p.add_argument('--snrs',default=None)
    p.add_argument('--noiseless',type=int,choices=[0,1],default=0)
    p.add_argument('--information-file',type=Path)
    p.add_argument('--repeats',type=int,default=5)
    p.add_argument('--out',type=Path)
    p.add_argument('--plot',action='store_true')
    a=p.parse_args();mode=MODES[a.mode]
    frames=a.frames if a.frames is not None else (3 if a.action=='verify' else 2000 if a.action=='bench' else 200000)
    snrs=a.snrs or ('0' if a.action=='verify' else '0,2,4' if a.action=='bench' else '0,0.25,0.5,0.75,1,1.25,1.5,1.75,2,2.25,2.5,2.75,3')
    values=[float(s) for s in snrs.split(',')]
    if not values or any(not math.isfinite(x) or not -20<=x<=30 for x in values):p.error('EB/N0范围为-20～30 dB')
    if a.action=='verify' and len(values)!=1:p.error('小批量验证只接受一个EB/N0点')
    if a.action=='verify' and not 1<=frames<=10:p.error('小批量验证需要1～10帧')
    if a.information_file and a.action!='verify':p.error('信息文件仅用于verify')
    if a.quant=='float32' and a.kernel!='portable':p.error('Float32采用标量浮点核，请使用--kernel portable')
    if a.portable_build and a.kernel=='sse2':p.error('禁用SIMD的构建不能请求SSE2')
    if not 1<=a.repeats<=100:p.error('repeats范围为1～100')
    exe=ROOT/'build'/('ldpc_sim'+('_portable' if a.portable_build else '')+('.exe' if os.name=='nt' else ''))
    if not exe.exists():p.error('未找到可执行文件，请先运行python build.py，或python build.py --portable')
    matrix=ROOT.parent/'03_Matrix'/mode['original_name']
    if hashlib.sha256(matrix.read_bytes()).hexdigest()!=mode['matrix_sha256']:p.error('矩阵文件SHA256与模式清单不一致')
    raw_bits=None
    if a.information_file:
        raw_bits=''.join(a.information_file.read_text(encoding='utf-8-sig').split())
        if len(raw_bits)!=frames*mode['k'] or any(x not in '01' for x in raw_bits):p.error('信息文件必须恰好包含frames×K个0/1')
    default=ROOT/'results'/(datetime.datetime.now().strftime('%Y%m%d_%H%M%S')+'_'+a.action+'_'+uuid.uuid4().hex[:6])
    out=(a.out or default).resolve();out.mkdir(parents=True,exist_ok=False)
    cmd=[str(exe),'--mode',str(a.mode),'--quant',a.quant,'--kernel',a.kernel,'--frames',str(frames),
         '--min-frames',str(frames if a.action!='sim' else min(a.min_frames,frames)),
         '--target-fe',str(a.target_fe if a.action=='sim' else 0),'--iterations',str(a.iterations),
         '--early',str(a.early),'--min-iterations',str(a.min_iterations),'--seed',str(a.seed),'--warmup',str(a.warmup),
         '--snrs',snrs,'--noiseless',str(a.noiseless),'--bench',str(int(a.action=='bench')),'--verify',str(int(a.action=='verify'))]
    # Keep the native working directory and argument paths ASCII relative to the model.
    if a.action=='verify':
        (out/'input').mkdir();(out/'output').mkdir()
        (out/'input/ldpc_matrix.txt').write_bytes(matrix.read_bytes())
        if raw_bits is not None:
            info=out/'input/information.bits';info.write_text('\n'.join(raw_bits[i:i+mode['k']] for i in range(0,len(raw_bits),mode['k']))+'\n',encoding='ascii')
            cmd+=['--information-file',os.path.relpath(info,ROOT)]
    manifest={'status':'running','mode':mode,'quant':a.quant,'kernel_requested':a.kernel,'action':a.action,'command':cmd,
              'binary_sha256':hashlib.sha256(exe.read_bytes()).hexdigest(),
              'BER_scope':'K information bits only; parity bits excluded',
              'decode_timing_scope':'decoder, K hard decisions and final syndrome; excludes source, encoding, channel, comparison and file IO',
              'memory_scope':'allocated model and corresponding IO buffers; excludes process RSS, stack, allocator overhead and Python storage'}
    dump(out/'manifest.json',manifest);points=[];records=[]
    try:
        with (out/'events.jsonl').open('w',encoding='utf-8') as log,(out/'stderr.log').open('w',encoding='utf-8') as err:
            for repeat in range(a.repeats if a.action=='bench' else 1):
                proc=subprocess.Popen(cmd,cwd=ROOT,stdout=subprocess.PIPE,stderr=err,text=True,encoding='utf-8')
                for line in proc.stdout:
                    log.write(line);log.flush()
                    if not line.startswith('{'):continue
                    e=json.loads(line)
                    if e['event']=='point_done':
                        e['repeat']=repeat+1;points.append(e)
                        print(f"mode={a.mode} Eb/N0={e['ebn0_db']:g} frames={e['frames']} FE={e['frame_errors']} BER={e['ber']} decode_us={e['decode_us_mean']:.3f}",flush=True)
                    elif e['event']=='verification_frame':records.append(e)
                if proc.wait():raise RuntimeError('仿真执行失败，请查阅stderr.log')
        if len(points)!=len(values)*(a.repeats if a.action=='bench' else 1):raise RuntimeError('输出统计点不完整')
        table(out/'points.csv',points)
        if a.action=='verify':
            if len(records)!=frames:raise RuntimeError('逐帧输出不完整')
            comparisons=[];summaries=[]
            info=[];encoded=[];decoded=[];llrs=[]
            for i,e in enumerate(records):
                k=mode['k'];n=mode['n'];assert e['frame']==i+1
                assert len(e['information'])==len(e['decoded'])==k and len(e['encoded'])==n and len(e['llr'])==n
                diffs=[x!=y for x,y in zip(e['information'],e['decoded'])];assert sum(diffs)==e['bit_errors']
                if raw_bits is not None:assert e['information']==raw_bits[i*k:(i+1)*k]
                assert e['encoder_bytes']+e['decoder_bytes']-e['shared_model_bytes']==e['codec_pair_bytes']
                info.append(e['information']);encoded.append(e['encoded']);decoded.append(e['decoded'])
                llrs.append(' '.join(map(str,e['llr'])))
                comparisons.extend({'frame':i+1,'bit_index_0':j,'information':x,'decoded':y,'equal':int(x==y)} for j,(x,y) in enumerate(zip(e['information'],e['decoded'])))
                summaries.append({k:v for k,v in e.items() if k not in ['information','encoded','decoded','llr','event']})
            for path,lines in [('input/information.bits',info),('input/decoder_llr.txt',llrs),('output/encoded.bits',encoded),('output/decoded.bits',decoded)]:
                (out/path).write_text('\n'.join(lines)+'\n',encoding='ascii')
            table(out/'bit_comparison.csv',comparisons);table(out/'frames.csv',summaries)
            assert sum(e['bit_errors'] for e in records)==points[0]['bit_errors']
        if a.action=='sim':
            dump(out/'gain.json',target_gain(points,target=1e-5,min_error_frames=30))
            if a.plot:
                import matplotlib
                matplotlib.use('Agg')
                import matplotlib.pyplot as plt
                xs,ys=ber_curve(points);fig,ax=plt.subplots(figsize=(10,6));ax.semilogy(xs,ys,'o-',label=f'LDPC mode {a.mode} {a.quant}')
                refx=[min(xs)+(max(xs)-min(xs))*i/400 for i in range(401)]
                ax.semilogy(refx,[uncoded_ber(x) for x in refx],'k--',label='Uncoded BPSK')
                ax.set(xlabel='EB/N0 (dB)',ylabel='BER',title='LDPC performance');ax.grid(True,which='both',alpha=.3);ax.legend();fig.tight_layout();fig.savefig(out/'BER.png',dpi=220);plt.close(fig)
        manifest.update(status='complete',points=len(points),decoder_backends=sorted({x['decoder_backend'] for x in points}))
    except Exception as e:
        manifest.update(status='failed',error=str(e));raise
    finally:
        manifest['files_sha256']={x.relative_to(out).as_posix():hashlib.sha256(x.read_bytes()).hexdigest() for x in out.rglob('*') if x.is_file() and x.name!='manifest.json'}
        dump(out/'manifest.json',manifest)
    print(out)
if __name__=='__main__':main()
