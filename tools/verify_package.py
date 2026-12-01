"""Verify the frozen baseline, delivery kernels and active search wiring."""
from __future__ import annotations
import argparse,csv,json,os,subprocess,sys,tempfile
from pathlib import Path
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'scripts'))
from ldpc_family import delivery

def require(condition,message):
    if not condition:raise ValueError(message)

def run(command,cwd=ROOT):
    result=subprocess.run([str(x) for x in command],cwd=cwd,text=True,encoding='utf-8',capture_output=True,timeout=180)
    require(result.returncode==0,f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout

def matrix_checks():
    entries=delivery.entries()
    require([x['mode'] for x in entries]==list(range(11)),'Expected modes 0..10')
    with (delivery.MODEL.parent/'03_Matrix/mode_mapping.csv').open(encoding='utf-8-sig',newline='') as stream:
        mapping={int(r['cmodel_mode']):r for r in csv.DictReader(stream)}
    for item in entries:
        _,path=delivery.baseline(item['mode']);rows=delivery.read_matrix(path,item['z'],item['rows'])
        require(item['n']==32*item['z'] and item['k']==(32-len(rows))*item['z'],'K/N mismatch')
        require(sum(v>=0 for r in rows for v in r)==item['base_edges'],'Edge count mismatch')
        record=mapping[item['mode']]
        require(item['sha256']==record['sha256'].lower(),'Physical matrix differs from delivery mapping')
        require(item['rtl_mode']==int(record['rtl_mode']),'Cmodel/RTL mapping differs')
    require(delivery.digest(delivery.EXE)==delivery.CONFIG['executable_sha256'],'Binary hash mismatch; run tools/setup_local.py')
    print('PASS: 11 input matrices, mode mapping and locally configured executable',flush=True)
    return dict(matrix_modes=11)


def smoke_checks(temp):
    keys=['frames','information_bits','bit_errors','frame_errors','error_square_sum','iterations_total','check_failed_frames','undetected_error_frames']
    comparisons=clean=0
    for item in delivery.entries():
        mode=item['mode'];_,matrix=delivery.baseline(mode)
        for quant in [delivery.PRIMARY_QUANT,delivery.REVIEW_QUANT]:
            outputs=[]
            for kernel in ['reference','portable','sse2']:
                points=delivery.completed_events(run(delivery.command(mode,matrix,quant,[0,2,6],12,20261028,kernel=kernel),delivery.MODEL))
                require(len(points)==3,'Missing AWGN points')
                for p,snr in zip(points,[0,2,6]):delivery.validate_point(p,mode,snr,12,kernel=kernel)
                outputs.append([[p[k] for k in keys] for p in points])
            require(outputs[0]==outputs[1]==outputs[2],f'Kernel counter mismatch: {mode} {quant}');comparisons+=2
            text=run(delivery.command(mode,matrix,quant,[1],3,20261028,verify=True,noiseless=True),delivery.MODEL)
            point=delivery.completed_events(text)[0];delivery.validate_point(point,mode,1,3)
            require(point['bit_errors']==point['frame_errors']==point['check_failed_frames']==0,f'Noiseless failure: {mode} {quant}')
            events=[json.loads(line) for line in text.splitlines() if line.startswith('{')]
            frames=[e for e in events if e['event']=='verification_frame']
            require(len(frames)==3 and all(f['information']==f['decoded'] and f['check_pass'] and '1' in f['information'] and '0' in f['information'] for f in frames),'Missing random-information frame checks')
            clean+=1
    print(f'PASS: {comparisons} AWGN kernel comparisons and {clean} random-information noiseless configurations',flush=True)
    run([sys.executable,'-B',ROOT/'scripts/test_r12_search_harness.py'])
    import search_r12_lowedge as core
    import search_r12_selected_improve as selected
    import family_pipeline as fp
    opts=SimpleNamespace(out=temp/'local',seed=20261028,single_count=2,swap_count=2,relifts=0)
    rows=selected.generate(opts,selected.selected_sources())
    require({int(r['mode']) for r in rows}=={7,8},'Missing local-search modes')
    sim_opts=SimpleNamespace(out=temp/'local',seed=20261028,exe_hash=delivery.digest(delivery.EXE),reuse_root=[])
    for mode in (7,8):
        for row in [r for r in rows if int(r['mode'])==mode][:2]:
            for quant in [delivery.PRIMARY_QUANT,delivery.REVIEW_QUANT]:
                result=core.simulate(row,3.5,'screen',16,sim_opts,quant)
                cached=core.simulate(row,3.5,'screen',16,sim_opts,quant)
                require(result['bits']==16*fp.MODES[mode].k and result['avg_iter']==27,'Old BER/iteration contract')
                require(int(cached['bit_err'])==result['bit_err'],'Search cache mismatch')
    print('PASS: point-seed/cache tests, candidate generation and both search quantizations',flush=True)
    args=fp.build_parser().parse_args(['search','--out-root',str(temp/'family'),'--modes','7','--num-base','2','--de-population','4','--de-generations','1','--local-steps','0','--refine-keep','2','--lift-top','1','--lift-retries','40','--sa-steps','10','--keep-candidates','1'])
    fp.run_search(args)
    require((temp/'family/manifest.json').is_file(),'Missing DE archive')
    _,matrix=delivery.baseline(7);qc=delivery.read_matrix(matrix,8,16);path=temp/'baseline.qc'
    core.write_aff3ct_qc(path,qc,8)
    command=fp.aff3ct_cmd(ROOT/'external_tools/aff3ct/build/bin/aff3ct-4.2.1.exe',fp.MODES[7],path,3.5,3.5,.1,2,2,1,1)
    require(bool(fp.parse_aff3ct_output(run(command),fp.MODES[7],path)),'AFF3CT returned no points')
    require(fp.exact_lift_emd_score(core.support(qc),core.shifts(qc),8,upper_girth=6) is not None,'EMD failed')
    print('PASS: DE/lifting, optional AFF3CT and EMD runtime paths',flush=True)
    return dict(AWGN_kernel_comparisons=comparisons,noiseless_configurations=clean,local_search_and_cache=True,DE_lifting=True,AFF3CT=True,EMD=True)

def numerical_checks(temp):
    # Reuse the existing delivery tests; compile outside the frozen package.
    exe=temp/('equivalence.exe' if os.name=='nt' else 'equivalence')
    sources=['tests/ldpc_fixed_equivalence.c','src/ldpc_fast/decoder_fast.c','src/ldpc/decoder.c','src/ldpc/common.c','src/ldpc/matrix.c']
    run([os.environ.get('CC','gcc'),'-std=c99','-O3','-Wall','-Wextra','-Wpedantic','-Werror',*sources,'-lm','-o',exe],delivery.MODEL)
    cases=0
    for item in delivery.entries():
        _,matrix=delivery.baseline(item['mode'])
        result=json.loads(run([exe,os.path.relpath(matrix,delivery.MODEL),item['k'],item['n'],item['z']],delivery.MODEL).splitlines()[-1])
        require(result['passed'],f"Numerical regression failed: {item['mode']}");cases+=result['cases']
        print(f"PASS: APP/C2V regression mode={item['mode']} cases={result['cases']}",flush=True)
    synthetic=json.loads(run([exe,'--synthetic'],delivery.MODEL).splitlines()[-1]);require(synthetic['passed'],'Synthetic regression failed')
    return dict(numerical_cases=cases+synthetic['synthetic_cases'],synthetic=synthetic)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--checksums',action='store_true');p.add_argument('--smoke',action='store_true')
    p.add_argument('--numerical',action='store_true');p.add_argument('--report',type=Path)
    p.add_argument('--scratch-dir',type=Path,help='Existing writable parent for temporary smoke files')
    a=p.parse_args();report=dict(passed=False,baseline_id=delivery.CONFIG['baseline_id'])
    try:
        report.update(matrix_checks())
        if a.checksums:
            manifest=json.loads((ROOT/'checksums.json').read_text(encoding='utf-8'))
            for name,expected in manifest.items():require(delivery.digest(ROOT/name)==expected,f'Workspace hash mismatch: {name}')
            report['workspace_hashes']=len(manifest);print(f'PASS: {len(manifest)} workspace hashes',flush=True)
        if a.smoke or a.numerical:
            previous_tempdir = tempfile.tempdir
            try:
                if a.scratch_dir is not None:
                    tempfile.tempdir = str(a.scratch_dir.resolve(strict=True))
                with tempfile.TemporaryDirectory(prefix='ldpc_delivery_check_') as directory:
                    if a.smoke:
                        report.update(smoke_checks(Path(directory)))
                    if a.numerical:
                        report.update(numerical_checks(Path(directory)))
            finally:
                tempfile.tempdir = previous_tempdir
        report['passed']=True
    except Exception as error:
        report['error']=str(error);raise
    finally:
        if a.report:
            a.report.parent.mkdir(parents=True,exist_ok=True)
            a.report.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
