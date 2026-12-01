"""Build the source-only distribution and bind this checkout to its own executables."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT/'LDPC_Delivery/LDPC_Delivery/01_Cmodel'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')


def run(command, cwd=ROOT):
    result=subprocess.run([str(x) for x in command], cwd=cwd, capture_output=True, text=True, encoding='utf-8')
    if result.returncode:
        raise RuntimeError(f'Command failed: {command}\n{result.stdout}\n{result.stderr}')
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emd',action='store_true',help='Also build the optional EMD spectrum program with CXX/g++.')
    args=parser.parse_args()
    print(run([sys.executable,'-B',MODEL/'build.py']).stdout.strip())
    exe=MODEL/'build'/('ldpc_sim.exe' if os.name=='nt' else 'ldpc_sim')
    config_path=ROOT/'baseline/config.json'
    config=json.loads(config_path.read_text(encoding='utf-8'))
    config['executable']=exe.relative_to(ROOT).as_posix()
    config['executable_sha256']=digest(exe)
    write_json(config_path,config)
    sys.path.insert(0,str(ROOT))
    from ldpc_family import delivery
    folder=ROOT/'tools/samplers/joint_tail'
    folder.mkdir(parents=True,exist_ok=True)
    paired=folder/('ldpc_tail_sampler.exe' if os.name=='nt' else 'ldpc_tail_sampler')
    relative_model='LDPC_Delivery/LDPC_Delivery/01_Cmodel/'
    source='tools/paired_delivery_sampler_tail.c'
    files=[source]+[relative_model+x for x in ['src/ldpc/common.c','src/ldpc/matrix.c','src/ldpc/encoder.c',
            'src/ldpc/decoder.c','src/ldpc_fast/decoder_fast.c','src/ldpc_float/decoder_float.c']]
    command=[os.environ.get('CC','gcc'),'-std=c11','-O3','-Wall','-Wextra','-Wpedantic','-Werror']
    if os.name=='nt':
        command+=['-static']
    command+=files+['-lm','-o',str(paired)]
    run(command)
    inputs=[ROOT/source]+[p for p in (MODEL/'src').rglob('*') if p.suffix in {'.c','.h'}]
    write_json(paired.with_suffix('.json'),dict(command=command,binary_sha256=digest(paired),
               original_delivery_executable_sha256=digest(exe),capabilities={'joint_ufe':True,'error_trace':True},
               source_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in inputs}))
    numeric=['frames','information_bits','bit_errors','frame_errors','error_square_sum','iterations_total',
             'check_failed_frames','undetected_error_frames']
    checks=[]
    for item in delivery.entries():
        mode=item['mode']
        _,matrix=delivery.baseline(mode)
        for quant in ('10/8','9/7'):
            ordinary=delivery.command(mode,matrix,quant,[.5],3,2026120101)
            expected=delivery.completed_events(run(ordinary,MODEL).stdout)[0]
            coupled=ordinary[:]
            coupled[0]=str(paired)
            coupled+=['--paired-matrix',str(matrix)]
            events=[json.loads(s) for s in run(coupled,MODEL).stdout.splitlines() if s.startswith('{')]
            points=[e for e in events if e['event']=='point_done']
            joints=next(e['pairs'][0] for e in events if e['event']=='paired_statistics')
            if len(points)!=2 or any(any(p[k]!=expected[k] for k in numeric) for p in points):
                raise RuntimeError(f'Counter mismatch for mode {mode}, {quant}')
            if joints['both_ufe']!=expected['undetected_error_frames'] or joints['base_only_ufe'] or joints['candidate_only_ufe']:
                raise RuntimeError('Joint-UFE identity mismatch')
            checks.append(dict(mode=mode,quant=quant,counters_identical=True))
    write_json(folder/'verification.json',dict(passed=True,binary_sha256=digest(paired),
               original_executable_sha256=digest(exe),checks=checks,numeric_fields=numeric))
    if args.emd:
        source=ROOT/'external_tools/EMD-Spectrum-LDPC/getEMDDistribution/main.cpp'
        output=ROOT/'external_tools/EMD-Spectrum-LDPC/bin/getEMDDistribution.exe'
        output.parent.mkdir(parents=True,exist_ok=True)
        run([os.environ.get('CXX','g++'),'-std=c++17','-O3',source,'-o',output])
        print(f'Built {output.relative_to(ROOT)}')
    print(f'Built local decoder and paired sampler; checked {len(checks)} mode/quantization combinations.')


if __name__=='__main__':
    main()
