"""Reproducible C-model numerical and end-to-end regression."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
from build import build
ROOT=Path(__file__).resolve().parent
MODES=json.loads((ROOT/'modes.json').read_text(encoding='utf-8'))
def call(cmd):
    p=subprocess.run([str(x) for x in cmd],cwd=ROOT,check=True,capture_output=True,text=True,encoding='utf-8')
    return [json.loads(x) for x in p.stdout.splitlines() if x.startswith('{')]
def points(exe,mode,quant,kernel,extra=()):
    rows=call([exe,'--mode',str(mode),'--quant',quant,'--kernel',kernel,'--frames','12','--min-frames','1',
               '--target-fe','0','--warmup','0','--snrs','0,2,6',*extra])
    return [x for x in rows if x['event']=='point_done']
def main():
    p=argparse.ArgumentParser();p.add_argument('--portable',action='store_true');p.add_argument('--ubsan',action='store_true');a=p.parse_args()
    exe=build(a.portable);cc=os.environ.get('CC','gcc');flags=['-DLDPC_DISABLE_SIMD'] if a.portable else []
    if a.ubsan:flags+=['-fsanitize=undefined','-fsanitize-undefined-trap-on-error']
    suffix=('_portable' if a.portable else '')+('_ubsan' if a.ubsan else '')
    fixed=ROOT/'build'/('equivalence'+suffix+('.exe' if os.name=='nt' else ''))
    sources=['tests/ldpc_fixed_equivalence.c','src/ldpc_fast/decoder_fast.c','src/ldpc/decoder.c','src/ldpc/common.c','src/ldpc/matrix.c']
    subprocess.run([cc,'-std=c99','-O3','-Wall','-Wextra','-Wpedantic','-Werror',*flags,*sources,'-lm','-o',str(fixed.relative_to(ROOT))],cwd=ROOT,check=True)
    rows=[]
    for m in MODES:
        mat=ROOT.parent/'03_Matrix'/m['original_name'];assert hashlib.sha256(mat.read_bytes()).hexdigest()==m['matrix_sha256']
        # ASCII relative paths also support Windows delivery directories with Chinese names.
        row=call([fixed,'../03_Matrix/'+m['original_name'],m['k'],m['n'],m['z']])[-1];row['mode']=m['id'];rows.append(row)
        print('数值回归 mode',m['id'],'cases',row['cases'],flush=True)
    synthetic=call([fixed,'--synthetic'])[-1]
    floating=ROOT/'build'/('float_reference'+('.exe' if os.name=='nt' else ''))
    subprocess.run([cc,'-std=c99','-O3','-Wall','-Wextra','-Werror','tests/ldpc_float_reference.c',
       'src/ldpc_float/decoder_float.c','src/ldpc/decoder.c','src/ldpc/common.c','src/ldpc/matrix.c','-lm','-o',str(floating.relative_to(ROOT))],cwd=ROOT,check=True)
    f=subprocess.run([str(floating)],cwd=ROOT,check=True,capture_output=True,text=True)
    keys=['frames','information_bits','bit_errors','frame_errors','error_square_sum','iterations_total','check_failed_frames','undetected_error_frames']
    scans=0;clean=0
    for m in MODES:
        for quant in ['9/7','10/8']:
            for early in [0,1]:
                extra=['--early',str(early),'--min-iterations','3' if early else '1']
                ref=points(exe,m['id'],quant,'reference',extra)
                for kernel in (['portable'] if a.portable else ['portable','sse2']):
                    candidate=points(exe,m['id'],quant,kernel,extra)
                    assert [[x[k] for k in keys] for x in ref]==[[x[k] for k in keys] for x in candidate]
                    scans+=1
        for quant in ['9/7','10/8','float32']:
            row=points(exe,m['id'],quant,'portable',['--noiseless','1'])[0]
            assert row['bit_errors']==row['frame_errors']==row['check_failed_frames']==0;clean+=1
    result={'passed':True,'portable_build':a.portable,'undefined_behavior_checks':a.ubsan,
            'numerical_cases':sum(x['cases'] for x in rows)+synthetic['synthetic_cases'],
            'modes':rows,'synthetic':synthetic,'float_reference':f.stdout.strip(),
            'AWGN_comparisons':scans,'noiseless_configurations':clean,
            'scope':'complete APP and C2V, iterations, syndrome, both fixed quantizations; Float32 independent reference; information-bit error counting'}
    out=ROOT/'build'/('verification'+suffix+'.json');out.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8');print(out)
if __name__=='__main__':main()
