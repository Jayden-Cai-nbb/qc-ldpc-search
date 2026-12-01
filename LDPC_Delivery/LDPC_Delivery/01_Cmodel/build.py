"""Build the C11 LDPC simulation executable using GCC-compatible compilers."""
import argparse,hashlib,json,os,shutil,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parent
SOURCES=['src/ldpc_sim.c','src/ldpc/common.c','src/ldpc/matrix.c','src/ldpc/encoder.c',
         'src/ldpc/decoder.c','src/ldpc_fast/decoder_fast.c','src/ldpc_float/decoder_float.c']
def build(portable=False):
    out=ROOT/'build';out.mkdir(exist_ok=True)
    exe=out/('ldpc_sim'+('_portable' if portable else '')+('.exe' if os.name=='nt' else ''))
    cc=os.environ.get('CC','gcc');cmd=[cc,'-std=c11','-O3','-Wall','-Wextra','-Wpedantic','-Werror']
    if portable:cmd+=['-DLDPC_DISABLE_SIMD']
    cmd+=SOURCES+['-lm','-o',str(exe.relative_to(ROOT))]
    if os.name=='nt':cmd.insert(1,'-static')
    subprocess.run(cmd,cwd=ROOT,check=True)
    files=sorted((ROOT/'src').rglob('*'))
    data={'compiler':subprocess.check_output([cc,'--version'],text=True).splitlines()[0],
          'command':[x.replace(str(ROOT),'.') for x in cmd],'portable':portable,'binary_sha256':hashlib.sha256(exe.read_bytes()).hexdigest(),
          'source_sha256':{p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.is_file()}}
    (out/(exe.stem+'.json')).write_text(json.dumps(data,indent=2),encoding='utf-8');return exe
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--portable',action='store_true');a=p.parse_args();print(build(a.portable))
