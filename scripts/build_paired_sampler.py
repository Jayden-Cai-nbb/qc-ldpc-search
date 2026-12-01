"""Compile a paired frontend against unchanged delivery source; save provenance."""
import argparse,json,os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family import delivery


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    out=a.out.resolve();out.parent.mkdir(parents=True,exist_ok=True)
    model='LDPC_Delivery/LDPC_Delivery/01_Cmodel/'
    sources=['tools/paired_delivery_sampler.c']+[model+x for x in ['src/ldpc/common.c','src/ldpc/matrix.c','src/ldpc/encoder.c',
        'src/ldpc/decoder.c','src/ldpc_fast/decoder_fast.c','src/ldpc_float/decoder_float.c']]
    cmd=['gcc','-std=c11','-O3','-Wall','-Wextra','-Wpedantic','-Werror']
    if os.name=='nt':cmd+=['-static']
    cmd+=sources+['-lm','-o',os.path.relpath(out,ROOT)]
    subprocess.run(cmd,cwd=ROOT,check=True)
    files=[ROOT/'tools/paired_delivery_sampler.c',*sorted((delivery.MODEL/'src').rglob('*.c')),*sorted((delivery.MODEL/'src').rglob('*.h'))]
    metadata=dict(compiler=subprocess.check_output(['gcc','--version'],text=True).splitlines()[0],command=cmd,
         binary_sha256=delivery.digest(out),original_delivery_executable_sha256=delivery.digest(delivery.EXE),
         source_sha256={x.relative_to(ROOT).as_posix():delivery.digest(x) for x in files},
         scope='New paired sampling frontend, original delivery decoder/encoder/channel implementation included unchanged')
    out.with_suffix('.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(out)


if __name__=='__main__':main()
