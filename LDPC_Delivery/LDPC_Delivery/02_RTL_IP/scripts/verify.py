"""Replay packaged Cmodel vectors using ModelSim/Questa."""
from pathlib import Path
import argparse,csv,shutil,tempfile,subprocess,os
IP=Path(__file__).resolve().parents[1];D=IP.parent
p=argparse.ArgumentParser();p.add_argument('--tool-dir',default='D:/modeltech64_2020.4/win64');p.add_argument('--mode',type=int,choices=range(11));p.add_argument('--quant',choices=['9/7','10/8']);a=p.parse_args()
mapping=list(csv.DictReader((D/'03_Matrix/mode_mapping.csv').open(encoding='utf-8-sig')))
out=D/'04_结果/06_Cmodel回归/复现输出';out.mkdir(exist_ok=True)
suffix='.exe' if os.name=='nt' else ''
def run(cmd,cwd,log):
    with log.open('w',encoding='utf-8') as f:subprocess.run(list(map(str,cmd)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)
with tempfile.TemporaryDirectory(prefix='ldpc_verify_') as temp:
    t=Path(temp);src=t/'rtl';shutil.copytree(IP/'rtl',src);shutil.copyfile(IP/'tb/tb_bitexact.sv',t/'tb.sv')
    for m in mapping:
        mode=int(m['rtl_mode'])
        if a.mode is not None and mode!=a.mode:continue
        for q in ([a.quant] if a.quant else ['9/7','10/8']):
            aw,cw=map(int,q.split('/'));case=f'mode{mode:02d}_q{aw}';work=t/case;work.mkdir();dest=out/case;dest.mkdir(exist_ok=True)
            vectors=D/'04_结果/06_Cmodel回归/向量'/case
            for f in vectors.iterdir():
                if f.is_file():shutil.copyfile(f,work/f.name)
            for f in ['H_idx_bin_merged.mem','H_shift_bin_merged.mem']:shutil.copyfile(src/f,work/f)
            tools=Path(a.tool_dir);run([tools/('vlib'+suffix),'work'],work,dest/'vlib.log')
            vv=[src/n for n in ['ram.v','rom.v','tdp_bram.v','cnu_scan.v','cnu_wb.v','ldpc_nms_core.v','ldpc_nms_nudt_top.v']]
            run([tools/('vlog'+suffix),'-sv',*vv,t/'tb.sv'],work,dest/'compile.log')
            run([tools/('vsim'+suffix),'-c','-quiet','-l','sim.log','work.tb_compare',f'-gMODE={mode}',f'-gZ={m["z"]}',f'-gAPP_WIDTH={aw}',f'-gC2V_WIDTH={cw}','-gFRAMES=12',f'-gBASE_ROWS={m["base_rows"]}','-do','run -all; quit -f'],work,dest/'console.log')
            for name in ['sim.log','rtl_metrics.csv','rtl_app.csv']:
                if (work/name).exists():shutil.copyfile(work/name,dest/name)
            if 'RTL_COMPARE_COMPLETE frames=12 errors=0' not in (dest/'sim.log').read_text(errors='replace'):raise RuntimeError(case+' failed')
            print('PASS',case)
