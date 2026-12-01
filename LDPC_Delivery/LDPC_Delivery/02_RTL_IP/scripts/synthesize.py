"""Standalone synthesis with ASCII staging and a fixed, explicit numerical profile."""
from pathlib import Path
import argparse,tempfile,shutil,subprocess
IP=Path(__file__).resolve().parents[1];D=IP.parent
p=argparse.ArgumentParser();p.add_argument('--vivado',default='D:/Xilinx/Vivado/2019.1/bin/vivado.bat');p.add_argument('--quant',choices=['9/7','10/8'],default='10/8');p.add_argument('--part',default='xc7vx690tffg1761-2');a=p.parse_args();aw,cw=map(int,a.quant.split('/'))
out=D/'04_结果/02_RTL综合/复现输出'/f'q{aw}';out.mkdir(parents=True,exist_ok=True)
with tempfile.TemporaryDirectory(prefix='ldpc_synth_') as temp:
    t=Path(temp)
    for f in (IP/'rtl').iterdir():
        if f.is_file():shutil.copyfile(f,t/f.name)
    lines=['set_param general.maxThreads 2']+[f'read_verilog {name}' for name in ['ram.v','rom.v','tdp_bram.v','cnu_scan.v','cnu_wb.v','ldpc_nms_core.v','ldpc_nms_nudt_top.v']]
    lines+=[f'synth_design -top ldpc_nms_nudt_top -part {a.part} -directive AreaOptimized_high -generic {{APP_WIDTH={aw} C2V_WIDTH={cw} BASE_MAT_ROW=28 BASE_MAT_COL=32 BLK_SIZE=128 ROW_WEIGHT=8 MAX_ITER=27}}','create_clock -name i_clk -period 20 [get_ports i_clk]','report_utilization -file utilization.rpt','report_timing_summary -delay_type min_max -report_unconstrained -file timing.rpt','report_ram_utilization -file ram.rpt','write_checkpoint -force synthesized.dcp','puts SYNTHESIS_COMPLETE']
    (t/'run.tcl').write_text('\n'.join(lines)+'\n')
    with (out/'console.log').open('w',encoding='utf-8') as f:r=subprocess.run([a.vivado,'-mode','batch','-source','run.tcl','-log','vivado.log','-journal','vivado.jou'],cwd=t,stdout=f,stderr=subprocess.STDOUT)
    for name in ['run.tcl','utilization.rpt','timing.rpt','ram.rpt','synthesized.dcp','vivado.log']:
        if (t/name).exists():shutil.copyfile(t/name,out/name)
    if r.returncode or not (t/'synthesized.dcp').exists():raise RuntimeError('Synthesis failed; inspect console.log')
print('SYNTHESIS_COMPLETE',out)
