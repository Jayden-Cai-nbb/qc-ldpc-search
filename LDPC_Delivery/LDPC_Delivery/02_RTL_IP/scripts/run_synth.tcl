set script_dir [file normalize [file dirname [info script]]]
set rtl_dir [file normalize [file join $script_dir .. rtl]]
set report_dir [file normalize [file join $script_dir .. .. 04_结果 02_RTL综合 Tcl复现输出]]
file mkdir $report_dir
set app_width 10
if {[llength $argv] > 0} {set app_width [lindex $argv 0]}
if {$app_width ni {9 10}} {error "APP width must be 9 or 10"}
set c2v_width [expr {$app_width - 2}]
cd $rtl_dir
foreach src {ram.v rom.v tdp_bram.v cnu_scan.v cnu_wb.v ldpc_nms_core.v ldpc_nms_nudt_top.v} {read_verilog [file join $rtl_dir $src]}
synth_design -top ldpc_nms_nudt_top -part xc7vx690tffg1761-2 -directive AreaOptimized_high -generic [list APP_WIDTH=$app_width C2V_WIDTH=$c2v_width MAX_ITER=27]
create_clock -name i_clk -period 20 [get_ports i_clk]
report_utilization -file [file join $report_dir utilization.rpt]
report_timing_summary -file [file join $report_dir timing.rpt]
puts SYNTHESIS_COMPLETE
