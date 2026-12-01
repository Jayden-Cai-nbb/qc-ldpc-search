`timescale 1ns/1ps
module tb_compare;
parameter MODE=0,Z=8,APP_WIDTH=9,C2V_WIDTH=7,FRAMES=12,BASE_ROWS=16;
localparam N=32*Z,K=(32-BASE_ROWS)*Z;
reg clk=0;always #10 clk=~clk;
reg rst=0,iv=0,ilast=0;reg [4:0]col=0;reg [6:0]zi=0;
reg [APP_WIDTH-1:0]inapp=0;wire ready,ov,olast;wire [APP_WIDTH-1:0]app;
reg [APP_WIDTH-1:0] inmem[0:FRAMES*N-1],hwmem[0:FRAMES*N-1],cmem[0:FRAMES*N-1];
reg infomem[0:FRAMES*K-1];
integer cycle=0,firstin,lastin,lastlayer,firstout,lastout,count,layers,lasts,frame;
integer mismatches,cappdiff,charddiff,biterrors,unknowns,fd,raw,totalerr=0,t;
ldpc_nms_nudt_top #(.APP_WIDTH(APP_WIDTH),.C2V_WIDTH(C2V_WIDTH),.MAX_ITER(27),.IDX_FILE_MERGED("H_idx_bin_merged.mem"),.SHIFT_FILE_MERGED("H_shift_bin_merged.mem")) uut
(.i_clk(clk),.i_rst_n(rst),.i_rate_mode(MODE[3:0]),.s_init_valid(iv),.m_init_ready(ready),.s_init_last(ilast),.s_init_blk_addr(col),.s_init_z_addr(zi),.s_init_app(inapp),.m_code_valid(ov),.s_code_ready(1'b1),.m_code_last(olast),.m_code_data_app(app));
always @(posedge clk)begin
 if(!rst)cycle=0;
 else begin
  cycle=cycle+1;
  if(iv&&ready)begin if(firstin<0)firstin=cycle;if(ilast)lastin=cycle;end
  if(uut.core_layer_done)layers=layers+1;
  if(uut.last_layer_done)lastlayer=cycle;
  if(ov)begin
   if(firstout<0)firstout=cycle;
   if(count>=N)begin totalerr=totalerr+1;$fatal(1,"Too many outputs");end
   if(^app===1'bx)unknowns=unknowns+1;
   if(app!==hwmem[frame*N+count])mismatches=mismatches+1;
   if(app!==cmem[frame*N+count])cappdiff=cappdiff+1;
   if(($signed(app)<=0)!=($signed(cmem[frame*N+count])<=0))charddiff=charddiff+1;
   if(count<K && (($signed(app)<=0)!=infomem[frame*K+count]))biterrors=biterrors+1;
   $fwrite(raw,"%0d,%0d,%0d\n",frame,count,$signed(app));
   count=count+1;if(olast)begin lasts=lasts+1;lastout=cycle;end
  end
  if(firstin>=0 && cycle-firstin>2000000)$fatal(1,"Timeout");
 end
end
initial begin
 $readmemh("input.mem",inmem);$readmemh("expected_hw.mem",hwmem);$readmemh("expected_c.mem",cmem);$readmemh("information.mem",infomem);
 fd=$fopen("rtl_metrics.csv","w");raw=$fopen("rtl_app.csv","w");
 $fwrite(fd,"frame,n,app_bits,core_cycles,last_input_to_last_output,first_input_to_last_output,outputs,layers,lasts,oracle_mismatches,c_app_differences,c_hard_differences,information_bit_errors,unknowns\n");
 $fwrite(raw,"frame,index,app\n");
 for(frame=0;frame<FRAMES;frame=frame+1)begin
  @(negedge clk);rst=0;iv=0;ilast=0;firstin=-1;lastin=-1;lastlayer=-1;firstout=-1;lastout=-1;count=0;layers=0;lasts=0;mismatches=0;cappdiff=0;charddiff=0;biterrors=0;unknowns=0;
  repeat(8)@(negedge clk);rst=1;repeat(4)@(negedge clk);
  for(t=0;t<N;t=t+1)begin
   @(negedge clk);iv=1;col=t/Z;zi=t%Z;ilast=(t==N-1);inapp=inmem[frame*N+t];
   @(posedge clk);while(!ready)@(posedge clk);
  end
  @(negedge clk);iv=0;ilast=0;
  wait(lastout>=0);repeat(4)@(negedge clk);
  $fwrite(fd,"%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d,%0d\n",frame,N,APP_WIDTH,lastlayer-lastin,lastout-lastin,lastout-firstin,count,layers,lasts,mismatches,cappdiff,charddiff,biterrors,unknowns);
  if(mismatches || unknowns || count!=N || layers!=BASE_ROWS*27 || lasts!=1)totalerr=totalerr+1;
 end
 $fclose(fd);$fclose(raw);$display("RTL_COMPARE_COMPLETE frames=%0d errors=%0d",FRAMES,totalerr);
 if(totalerr)$fatal(1,"Numerical or protocol mismatches");
 $finish;
end
endmodule
