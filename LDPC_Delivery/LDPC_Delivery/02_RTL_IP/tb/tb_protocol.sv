`timescale 1ns/1ps
module protocol_tb;
parameter AW=10,CW=8,FRAMES=13;
reg clk=0;always #10 clk=~clk;
reg rst=0,iv=0,ilast=0,oready=0,recording=0;reg [3:0]mode=0;
reg [4:0]col=0;reg [6:0]zi=0;reg [AW-1:0]inapp=0;
wire ready,ov,olast;wire [AW-1:0]app;
reg [AW-1:0]inputs[0:FRAMES*4096-1],expected[0:FRAMES*4096-1];reg [31:0]meta[0:FRAMES*4-1];
integer frame,n,z,rows,cycle=0,outputs=0,lasts=0,layers=0,errors=0,finished=0,t,expected_norm,x,lim;
reg held=0;reg [AW-1:0]heldapp;reg heldlast;
ldpc_nms_nudt_top #(.APP_WIDTH(AW),.C2V_WIDTH(CW),.IDX_FILE_MERGED("H_idx_bin_merged.mem"),.SHIFT_FILE_MERGED("H_shift_bin_merged.mem")) dut
(.i_clk(clk),.i_rst_n(rst),.i_rate_mode(mode),.s_init_valid(iv),.m_init_ready(ready),.s_init_last(ilast),.s_init_blk_addr(col),.s_init_z_addr(zi),.s_init_app(inapp),.m_code_valid(ov),.s_code_ready(oready),.m_code_last(olast),.m_code_data_app(app));
always @(negedge clk)oready<=rst && ((cycle%7)<4);
always @(posedge clk)begin
 if(!rst)begin held=0;end
 else begin
  cycle=cycle+1;
  if(held && (!ov || app!==heldapp || olast!==heldlast))$fatal(1,"Output changed during backpressure");
  held=ov&&!oready;heldapp=app;heldlast=olast;
  if(recording)begin
   if(dut.core_layer_done)layers=layers+1;
   if(ov&&oready)begin
    if(outputs>=n || app!==expected[frame*4096+outputs])begin errors=errors+1;$display("APP mismatch frame=%0d pos=%0d",frame,outputs);end
    outputs=outputs+1;
    if(olast)begin lasts=lasts+1;finished=1;end
   end
  end
  if(cycle>15000000)$fatal(1,"Protocol timeout");
 end
end
task reset_core;begin
 @(negedge clk);rst=0;iv=0;ilast=0;recording=0;
 repeat(4)@(negedge clk);rst=1;repeat(3)@(negedge clk);
end endtask
task feed(input integer count,input integer gaps);integer j;begin
 for(j=0;j<count;j=j+1)begin
  if(gaps && j%11==5)begin @(negedge clk);iv=0;repeat(2)@(negedge clk);end
  @(negedge clk);iv=1;col=j/z;zi=j%z;ilast=(j==n-1);inapp=inputs[frame*4096+j];
  @(posedge clk);while(!ready)@(posedge clk);
 end
 @(negedge clk);iv=0;ilast=0;
end endtask
initial begin
 $readmemh("input.mem",inputs);$readmemh("expected.mem",expected);$readmemh("metadata.mem",meta);
 // Exhaustive local arithmetic checks, including the exact negative minimum.
 lim=(1<<(AW-1))-1;
 for(x=-(1<<AW);x<(1<<AW);x=x+1)begin
  expected_norm=x>lim?lim:x< -lim?-lim:x;
  if($signed(dut.u_core.f_sat_signed_app(x))!=expected_norm)$fatal(1,"APP saturation mismatch");
  if($signed(dut.u_core.f_sat_signed_v2c(x))!=expected_norm)$fatal(1,"V2C saturation mismatch");
 end
 for(x=0;x<=lim;x=x+1)begin
  expected_norm=(x*7)>>3;if(expected_norm>((1<<(CW-1))-1))expected_norm=(1<<(CW-1))-1;
  if(dut.u_core.f_norm_mag_nms_adapt(x,19)!=expected_norm)$fatal(1,"7/8 mismatch");
  expected_norm=x;if(expected_norm>((1<<(CW-1))-1))expected_norm=(1<<(CW-1))-1;
  if(dut.u_core.f_norm_mag_nms_adapt(x,20)!=expected_norm)$fatal(1,"alpha=1 mismatch");
 end
 reset_core();
 for(frame=0;frame<FRAMES;frame=frame+1)begin
  @(negedge clk);mode=meta[frame*4];n=meta[frame*4+1];z=meta[frame*4+2];rows=meta[frame*4+3];recording=0;
  if(frame%4==1)begin feed(n/3,1);reset_core();end
  if(frame%4==2)begin feed(n,0);repeat(200)@(negedge clk);reset_core();end
  if(frame%4==3)reset_core();
  @(negedge clk);outputs=0;lasts=0;layers=0;finished=0;recording=1;
  feed(n,1);wait(finished);repeat(3)@(negedge clk);recording=0;
  if(outputs!=n||lasts!=1||layers!=rows*27)$fatal(1,"Protocol counts differ");
  $display("PROTOCOL_FRAME_PASS frame=%0d mode=%0d",frame,mode);
 end
 if(errors)$fatal(1,"APP errors");$display("PROTOCOL_COMPLETE frames=%0d errors=0",FRAMES);$finish;
end
endmodule
