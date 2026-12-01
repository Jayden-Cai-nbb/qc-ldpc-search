param([string]$Vivado="D:\Xilinx\Vivado\2019.1\bin\vivado.bat",[string]$Quant="10/8")
& python (Join-Path $PSScriptRoot "synthesize.py") --vivado $Vivado --quant $Quant
if ($LASTEXITCODE -ne 0) { throw "RTL synthesis failed" }
