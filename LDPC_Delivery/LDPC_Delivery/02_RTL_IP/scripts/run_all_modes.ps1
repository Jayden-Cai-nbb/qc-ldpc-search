param([string]$ModelSimBin="D:\modeltech64_2020.4\win64")
& python (Join-Path $PSScriptRoot "verify.py") --tool-dir $ModelSimBin
if ($LASTEXITCODE -ne 0) { throw "RTL verification failed" }
