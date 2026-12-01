# LDPC Cmodel运行入口

在本目录运行。预置程序适用于Windows x64；源码构建使用GCC兼容C11编译器。

```powershell
python build.py
build/ldpc_sim.exe --help
python run.py verify --mode 9 --quant 10/8 --kernel sse2 --frames 3 --noiseless 1
python run.py sim --mode 9 --quant 9/7 --kernel portable --snrs 0,0.25,0.5,0.75,1 --frames 20000 --plot
python run.py sim --mode 9 --quant float32 --snrs 0,1,2 --frames 2000
python run.py bench --mode 9 --quant 10/8 --kernel sse2 --frames 1000 --repeats 5
```

`--mode`为Cmodel编号0～10，映射见`../03_Matrix/mode_mapping.csv`。`--quant`可选9/7、10/8和float32，定点内核可选portable或sse2；Float32使用portable。默认27轮，前20轮系数7/8，第21轮起为1；两档定点LLR尺度分别为4和8。

`verify`支持1～10帧；`--information-file`读取恰好frames×K个0/1，可含空白和UTF-8 BOM。未提供文件时生成非全零随机信息。仅允许一个`--snrs`点；无噪声用`--noiseless 1`。

结果默认保存在`results`的独立运行目录。小批量数据分别在`input/information.bits`、`input/decoder_llr.txt`、`output/encoded.bits`、`output/decoded.bits`；逐位差异为`bit_comparison.csv`，帧统计为`frames.csv`。编码、译码时间与内存分别记录。

BER只统计K个信息位，零误帧点不绘制；增益只按相邻合格原始点插值。译码计时含译码、硬判决和最终综合症，不含编码、信道、初始化及文件I/O。内存统计为分配对象和IO缓冲区，不是进程RSS。共享内存单列。

Python入口仅依赖标准库；`--plot`另需Matplotlib。无需编译器即可运行预置程序。`python build.py --portable`禁用显式SIMD；对应脚本选择为`--portable-build`。ARM等目标须使用源码重建，不可直接运行Windows x64程序。

`src/ldpc_fast/decoder_fast.h`和`src/ldpc_float/decoder_float.h`定义程序接口；`tests`与`verify.py`提供复核入口。技术说明以配套总文档为准。
