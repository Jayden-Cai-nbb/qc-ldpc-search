# LDPC RTL入口

顶层为 `rtl/ldpc_nms_nudt_top.v`，默认27轮。APP_WIDTH/C2V_WIDTH支持9/7、10/8，前20轮归一化系数7/8，第21轮起为1。

输入与输出采用valid/ready握手，支持输入间断和输出背压。输出为N个有符号APP，硬判决须采用APP≤0判1；计算信息位BER时只比较前K项。

所有矩阵与ROM采用本包配套文件。mode0为94个非零块，mode1为93个非零块；编号与信息长度见 `../03_Matrix/mode_mapping.csv`。

运行 `python scripts/verify.py` 复核全部11模式、两档量化的完整APP；可加 `--mode 0 --quant 9/7` 单独运行。需要ModelSim/Questa，可通过 `--tool-dir` 指定工具目录。

运行 `python scripts/synthesize.py --quant 10/8` 执行Virtex-7、50MHz综合；通过 `--vivado` 指定Vivado程序。需要Python3与有效Vivado许可证。脚本使用临时英文路径编译，结果写入交付结果目录中的复现输出，不覆盖原始验收报告。

数值与接口细节见 `数值与接口约定.txt`。资源、周期和验证结果见 `../04_结果`。本包包含RTL仿真和综合依据，不将综合结果作为布局布线或实物验收结果。
