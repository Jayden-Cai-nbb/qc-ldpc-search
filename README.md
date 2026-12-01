# QC-LDPC matrix construction and search

基于差分进化的低码率非规则 QC-LDPC 构造工程，覆盖原模图优化、QC移位初始化与模拟退火、具体矩阵定点反馈搜索和冻结后的独立验收。

本仓库提供工程源码、构建脚本、运行配置和11模式输入矩阵。新运行的输出写入本地 runs/ 或 experiments/，由 .gitignore 排除。Python测试代码随源码保留。

```mermaid
flowchart LR
  P[模式与结构约束] --> D[度参数 DE]
  D --> B[H2 模板与 H1 贪心放边]
  B --> Q[基矩阵代理评价]
  Q --> D
  Q --> L[QC 贪心移位与模拟退火]
  L --> I[筛查并登记为种子]
  I --> M[森林坐标 DE 与局部变更]
  M --> C[结构检查与归一化去重]
  C --> F[系统编码 AWGN 定点 NMS]
  F --> S[信息 BER 粗筛与精筛]
  S --> M
  S --> V[冻结候选与独立验收]
  V --> O[指数矩阵输出]
```

## 文件入口

| 文件 | 功能 |
|---|---|
| family_pipeline.py | 连续度参数DE、PEXIT代理、短环/ACE/EMD评价、lift_greedy_sa()及生成入口 |
| ldpc_family/search_scoring.py | H1逐列贪心放边、参数映射和基矩阵评分 |
| ldpc_family/h2_generators.py | H2模板、三角结构和基图检查 |
| ldpc_family/search_pipeline.py | 生成/提升调度、每模式预算、矩阵输出 |
| ldpc_family/mode_settings.py、profiles.py | K/N/Z、度数、边数及搜索分支 |
| scripts/search_matrix_gain.py、ldpc_family/matrix_search.py | 同支撑森林坐标DE、局部结构/移位变更和种群控制 |
| ldpc_family/search_evaluation.py、search_precision.py | 实际矩阵定点测量、缓存、粗筛及目标附近精筛 |
| ldpc_family/k256_policy.py、extension_search.py、search_resume.py | 精英、同边数、受限谱、训练风险与恢复策略 |
| scripts/validate_search_frontier.py | 冻结入围者，再按独立随机流验证 |
| ldpc_family/paired_evaluation.py、paired_tail.py、tail_protocol.py、search_validation.py | 成对采样、尾部约束与统计接受规则 |
| LDPC_Delivery/LDPC_Delivery/01_Cmodel/src | 系统编码、BPSK/AWGN、量化和参考/快核/浮点译码 |
| LDPC_Delivery/LDPC_Delivery/02_RTL_IP | RTL、输入ROM、测试平台及综合脚本 |
| LDPC_Delivery/LDPC_Delivery/03_Matrix | 11套输入指数表和模式映射 |
| external_tools | PEG、第三方SA、EMD源码及AFF3CT子模块 |

主线的 H1 构造按行对碰撞与行负载贪心放边。经典PEG的BFS实现位于 external_tools/classic-PEG-/。主线移位优化实际调用 family_pipeline.py 中的 lift_greedy_sa()。第一段按基矩阵代理评分优化度参数，第二段按定点信息BER更新具体矩阵种群。

## 安装与构建

主要执行环境为 Python 3.10+、NumPy、SciPy 和支持 C11/C++17 的 GCC/G++。Windows 可使用 MSYS2 UCRT64 工具链。

```sh
python -m pip install -r requirements.txt
python -B tools/setup_local.py --emd
python -B tools/verify_package.py
```

setup_local.py 从源码构建交付C核和成对采样器，以小帧数比对原/成对计数，在本地产生采样器所需的验证元数据，并将 baseline/config.json 的可执行路径与SHA绑定到本机构建。数值参数保持10/8主评、9/7可选复核，固定27轮，前20轮归一化7/8、后7轮1，关闭提前终止。生成的程序和检查记录在忽略目录中。

## 从基图构造到定点搜索

以下为功能演示预算，正式性能实验应另行固定样本和停止规则。所有命令在仓库根执行。

```sh
python -B family_pipeline.py search --out-root runs/base_demo --modes 1 --num-base 8 --de-population 12 --de-generations 3 --local-steps 8 --refine-keep 8 --lift-top 4 --lift-retries 80 --sa-steps 100 --keep-candidates 4
python -B tools/import_qc_seeds.py --mode 1 --run runs/base_demo --out runs/mode1_seeds --edge-band 86,94
python -B scripts/search_matrix_gain.py --mode 1 --out runs/concrete_demo --hours 0.05 --workers 2 --training-only --seed-dir runs/mode1_seeds --edge-band 86,94 --initial 32 --population 16 --offspring 16
```

import_qc_seeds.py 检查提升输出是否满足具体矩阵搜索的边数、行列重、三角和四环约束，随后登记可用种子。提供的 fresh_modes 配置删除了依赖历史验证记录的 development_exclusions 字段，以新训练开始。可按需要在搜索参数中增加 --selection-profile search_profiles/fresh_modes/mode1.json、--tail-paired-exe tools/samplers/joint_tail/ldpc_tail_sampler.exe 和 --ufe-margin 1.0。非Windows使用本机构建的无扩展名采样器路径。

独立验收用 scripts/validate_search_frontier.py，参数包括 --search-run、--out、--deadline、--paired-exe、--max-frames、--looks 等。先查看 --help，预先指定量化范围和尾部条件。验收读取新训练输出；入围矩阵冻结后才生成正式采样流。

单独仿真可使用：

```sh
python -B tools/simulate.py --mode 1 --quant 10/8 --snrs 0 --frames 3 --verify --noiseless --out runs/noiseless_demo
python -B -m unittest discover -s scripts -p 'test_*.py'
```

## 可选AFF3CT浮点诊断

```sh
git submodule update --init --recursive external_tools/aff3ct
cmake -S external_tools/aff3ct -B external_tools/aff3ct/build -DCMAKE_BUILD_TYPE=Release
cmake --build external_tools/aff3ct/build --config Release
```

AFF3CT入口位于 ldpc_family/runners.py。检查工具定位所需的 external_tools/aff3ct/build/bin/aff3ct-4.2.1.exe 路径与本机构建输出；可执行文件名随构建版本和平台而变，按输出设置对应路径。项目固定点反馈由自己的C核执行。

## 源码导出的适配

- 增加 tools/setup_local.py，使源码仓库可以本机构建并生成所需运行身份。
- 增加 tools/import_qc_seeds.py，将通用提升输出登记为具体搜索种子。
- tools/verify_package.py 的完整性范围改为本仓库所提供的源代码与输入矩阵，原实验和交付结果的记录不在该范围。
- search_profiles/fresh_modes/保留原数值条件，并移除依赖历史开发否决清单的路径。
- C模型的模式元数据哈希与随附11套输入矩阵同步。
- EMD第三方源码做包含路径、头文件及类型声明的编译兼容适配，修改范围见许可说明。

第三方许可及来源见 THIRD_PARTY_NOTICES.md，各目录保留原许可证和文件头。
