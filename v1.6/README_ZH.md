# 孟德尔错配矩阵分析系统（MMMAS）

[![Python Version](https://img.shields.io/badge/python-3.8%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

[English](README.md) | 中文

> **版本化目录**：本 `v1.6/` 子目录仅包含 MMMAS v1.6。上级目录保留 v1.5.0 稳定版原样不动，以保证可复现性。

## 简介

MMMAS（Mendelian Mismatch Matrix Analysis System，孟德尔错配矩阵分析系统）是基于布尔孟德尔排除原理的种质预筛查工具。其核心创新是将成对排除逻辑扩展为 N×N 对称错配矩阵，提出 Mmin（最小错配数）、Mavg（平均错配数）、Mzmp（零错配伙伴数）三个关键指标，构建孟德尔穷举分级（MES）框架，用于重复检测、系谱验证、层级评价、种质挖掘和遗传兼容性分析。系统不依赖任何先验遗传模型，仅基于孟德尔分离定律推导的布尔排除逻辑，保证结果客观、可复现。计算复杂度为 O(N²L)（N = 材料数，L = 标记位点数），适用于种质收集品的快速预筛查。当前版本针对 SSR 标记优化，SNP 支持将在后续版本加入。

**v1.6 新增**：在错配矩阵之外，系统现同时输出全库 **N×N 等位基因共享率矩阵**（`MMM_AlleleShare_Matrix.csv`）与 **AlleleShare 分布频率报告**（`MMM_AlleleShare_Frequency_Report.csv`，按 Mmn 类分层统计并汇总关键解释带）。所有 MMM 核心指标仍全部由错配矩阵派生；AlleleShare 输出保持注释层定位。

---

## 核心概念与术语

### 基本指标

| 缩写 | 全称 | 定义 |
|---|---|---|
| MMM | 孟德尔错配矩阵 | N×N 矩阵，元素 M[i,j] 为材料 i 与 j 之间的孟德尔错配位点数（即孟德尔不相容位点数） |
| Mmn | 孟德尔错配数 | 两个特定材料之间的错配位点数（即不相容位点数） |
| Mmin | 孟德尔最小错配数 | 某材料在所有成对比较中的最小错配值 |
| Mmax | 孟德尔最大错配数 | 某材料在所有成对比较中的最大错配值 |
| Mavg | 孟德尔平均错配数 | 某材料在所有成对比较中的平均错配值 |
| Mzmp | 孟德尔零错配伙伴数 | 与某材料零错配（Mmn=0）的其他材料数量 |
| Mmmd | 孟德尔错配模式重复 | 零错配对是否为完全重复（1=重复，0=非重复） |
| SharedLoci | 共享有效位点数 | 一对材料双方均有分型（非缺失）的位点数，与 Mmn 的有效位点口径一致 |
| AlleleShare | 等位基因共享率 | 各共享位点上含重复的共享等位基因数之和 ÷（2 × SharedLoci），保留 4 位小数（v1.5.0+ 成对注释列；v1.6+ 同时提供全库 N×N 矩阵） |
| AS 矩阵 | AlleleShare 矩阵 | N×N 对称矩阵，元素 AS(i,j) 按上式定义；对角线为 NA（v1.6+） |
| L | 孟德尔有效位点矩阵 | N×N 矩阵，记录每对材料可有效比较的位点数 |
| MMR | 孟德尔错配率矩阵 | N×N 矩阵，记录每对材料的孟德尔错配率（Mmn/L） |

### 分级体系

| 缩写 | 全称 | 定义 |
|---|---|---|
| MES | 孟德尔穷举分级 | 基于 Mmin 的种质分级体系 |
| Dk | 差级 k | Mmin = k 的材料集合 |
| Ck | 累级 k | Mmin ≥ k 的材料集合 |
| MGI | 孟德尔等级间隙指数 | 空 Dk 等级数占总等级数的比例 |

---

## 安装与运行环境

### 系统要求

| 项目 | 要求 |
|---|---|
| Python | ≥ 3.8 |
| 操作系统 | Windows / macOS / Linux |
| 内存 | ≥ 4GB（推荐 8GB 以上） |

### 依赖

```bash
pip install numpy>=1.20.0 pandas>=1.3.0 matplotlib networkx psutil
```

### 安装

解压后直接在该目录运行：

```bash
python MMMAS_v1.6.py
```

---

## 快速开始

### 方式一：图形界面（推荐初学者）

无参数运行自动启动 GUI：

```bash
python MMMAS_v1.6.py
```

操作步骤：

1. 点击"浏览"选择输入 CSV 文件
2. 选择输出目录（默认 `./MMM_Output/`）
3. 选择标记类型（可选，默认自动检测）
4. 设置高级选项（可选）
5. 点击"开始分析"
6. 查看进度与结果

### 方式二：命令行模式

#### 基本用法

```bash
python MMMAS_v1.6.py -i <输入文件> -o <输出目录> [选项]
```

#### 常用示例

```bash
# 基本用法
python MMMAS_v1.6.py -i apple_genotype.csv -o ./apple_results/

# 指定 SNP 数据
python MMMAS_v1.6.py -i snp_data.csv -m SNP -o ./snp_results/

# 大规模数据（>1000 份）
python MMMAS_v1.6.py -i large_dataset.csv -o ./large_results/ -cs 500

# 英文界面
python MMMAS_v1.6.py -i data.csv -o ./results/ -l en
```

### 命令行参数

| 参数 | 简写 | 说明 | 默认值 |
|---|---|---|---|
| `--input` | `-i` | 输入基因型数据文件（CSV） | 必填 |
| `--output` | `-o` | 输出目录 | `./MMM_Output/` |
| `--marker-type` | `-m` | 标记类型（SSR/SNP） | 自动检测 |
| `--no-grading` | `-ng` | 关闭自动分级 | 关闭 |
| `--no-checkpoint` | `-nc` | 关闭检查点 | 关闭 |
| `--no-multithreading` | `-nm` | 关闭多线程 | 关闭 |
| `--chunk-size` | `-cs` | 分块大小 | 500 |
| `--engine` | `-e` | 计算引擎（auto/batch）；样本数 > 20000 时 auto 自动启用批量模式 | auto |
| `--sparse-threshold` | - | 批量模式稀疏兴趣对阈值 Mmn≤T | 2 |
| `--batch-block` | - | 批量模式分块大小（控制内存；v1.6.1 起再按位点数自动收缩） | 1024 |
| `--jobs` | - | 批量模式并行进程数 | CPU 核数 |
| `--min-valid-loci-ratio` | - | 每样本有效分型位点比例下限（0-1）。低于阈值的样本在 Phase 2 后输出警告级 QC 提示；**不自动剔除样本**，核心 Mmn 计算保持无参数确定性。设为 0 关闭该检查 | 0.8 |
| `--language` | `-l` | 界面语言（zh/en） | zh |
| `--version` | `-v` | 显示版本信息 | - |

### 万份级批量模式（国家种质库规模：数万份~数十万份）

当样本数超过 20,000（或显式 `-e batch`）时，MMMAS 启用**批量分块引擎**，不落全 N×N 矩阵，
内存占用 O(N×L + B²×L)，与 N² 无关。三步流水线：

1. **S1 精确基因型去重**：哈希合并完全相同基因型（种质库克隆系普遍，可大幅缩减计算量）；
2. **S2 块间向量化配对**（多进程）：逐行累加 Mmn 直方图（含组倍数加权，保证与全矩阵引擎逐位一致），
   同时抽取 Mmn≤T 的稀疏兴趣对（候选重复/近重复/亲子对）；
3. **S3 无损派生**：由"行直方图 + 稀疏对"推导 Mmin(=Dk级)/Mmax/Mavg/Mzmp/Ck累级/Dk差级/MGI，
   与全矩阵引擎口径完全一致（已在苹果 1085、樱桃 383、河南梨 199 上逐样本校验零差异）。

输出文件：

| 文件 | 内容 |
|---|---|
| `MMM_Batch_RowStats.csv` | 每样本 Mmin/Dk级、Mmax、Mavg、Mzmp、去重组大小、C_k 伙伴累计 |
| `MMM_Batch_SparsePairs.csv` | Mmn≤T 稀疏对（含 SharedLoci、AlleleShare、Mmmd） |
| `MMM_Batch_Duplicate_Groups.csv` | 精确重复组（代表样本 + 全部成员） |
| `MMM_Batch_Grading_Summary.csv` | Dk/Ck 分级汇总 |
| `MMM_Batch_Summary.txt` | N、唯一基因型数、D0、MGI、耗时等摘要 |

```bash
# 5 万份 SSR 批量预筛（16 进程）
python MMMAS_v1.6.py -i germplasm_50000.csv -o ./out_50k -e batch --jobs 16
# 调整稀疏对阈值（如需纳入 Mmn<=3 的候选）
python MMMAS_v1.6.py -i big.csv -o ./out -e batch --sparse-threshold 3
```

**结果定位**：批量模式输出为候选指示，需系谱/表型确认，并建议用 SNP+似然法进入下一步验证（两步工作流）。

**批量模式 Mmmd 判据（与全矩阵引擎不同，务必注意）**

| 引擎 | Mmmd=1 判据 | 覆盖范围 |
|---|---|---|
| 全矩阵引擎 | 两个材料的**错配矩阵行指纹完全一致**（对所有其他材料逐列同值，忽略 i/j 自身列） | 全部 N×N 对 |
| 批量引擎 | 两个材料的**基因型向量完全一致**（缺失模式相同 且 有效位点无序等位相同） | 仅唯一基因型代表之间的稀疏对 |

批量引擎的判据是全矩阵引擎判据的**严格更窄充分条件**：错配行指纹一致但基因型未全同的对
（例如互补缺失：一方在位点 1 缺失、另一方在位点 2 缺失，二者对第三方的错配数仍逐列相同），
在全矩阵引擎记 **Mmmd=1**、在批量引擎记 **Mmmd=0**。两者不等价，跨引擎比较 Mmmd 计数时须注意此差异。
此外，批量引擎对**精确重复组内的对**做了基因型折叠，这些对不出现在 `MMM_Batch_SparsePairs.csv` 中，
而是汇总在 `MMM_Batch_Duplicate_Groups.csv`；因此批量模式的"Mmmd=1 稀疏对计数"天然少于全矩阵模式。

**v1.6.1 块尺寸自适应**：批量引擎块内数组形状为 (chunk × blk × L)，内存 O(chunk·blk·L)。
默认 chunk=blk=1024 时，L=5000 的单个布尔数组即约 5 GB，易触发 OOM。v1.6.1 起按
"单元格预算"（每数组 64M 元素 ≈ 64 MB）自动收缩块尺寸并打印提示；`--batch-block` 仍是上限值。

---

## 输入数据格式

MMMAS 支持以下输入格式，均可自动识别：

### 格式 A：双列等位基因格式（推荐）

```csv
SampleID,Locus1_1,Locus1_2,Locus2_1,Locus2_2,...
Sample1,100,102,150,154,...
Sample2,100,104,150,150,...
```

### 格式 B：单列基因型格式

```csv
SampleID,Locus1,Locus2,Locus3,...
Sample1,100/102,150/154,200/204,...
Sample2,100/104,150/150,200/202,...
```

### 格式 C：SSR 原始数据格式（双表头）

```csv
SampleID,Locus1,Locus1,Locus2,Locus2,...
,Allele1,Allele2,Allele1,Allele2,...
Sample1,100,102,150,154,...
Sample2,100,104,150,150,...
```

### 格式 D：SNP 转置格式

```csv
SampleID,Sample1,Sample2,Sample3,...
Marker1,AA,AT,TT,...
Marker2,CC,CG,GG,...
```

### SNP 0/1/2 编码格式

```csv
SampleID,SNP1,SNP2,SNP3,...
Sample1,0,1,2
Sample2,1,2,0
```

### 数据要求

| 项目 | 要求 |
|---|---|
| 材料数 | ≥ 2 |
| 位点数 | ≥ 5（推荐 ≥ 11） |
| 缺失数据 | SSR 标记：允许缺失，可用以下形式表示：空值（None/''）、na/nan/NA/NaN、null/NULL、0、./.、-、.、-9、-1、000、999、9999。缺失位点不计入有效比较位点数（Lij），也不计入错配数。SNP 标记（0/1/2 编码）：允许缺失，可用以下形式表示：空值（None/''）、na/nan/NA/NaN、null/NULL、./.、-、.、-9、-1、000、999、9999。注意：0 是有效基因型（纯合参考等位基因），不能用作缺失指示符。缺失位点同样不计入有效比较位点数。 |
| 编码 | SSR/SNP 自动检测 |

---

## 输出文件

运行完成后，输出目录包含以下文件：

### 核心矩阵文件

| 文件名 | 说明 |
|---|---|
| `MMM_Matrix.csv` | N×N 对称矩阵，记录材料 i 与 j 之间的孟德尔错配位点数（即孟德尔不相容位点数）；对角线为 NA |
| `MMM_Effective_Loci_Matrix.csv` | N×N 矩阵，记录每对材料可有效比较的位点数 |
| `MMM_Mmr_Matrix.csv` | N×N 矩阵，记录每对材料的孟德尔错配率（Mmn/L） |
| `MMM_AlleleShare_Matrix.csv` | N×N 对称 AlleleShare 矩阵，AS(i,j)=多重集共享等位基因数（每位点 0–2）÷（2 × SharedLoci）；指纹完全一致=1.0000；对角线为 NA（v1.6+） |

### 分级文件

| 文件名 | 说明 |
|---|---|
| `MMM_basic.csv` | 每材料基础指标：Mmin、Dk 级别、Mmax、Mavg、Mzmp、Mzmp list. |
| `MMM_Grading_Summary.csv` | 各 Dk/Ck 等级的材料数、占比及成员列表 |

### 零错配与重复文件

| 文件名 | 说明 |
|---|---|
| `MMM_Zero_Mismatch_Pairs.csv` | 零错配对及 Mmmd 标记；自 v1.5.0 起每对附带 `SharedLoci` 与 `AlleleShare` 注释列 |
| `MMM_Duplicate_Samples.csv` | 仅含 Mmmd=1 的记录 |
| `MMM_Duplicate_Groups.csv` | 经并查集合并的重复材料组 |
| `MMM_only_data.csv` | 去除重复后的基因型数据 |

### 频率统计文件

| 文件名 | 说明 |
|---|---|
| `MMM_Mnp_Mismatch_Pairs.csv` | 错配数 0~2 的材料对列表；自 v1.5.0 起每对附带 `SharedLoci` 与 `AlleleShare` 注释列 |
| `MMM_frequency.csv` | Mmn、Mmin、Mzmp、Mavg 的频率分布 |
| `MMM_AlleleShare_Frequency_Report.csv` | 三段式 AlleleShare 报告（v1.6+）：`AS_Distribution`——全库成对 AS 的 0.05 步长分箱频率与累计百分比；`AS_by_Mmn_Class`——按 Mmn 类（0 / 1 / 2 / 3–4 / ≥5）分层的 AS 均值/中位数/四分位/极值（**报告分层，非判定分档**——判定仅一条规则：Mmn≥2 否定记录亲子关系）；`Key_Bands`——下文各关键解释带的材料对计数 |

### 报告文件

| 文件名 | 说明 |
|---|---|
| `MMM_Analytical_Report.csv` | 包含运行参数、验证结果、分级概要的表格报告 |
| `MMM_Build_Report.txt` | 包含耗时、各阶段计时、输出文件列表及说明的文本报告 |
| `MMM_MGI.txt` | 孟德尔等级间隙指数、Max Mmin、总材料数、空 Dk 等级数、Dk 总等级数 |

---

## 核心模块架构

```
MMMAS.py
├── MMMConfig              # 配置管理
├── MMMResults             # 结果容器
├── DataStructureDetector  # 数据格式自动识别
├── MarkerTypeDetector     # 标记类型自动识别
├── GenotypeProcessor      # 基因型数组构建
├── MismatchCalculator     # 错配计算（标准/向量化）
├── ParallelMMMCalculator  # 并行错配计算
├── MMMValidator           # 矩阵合规性验证
├── DkClassifier           # MES 分级计算
├── GradingAnalyzer        # 分级分析（重复检测等）
├── ReportGenerator        # 报告生成
└── MMMWorkflow            # 统一工作流编排
```

工作流程：

```
输入 CSV → 格式识别 → 基因型数组构建 → 错配矩阵计算 → 矩阵验证 → Dk 分级 → 零错配检测 → 报告生成
```

---

## 算法原理

### 孟德尔错配判定（孟德尔不相容判定）

对于两个二倍体基因型 `(a,b)` 和 `(c,d)`：

- 相容（M=0）：两个基因型共享至少一个等位基因
- 错配（M=1，即不相容）：两个基因型无共享等位基因

形式化表达：

- 相容条件：`{a,b} ∩ {c,d} ≠ ∅`
- 错配条件（即不相容条件）：`{a,b} ∩ {c,d} = ∅`

### 错配数计算

对于材料 i 和 j，错配数 M[i,j] 为所有有效位点上孟德尔错配判定之和：

```
M[i,j] = Σ(Incompatible(G[i,l], G[j,l]))  对所有有效位点 l
```

其中 `Incompatible()` 在错配（不相容）时返回 1，相容时返回 0。

### MES 分级算法

- 计算每材料的 Mmin（行最小值，不含对角线）
- `Dk = {材料 | Mmin = k}`
- `Ck = {材料 | Mmin ≥ k}`
- `MGI = 空 Dk 等级数 / (最大 Mmin + 1)`

### 重复检测算法

1. 找出所有 Mmn=0 的材料对
2. 对每个零错配对，比较两者与所有第三方材料的错配轮廓
3. 若两个材料与所有其他材料的错配轮廓完全一致 → Mmmd=1（重复）
4. 用并查集将重复对合并为重复组

### 等位基因共享注释指标（v1.5.0+）

自 v1.5.0 起，两个成对输出文件（`MMM_Zero_Mismatch_Pairs.csv`、`MMM_Mnp_Mismatch_Pairs.csv`）各增加两列，直接从基因型矩阵计算：

- **SharedLoci**：双方均有分型（非缺失）的位点数，采用与 Mmn 相同的有效位点规则（任一方缺失即跳过该位点）。
- **AlleleShare**：这些 SharedLoci 位点上的等位基因共享比例，每个位点按多重集交计数共享等位基因（0–2 个），除以 `2 × SharedLoci`，保留 4 位小数。基因型完全相同的材料对 AlleleShare = 1.0000。

AlleleShare 把二元的 Mmn 判定转化为连续的关系刻度。经验解读指南（SSR 种质面板）：

| 模式 | 提示的关系类别 |
|---|---|
| AlleleShare = 1.0000（且 SharedLoci 覆盖全部位点） | 基因型完全一致；与 Mmmd=1 完全重复高度重合（须结合 Mmmd 核对） |
| AlleleShare ≥ 0.85（Mmn=0） | 高同型比例——近重复 / 同物异名或芽变候选，优先人工核验 |
| AlleleShare 0.65–0.85（Mmn=0） | 中等同型比例——只描述同型程度，**不作亲缘类别断言** |
| AlleleShare < 0.65（Mmn=0） | 低同型比例，以 IBS1 共享为主 |
| Mmn=1–2 | 单位点 / 双位点零共享——**全量复核（不以 AS 截断）**；SSR 面板中此类对常提示空等位基因、等位基因分档误差或单步突变 |

**恒等式与方向性提醒**：多重集定义给出 **AS = 0.5 + (I − Mmn)/(2L)**（I=基因型完全相同位点数），故 Mmn=0 ⇒ AS∈[0.5,1]、IBS2 = 2·AS−1。真亲子对每位点共享 1–2 个等位基因，理论期望 E[AS] = 0.5 + 0.5·Σp² > 0.5；因此 **AS≈0.50 不是亲子信号**，旧版"0.45≤AS≤0.55 亲子构型带"方向相反、已废止。

**文献验证案例（甜樱桃，13 个 SSR，Stella 家系）**：'Sumste' 为文献记录的杂交后代（Stella × Summit，Summerland，1973 年杂交，选种编号 13S-5-22）。输出中 Summit × Sumste 为 Mmn=0 / AlleleShare=0.8077；'Lapins'（Van × Stella）与两个登记亲本均为 Mmn=0（与 Van 的 AS 为 0.7308，与 Stella 为 0.6923）；半同胞对 Lapins × Sumste 的 AS 达 0.8846；收集品中唯一的 Mmmd=1 完全重复对 AlleleShare 恰为 1.0000。唯一出现单元点例外的登记亲子对（Stella × Sumste，Mmn=1）正是 Mmn=1 箱全量复核应标记人工核对的条目。

**边界说明**：AlleleShare 是状态相同（IBS）共享比例，而非同源相同（IBD）亲缘系数。高 AlleleShare 提示近缘，但单独不能证明重复；重复判定以 Mmmd=1 为准——AS=1.0000 且 SharedLoci 覆盖全部位点时与基因型完全重复重合；Mmmd=1 但 AS<1.0 提示仅错配行指纹一致（如互补缺失），需人工核查基因型本身。

### AlleleShare 矩阵与分布频率报告（v1.6+）

自 v1.6 起，MMMAS 在三个计算引擎（标准 / 向量化 / 并行分块）中与错配矩阵同趟计算共享等位基因计数矩阵 S（多重集口径，每位点 0–2 个共享等位基因），并派生：

- **AlleleShare 矩阵** `MMM_AlleleShare_Matrix.csv`：AS(i,j) = S(i,j) / (2 × L(i,j))；L(i,j)=0 或对角线处为 NA。其数值与 v1.5.0 成对输出表中的 `AlleleShare` 注释列逐对精确一致。
- **分布频率报告** `MMM_AlleleShare_Frequency_Report.csv`：单一 CSV 按三段组织——
  - `AS_Distribution`：全部有效成对 AS 在 [0,1] 上按 0.05 步长分箱的频率、累计数与百分比，末行为 `AS_Summary`（全库均值/中位数/四分位/极值）；
  - `AS_by_Mmn_Class`：各 Mmn 类（0 / 1 / 2 / 3–4 / ≥5）内 AS 的对数、均值、中位数、Q25/Q75、极值——量化 AS 如何在单一 Mmn 类内刻划关系强度梯度；
  - `Key_Bands`：关键解释带的对数统计——按**互斥 first-match 分箱**实现，并设 SharedLoci QC 门槛（SharedLoci ≥ 0.8 × 面板位点数）与事实性中性标签：(1) SharedLoci 低于 QC 下限——有效位点不足，不参与带解读；(2) Mmn=0 且 AS=1.0000 且 SharedLoci=全部位点——基因型完全重复/同物异名候选（与 Mmmd=1 交叉核对）；(3) Mmn=0 且 AS≥0.85（IBS2≥0.70）——高同型比例，重复/同物异名或近缘候选（需人工复核）；(4) Mmn=0 且 0.65≤AS<0.85（IBS2 0.30–0.70）——中等同型比例，不作亲缘类别断言；(5) Mmn=0 且 AS<0.65（IBS2<0.30）——低同型比例，以 IBS1 共享为主；(6) Mmn=1——单位点零共享，全量电泳图/系谱复核（不设 AS 截断）；(7) Mmn=2——两个零共享位点，全量复核；(8) Mmn≥3——布尔否定范围。Cumulative 列为互斥累计（合计=100%）。数学基础：多重集定义给出恒等式 **AS=0.5+(I−Mmn)/(2L)**（I=基因型完全相同位点数），故 Mmn=0 ⇒ AS∈[0.5,1]、IBS2=2·AS−1；旧版"0.45≤AS≤0.55 亲子构型带"系 IBS1 中心误读，已废止。

**解读边界**：本报告是复核优先级工具，不是结论引擎。重复判定以 Mmmd=1 为准；肯定性亲缘结论（近重复同物异名、亲子等）均为候选指示，须经似然法（CERVUS/COLONY/SPLoSH）与系谱、登录档案、表型记录确认——与 MMM 框架的两步工作流定位一致。

---

## 五重数学验证

构建的错配矩阵自动通过以下合规性验证：

| 验证项 | 说明 |
|---|---|
| 对称性 | 矩阵满足 `M[i,j] = M[j,i]` |
| 非负性 | 所有错配数 ≥ 0 |
| 有界性 | 所有错配数 ≤ 总位点数 |
| 整数性 | 所有错配数均为整数 |
| 对角线规则 | 对角线元素为缺失值（NaN） |

---

## 性能优化

### 计算策略选择

| 材料数 | 策略 | 时间复杂度 |
|---|---|---|
| ≤ 100 | 标准循环 | O(N² × L) |
| ≤ 1,000 | 向量化计算 | O(N² × L) |
| > 1,000 | 并行分块计算 | O(N² × L / P) |

### 性能参考

| 材料数 | 位点数 | 预计耗时 | 内存 |
|---|---|---|---|
| 100 | 15 | < 1 秒 | ~50MB |
| 500 | 15 | ~5 秒 | ~200MB |
| 1,000 | 15 | ~30 秒 | ~800MB |
| 5,000 | 15 | ~5 分钟 | ~4GB |

---

## 常见问题

### Q1：如何处理大规模数据（>5000 份）？

启用多线程并调整分块大小：

```bash
python MMMAS_v1.6.py -i large.csv -o ./output/ -cs 500
```

### Q2：Mzmp 值高说明什么？

Mzmp（零错配伙伴数）高，说明该材料在收集品中有许多符合亲子遗传模式的材料，通常是：

- 广泛栽培的授粉品种
- 历史上重要的核心育种亲本

### Q3：Mmmd=0 和 Mmmd=1 有什么区别？

- **Mmmd=1**：两个材料与所有其他材料的错配轮廓完全一致，判定为基因型真重复
- **Mmmd=0**：两个材料仅彼此零错配，但与第三方材料的错配轮廓不同。这只提示"异常接近"，**不构成亲缘类别判定**——请结合 AlleleShare 描述同型比例，并以系谱记录或似然法确认

> **批量模式例外**：万份级批量引擎不计算错配矩阵行指纹，其 Mmmd 判据为"基因型向量完全一致"，
> 是上述判据的严格更窄充分条件。详见「万份级批量模式 → 批量模式 Mmmd 判据」。

### Q4：如何解读 MGI 值？

| MGI 范围 | 解读 |
|---|---|
| MGI = 0 | 等级连续，无空档（理想状态） |
| MGI < 0.1 | 等级基本连续 |
| MGI 0.1~0.3 | 存在明显空档 |
| MGI > 0.3 | 等级严重不连续，数据质量可能需要检查 |

**分母口径提示（须与数值同读）**：`MGI = 空 Dk 等级数 / (max Mmin + 1)`，其中 `max Mmin` 取全库最大的 Mmin。分母因此由**单份最离群材料**决定：若某一份材料 Mmin = 4 而其余止于 3，分母变为 5，中间各级均计为空档。日本梨面板（Mmin 分布 28×0、1×3、1×4）报告的 MGI = 0.4000，来自 2 个真实空等级（D1、D2）除以分母 5；若剔除那份 Mmin = 4 的材料，则为 2/4 = 0.5000。**请与 `MMM_MGI.txt` 中的 `Max Mmin` 和 `Total Samples` 一并解读**——空等级的绝对个数与分母才是可解释量，单独的 MGI 会在单份离群材料进出时发生可观变动。

### Q5：Dk 分级的生物学意义是什么？

| Dk 等级 | 生物学意义 |
|---|---|
| Dk=0 | 该等级材料在收集品中至少与一份材料零错配（所有位点符合孟德尔亲子传递模式），不能排除亲子关系。 |
| Dk=1 | 该等级材料与收集品中所有其他材料至少有 1 个错配（1 个位点不符合孟德尔亲子传递模式）。 |
| Dk≥2 | 该等级材料与收集品中所有其他材料至少有 K 个错配（K 个位点不符合孟德尔亲子传递模式）。 |

### Q6：如何解读 AlleleShare 与 SharedLoci 两列（v1.5.0+）？

- **SharedLoci** 告诉你该比较实际基于多少个位点——在采信任何单对数值前先看它（MMMAS 要求合格对的有效位点 ≥ 80%）。
- **AlleleShare** 只描述同型程度（identical-locus fraction），不判定亲缘类别：由恒等式 **AS = 0.5 + (I − Mmn)/(2L)**，Mmn=0 ⇒ AS∈[0.5,1]，IBS2 = 2·AS−1；真亲子对理论期望 E[AS] = 0.5 + 0.5Σp² > 0.50（随面板多态性约 0.58–0.68），**不聚集在 0.50 附近**，故旧版"AS≈0.50 → 候选亲子对"的读法方向相反、已废止。Mmn=1–2 的对不论 AS 高低都需完整复核（旧版"仅当 AS≥0.70 才提示"漏掉了多数 Mmn=1 对，如 Stella×Sumste AS=0.6538）。
- AlleleShare 是 IBS 共享比例而非亲缘系数；用于候选排序，重复确认需结合来源与表型记录。

### Q7：如何使用 AlleleShare 矩阵与分布频率报告（v1.6+）？

- 矩阵文件把全库成对共享格局收进一个文件：可直接筛选或绘制热图，数值与成对输出表中的 `AlleleShare` 列完全一致。
- 建议从报告的 `Key_Bands` 段开始读——它直接给出全库有效位点不足对、全位点基因型一致对（重复/同物异名候选）、高·中·低同型比例零错配对以及 Mmn=1/Mmn=2 待复核对的数量，即人工复核应优先投入的位置。
- `AS_by_Mmn_Class` 段量化每个 Mmn 类内的同型程度梯度（Mmn=0 类内 AS 从 0.5 下限到 1.0000；注意 Mmn=0 ⇒ AS∈[0.5,1]，真亲子对的理论期望为 0.5+0.5Σp² > 0.5，不能以 ≈0.50 判读）。
- AlleleShare 相关输出全部是注释层：不进入 Mmn、MES 分级、Mmmd 与 MGI 的任何计算。

---

## 版本信息

- **当前版本**：v1.6
- **发布日期**：2026-12-20
- **作者**：陈启亮、陈刘秀、范净、杨晓平、胡红菊

### 更新日志

**v1.6（2026-12-20）**

- 新增全库 **AlleleShare 矩阵**输出（`MMM_AlleleShare_Matrix.csv`）：AS(i,j)=多重集共享等位基因数 ÷（2 × SharedLoci），三个计算引擎（标准 / 向量化 / 并行分块）与错配矩阵同趟单次遍历完成；成对数值与 v1.5.0 的 `AlleleShare` 注释列逐对精确一致
- 新增 **AlleleShare 分布频率报告**（`MMM_AlleleShare_Frequency_Report.csv`）：全库 AS 的 0.05 步长分箱分布、按 Mmn 类分层的 AS 统计（均值/中位数/四分位/极值），以及关键解释带统计（指纹完全一致 / 近重复 / 家族内一级亲属 / 单位点分歧 / 亲子构型候选），作为人工复核优先级指示
- CLI 模式不再强制依赖 tkinter：GUI 库改为可选依赖，命令行工作流可在无 GUI 的精简 Python 环境运行（tkinter 可用时无参数运行仍自动启动图形界面）
- 验证：约 500 对随机抽样独立重算逐位吻合（Mmn/SharedLoci/AlleleShare 零误差）；工程构造的完全重复对（Mmmd=1、AS=1.0000）与单位点分歧对（Mmn=1、AS=0.9667）均被关键解释带正确捕获；全体材料对满足 AS ≥ (L−M)/(2L) 与 Mmn=0 ⇒ AS ≥ 0.5 不变量
- v1.6 发布于本版本化 `v1.6/` 子目录；v1.5.0 在上级目录保持原样
- **代码审计与优化（2026-12-20，第二轮）**：① 向量化引擎的逐对 Python 赋值循环改为块级向量化赋值；② Mnp 低错配对扫描、Mmn 频率分布、Mzmp 伙伴列表、分级分析伙伴列表等 5 处 O(N²) 纯 Python 循环改为行级 NumPy 向量化（万份级数据集由小时级降至秒级，memmap 模式收益尤为显著）；③ 零错配对 Mmmd 判定改为分批向量化精确相等比较（NaN 视为相等），替代逐对 allclose（默认 rtol 的非确定性比较）；④ 注释列 SharedLoci/AlleleShare 支持从预计算矩阵直接查表，省去逐对逐位点重算。验证：203 份 × 30 SSR 全矩阵（20,503 对）独立 Counter 重算零误差、全矩阵对称性与 NaN 模式逐格吻合；工程构造样本（完全重复/单位点分歧/缺失）语义正确；1,000 份向量化路径 8.1 秒跑通；1500 份全流程 22.6→14.4 秒（Phase 7 报告生成 21.3→13.1 秒：整数矩阵 csv.writer 快速写出 + 浮点矩阵 round 后走 pandas 默认格式化）
- **Mmmd 语义澄清（2026-12-20，第五轮）**：**Mmmd 的本职定义即"错配模式重复"判定**——Mmmd=1 表示两样本的错配矩阵行指纹完全一致（对所有其他样本的 Mmn 值逐一同值，NaN 视为相等）。行指纹一致不要求基因型相同（互补缺失等情形也可产生相同行指纹），**该区分不属于 Mmmd 的判定职责**；区分应结合 AlleleShare 注释列：Mmmd=1 且 AS=1.0（SharedLoci 覆盖全部位点）→ 基因型真重复；Mmmd=1 且 AS<1 → 仅错配模式重复（提示互补缺失等），需谨慎处理。本轮恢复行指纹语义（全引擎 Phase 5b 与 Phase 6 两处实现统一，保持分批向量化实现 O(P×N)）；批量引擎因不落全矩阵无法计算行指纹，其 Mmmd 采用"基因型完全一致"判定——该条件是行指纹一致的充分条件（子集），全引擎重跑可得完整模式重复标记。四套真实数据回归：Mmmd=1 计数不变（苹果 0 / 樱桃 1 / 河南梨 309 / 日本梨 5），已发表数字不受影响。
- **代码审计与修复（2026-12-20，第三轮）**：① Mmmd 判定实现统一与向量化（语义于第五轮澄清恢复为行指纹定义，见上条）。② 边界数据实测确认批量引擎与全矩阵引擎在含全缺失样本、部分缺失、精确重复、单位点分歧的构造数据上逐样本、逐对完全一致。③ 批量引擎新增样本数/位点数下限校验（与其他引擎报错口径一致）。
- **代码审计与优化（2026-12-20，第四轮）**：全文件级审核三计算引擎、数据解析、报告生成与验证模块。① **等位基因编码向量化**——`_encode_alleles_static` 由逐样本 Python dict 循环改为逐位点 `np.unique` 向量化（万份级由秒级降至毫秒级，批量引擎 S1 直接受益）；已验证新编码与原编码的"成对相等关系结构"完全等价、缺失位置保留一致（编码值仅用于相等比较，顺序无语义）。② **AlleleShare 报告内存优化**——`np.triu_indices` 全量物化（n=20000 时仅索引即超 3.2GB）改为逐行收集 float32/int16，峰值降至约 1.2GB。③ **Mmn 频率分布内存优化**——收集全部行后 concatenate（峰值约 1.6GB）改为逐行 bincount 动态累加，内存 O(max_mismatch)。④ **矩阵 CSV 写出内存优化**——全矩阵 float64→int64 临时转换改为逐行转换（n=10000 时峰值 2.4GB→O(N) 每行）。⑤ 冗余代码清理。回归验证：四套真实数据全引擎（零错配对/Mmmd=1 计数）与批量引擎（逐样本 Mmin/Mmax/Mavg/Mzmp、稀疏对逐值）与基线完全一致；边界数据两引擎一致；2 万份压测 16.9 秒、结果不变。
- **AlleleShare 方法学谱系文献补充（2026-12-20）**：经文献核实，AS 矩阵的构造与分析有三条成熟文献谱系——共享等位基因距离（Bowcock et al. 1994, Nature 368:455-457；AS 即其共享比例侧分子）、分子共祖系数（Caballero & Toro 2002, Conserv. Genet. 3:289-299，MolKin 实现 Gutiérrez et al. 2005, J. Hered. 96:718-721）、大规模 IBS 矩阵计算工具（Kim & Beavis 2017, Evol. Bioinform. 13, Numericware i；PLINK --ibs）。种质库判重平行实践：G-DIRT（Sahu et al. 2022, Brief. Bioinform. 23:bbac348，IBS 三矩阵 M0/M1/M2 + 同合差异阈值，M0 与本体系 Mmn 概念同构）、Milner et al. 2019（Nat. Genet. 51:319-326，大麦基因库 IBS 判重）。口径声明：AS 为计数型 IBS 共享比例（成对删除缺失位点），与分子共祖系数的矩估计（纯合/自身项专门加权）数值不宜互换；"Mmn 为主 + AS 注释层交叉验证"的完整框架仍为本体系特有组合。文献谱系小节已写入体系框架 §3.5。
- **可执行文件分发（2026-12-20）**：PyInstaller onefile 打包为 `dist/mmmas16.exe`（约 77MB / 80,525,979 字节，含 numpy/pandas/psutil，双击或命令行直接运行，无需安装 Python）。构建时通过 excludes 切断了 AI/LLM 技术栈链路（torch/transformers/openai/cv2 等）——这些包是 PyInstaller 沿 `pandas → scipy → array_api_compat`（其 `if TYPE_CHECKING: import torch` 运行时并不执行）传递引入的；瘦身后的全部数值输出与原版逐格完全一致，构建配置见 `mmmas16_slim.spec`。冒烟测试：日本梨 30×18SSR 全矩阵引擎（0.52 秒，15 个输出文件）与批量引擎（0.16 秒，D0=28、唯一基因型 25、稀疏对 126）均通过，数值与源码版基线一致。复现命令：`pyinstaller --onefile --console --name mmmas16 MMMAS_v1.6.py`。
- **代码审计与验证（2026-12-20，第六轮）**：全量代码复审（语法编译、BatchEngine 自配对剔除/双侧直方图+组倍数加权/单进程回退重置、Phase 5b/6 行指纹 NaN 相等与对角列覆盖、`_encode_alleles_static` 逐位点编码、逐行 CSV 写出与逐行 bincount 等第四轮优化点逐处复查），**未发现新问题，代码零改动**。回归基线 21 项全部 PASS：日本梨 30×18SSR 真值 40/40 对与六亲本 Mzmp、苹果 1085×15SSR（Mmn=0 对 1200 / Mmmd=1 对 0 / D0=800 / C3=44 / MGI=0.1250）、樱桃 383×13SSR（2283/1/344/0.5455）、河南梨 199×13SSR（309/128/0.0000/唯一基因型 128）、批量引擎 vs 全矩阵引擎三套数据逐样本（Mmin/Mmax/Mavg/Mzmp）与稀疏对逐值零差异。21 项基线已固化为 `verify_final.py` 可重复执行。
- **体系框架文档深度评审与判读表修正（2026-12-20）**：软件代码零改动，本条为框架文档层修正留痕。① 6.3 判读表：甜樱桃 Mmn=0 对数修正为 66/87（75.86%）+ 20/87 Mmn=1（86/87=98.85%≤1，以 Revised_Manuscript_V2 为档案基准）；"2–4 / ≥5"两行合并为单行 **Mmn≥2 否定界**——实测证实 ≥2 内部不存在区分"分型错误"与"系谱错误"的经验分界（苹果 CERVUS 确认对实测 Mmn=2–6、被否定记载对实测 Mmn=2–7，两区间重叠）；表后新增 AlleleShare 辅助判读句与**否定方向辅助量化指标段**（面板累积排除概率 CPE——苹果双亲 >99.9999%、樱桃 99.9997%，5.1 已算得；假否定概率——用户设定错误率 e 后二项尾 ≈e² 量级；均为注释层，不改判定界；引 Chakraborty et al. 1988, Genetics 118:527-536；Weir 1996）。② 全文申明"当前版本基于 SSR（共显性、二倍体）标记建立并完成全部实证验证"，拓展方向新增"标记体系扩展（SSR → SNP）"首位项。③ 清理重复的"两步工作流"keybox 与 note（各保留 1 处）。本报告输出的 0/1/2/3–4/≥5 分箱相应明确为**报告分层、非判定分档**（见输出文件表说明）。
- **体系框架文档外部评审修正（2026-12-20，第二轮）**：软件代码零改动，本条为框架文档层修正留痕（对照外部评审报告逐条本机取证后执行）。① **AlleleShare 亲子构型带方向修正（最重）**——真亲子对每位点必共享 1–2 个等位基因（零共享位点数恒为 0），E[AS]=0.5+0.5Σp²&gt;0.5；原"0.45≤AS≤0.55 亲子构型带、偏离 0.5 降级"方向相反，全部 6 处改为"Mmn≤1 且 AS≥0.5 为亲子构型候选，AS&lt;0.5 提示全同胞构型/机会共享"。② 假否定概率由"约 e² 量级、可忽略"修正为 P(≥2)≈C(L,2)·e²（L=15、e=1% 时约 1%，与 335 对 CERVUS 确认对实测 2.69% 落于 Mmn≥2 同量级），"无需再验证"措辞同步修正。③ 全同胞"位点构型相容度 0.78"澄清为 P(Mmn≤1|全同胞) 配对级模拟值（甜樱桃 13 SSR 0.78、苹果 15 SSR 0.41），共 4 处。④ 樱桃 NEP 括号拆分（1.27×10⁻² 为单亲口径、99.9997% 为双亲 CPE）；"∏NEP 上界/假阳性上界"改为"HWE/位点独立前提下的理论期望（非严格上界）"。⑤ 樱桃 87 条记载对三套分母口径并列（86/87、83/84、83 对置信度≥80%）；日本梨 14/15=93.3% 排除率与 'Shusui'×'Hosui'（Mmn=1，S-RNase 位点不在 18-SSR 面板内）注记写入；Sawamura et al. 2008（J. Jpn. Soc. Hortic. Sci. 77:364–373）正式列入参考文献。⑥ 零错配连通分量补"链式串接≠遗传等同簇"边界；KING IBS0 措辞修正（两个体间零共享位点数）；库级指标 O(NL)→O(N²)；删 CSR 稀疏存储建议（M 矩阵密集分布，CSR 不利）；"外部检验"→"第三物种检验"；Odong et al. 2013 页码 703–715→289–305；删"（对照稿 ref [48]）"残留；作者名统一为范静/刘伟（以 V2 稿档案 Jing Fan/Wei Liu 为准）。⑦ 软件版本行定稿口径：**v1.6 为定稿版**，V2.0 标注为同行试用版（暂未公开）。

- **代码级修正（2026-12-20，第三轮）**：外部评审代码级指控逐条本机取证后执行，**核心指标零变化**（冒烟 JP30 输出矩阵与归档基线 FullJP30 逐值 IDENTICAL）。① `min_valid_loci_ratio=0.8` 死参数激活为**警告级 QC 门**：Phase 2 后计算每样本有效分型位点比例，低于阈值列样本警告（超 10 截断），提示缺失可能放大 Mmn、建议上游清洗；**不自动剔除样本**，核心计算保持无参数确定性（含缺失合成输入功能验证通过；真实数据无缺失时静默）。② only_data 提示（desc/hint/direct_input/sum 四处）改为"候选输入 + 须经两步工作流人工确认"，不再表述为可直接替换原始数据。③ `desc_zero_pairs` 措辞修正：`Mzmp=0的样本对`→`零错配样本对（Mmn=0）`（Mzmp 为逐样本零错配伙伴数，文件实为 Mmn=0 对）。④ CLI `-cs` 默认 1000 → `DEFAULT_CHUNK_SIZE`（500），与配置默认及归档验证输出（Build_Report Chunk size=500）对齐；chunk 仅影响内存分块不影响指标。⑤ `crosscheck.py`（Reproducibility）判据统一：FALSE_PARENT 排除判据 Mmn≥1 → **Mmn≥2**（消除与 TRUE_PO Mmn≤1 在 Mmn=1 处的重叠），Mmn=1 单列 S-RNase 注记；证据文件重新生成，排除率 14/15=**0.9333**，与 V2 稿及框架文档对齐。⑥ 复杂度/CSR 指控核实为无需改码（源码报告行已是 O(N²)）。验证：`py_compile` 过；verify_final.py 21 项 PASS/0 FAIL；crosscheck 重跑环境与归档一致（Python 3.14.3/numpy 2.4.4/pandas 3.0.2）。

- **scikit-bio 统计补强（2026-12-20，第四轮）**：外部评审统计层指控全部落地为正式置换检验。新建 `Reproducibility/code/skbio_reinforcement/run_skbio_reinforcement.py`（py 3.14 + scikit-bio 0.7.4，固定种子 20261209 系），产出 7 个分析输出。①**矩阵级 Mantel**（999 置换，双侧 p=(k+1)/(R+1)，物种纯子集）：Mmn vs DPS/Wang ρ=0.841–0.950（p=0.001）——原"|ρ|≤0.24→独立信息"断言限定为**指数聚合层**：逐样本弱相关弱但真实（置换 p 除苹果 Mzmp–Hobs p=0.20 外均≤0.001），底层成对结构与经典距离高度共享；本管线 D_PS 定义上=1−AS（Mantel ρ=1.000）。②**PERMANOVA/PERMDISP/PCoA**（1−AS 距离，按 Mmin 类分组）：苹果 F=4.67 / 樱桃 F=3.47（p=0.001）；苹果 PERMDISP 显著（F=55.0，p=0.001，组离散度混淆须并报），樱桃为位置效应（p=0.279）；PCoA 前三轴 7.4/5.5/4.9% 与 15.3/10.7/8.7%。③**逐样本相关置换 p**：32 组全部补齐（`index_covariate_correlations_with_perm_p.csv`）。④**MGI 稳健性**：原 bootstrap 为有放回抽样；补 Jackknife LOO（SE≤0.0005，樱桃偏误校正 0.3995）与无放回子抽样（50%：苹果 CI95 [0,0.143]、樱桃 [0,0.333]）。⑤**枢纽零模型 p 统一**：(k/R)→(k+1)/(R+1)，6 枢纽全部 p≤0.002（原 0.0 处的伪零消除）。⑥顺带发现：复现包未归档 `results/*_species_pure_pairwise_matrices.npz` 与 per_sample CSV（r1_2 直接依赖）——Wang 矩阵已由本脚本按 relatedness.py 现算路径复核。框架文档同步更新：§5.4 经典对应表 3 行、§5.5 前"统计补强注记"段、6.5/6.6 行、参考文献加 scikit-bio（Nat. Methods 2025）。

- **scikit-bio 补强代码复审（2026-12-20，第七轮）**：code-reviewer 技能对第四轮新增代码（run_skbio_reinforcement.py / crosscheck.py / v1.6 QC 门）第二轮复审。修复 4+1 处：① Spearman 常数向量返回 NaN 时置换 p 静默误报 0.001 → `perm_p_two_sided`/`masked_mantel` 增加 isfinite 守卫（本轮数据 0 NaN，已发布数字不受影响）；② dps_mean 与 wang_mean 对苹果 2 个不可评价配对口径不一致 → 对齐归档 r1_2 方法论（NaN 跳过），实测 7/7 输出与修复前逐字节一致；③ crosscheck 真值表未知关系编码静默落入 FALSE_PARENT 分支 → 加 assert 失败即响，重跑汇总不变（0.9333/1.0/ρ=0.7569）；④ v1.6 QC 门 `min_valid_loci_ratio>1.0` 静默跳过 → 增加警告分支（print-only 不影响 21 项回归基线）；⑤（自纠）修复②首落盘误用局部名致 NameError，修正后 5m34s 完整跑通。复审结论：无 blocker；体系框架文档全部数字零联动改动。

- **Key_Bands 判读带重构（2026-12-20，第八轮）**：外部深度复审证实旧 6 带存在方向性错误与实现缺陷，按其方案重构 `save_allele_share_report` 第 3 节。数学基础：多重集定义给出恒等式 **AS=0.5+(I−Mmn)/(2L)**（I=基因型完全相同位点数），Mmn=0 时 AS∈[0.5,1]、IBS2=2·AS−1——旧版"0.45≤AS≤0.55 亲子构型带"系 IBS1 中心误读（真亲子 E[AS]=0.5+0.5Σp²>0.5），"低共享零错配"命名错误（Mmn=0 即 100% 位点 IBS≥1），"家族簇内一级亲属"混入半同胞/祖孙/无关对，"单位点分歧带（Mmn=1–2 且 AS≥0.70）"名实不符且漏掉多数 Mmn=1 对（如真亲子 Stella×Sumste AS=0.6538）。新实现：**互斥 first-match 分箱 + SharedLoci≥0.8×总位点 QC 门槛 + 事实性中性标签**（QC 不足箱/全位点基因型一致箱（加 SharedLoci=全部位点前提）/高·中·低同型比例箱/Mmn=1·Mmn=2 全量复核箱/Mmn≥3 箱），Cumulative 列恢复为互斥累计、合计=全集=100%；同步修正 desc_as_report/desc_zero_pairs（AS=1.0 加 SharedLoci 前提）与 docstring。验证：JP30 8 箱 435=435=435 互斥穷尽、矩阵与归档基线逐值一致；樱桃 383 全部锚点吻合（Mmn=0 合计 2283、中同型带 1466、Mmn=1 7427、Mmn=2 13650、总数 73153，全位点一致箱恰 1 对=唯一 Mmmd=1 重复对）。顶层 README 中英文判读指南同步重写（恒等式 + 实测反例）。

- **代码审计与优化（2026-12-20，第九轮）**：以新增可执行数值审计脚本 `Reproducibility/code/unified_verification/audit_mmmas_v16.py`（38 项断言，覆盖三计算引擎一致性 / AS 恒等式 / Key_Bands 配平 / Mmmd 双实现 / 批量引擎 vs 全矩阵引擎 / 基因型解析）驱动，**核心指标零变化**（JP30 冒烟：MMM_Matrix / Grading_Summary / Duplicate_Samples / frequency / MGI 与归档基线逐值 IDENTICAL，basic 差异仅列名、零错配对差异仅新增 SharedLoci/AlleleShare 两列）。① **批量引擎 Mmmd 判据注释更正**——原注释称"与全引擎一致"有误：全矩阵引擎判据为"错配行指纹一致"，批量引擎为"基因型向量完全一致"，后者是前者的**严格更窄充分条件**（互补缺失等情形全引擎记 1、批量记 0）；已构造最小反例固化到审计脚本，并将该差异写入批量摘要与本 README 正文（批量模式 Mmmd 判据表 + Q3 提示）。② **批量引擎稀疏对内层循环向量化**——原 O(P×L) 逐对 Python 逐位点循环改为块级向量化（SharedLoci 取 Lb、共享等位基因数由 full_pair/any_share 块级累加、基因型一致性由块级 all 判定），消除万级位点 × 十万级候选对的 Python 瓶颈；稀疏对数值逐对不变（审计 A8 三项零差异）。③ **批量引擎块尺寸自适应**——块内数组形状 (chunk×blk×L)，默认 1024 在 L=5000 时单数组约 5GB 易 OOM；按 64M 元素预算自动收缩并提示，`--batch-block` 降为上限值。④ **CLI 暴露 `--min-valid-loci-ratio`**（此前 QC 阈值只能在代码内改），默认 0.8、设 0 关闭；⑤ **结构性输入校验**——非批量路径补 n_samples≥2 / n_loci≥1 校验（此前仅批量引擎有，n_loci=0 会静默产出空矩阵并在 QC 比例计算中除零），QC 分支同步加 n_loci=0 保护；⑥ **reformatted 格式未配对列告警**——此前无法配成位点的列被静默丢弃、位点数少于用户预期且无提示，现输出列名清单（中英双语）。
- **scikit-bio 补强脚本审计修复（2026-12-20，第九轮）**：① **1-AS 距离矩阵边界语义缺陷**——原构造 `1.0 - np.divide(shared, 2*valid_n, out=np.ones(...), where=valid_n>0)` 使 valid_n==0 的对停留在 0.0（形似"完全相同"），且不合格但有数据的对保留了低信息量距离；两者经 dm_as 泄漏进 PERMANOVA/PERMDISP/PCoA 与 skbio 原生 Mantel。现按归档 D_PS 语义重建（合格对取实值、不合格对取"无边"=1.0、对角=0），并加两条 assert 钉死语义；影响面实测为苹果 2 对 / 樱桃 0 对（现有数据无 valid_n==0 的对，该分支属潜伏缺陷）。② **恒等式行标注**——"1-AS × DPS_dist" 的 Mantel 单元格按定义即恒等式（D_PS ≡ 1−AS，ρ≡1，p 无信息量），保留行以维持输出表结构连续性，但新增 `note` 列显式标注为"wiring check only"，避免被读作推断证据。


**指标定义与输出一致性审计（2026-12-20，第十轮）**：新增两个可执行审计脚本 `audit_metric_definitions.py`（18 项断言，检验指标定义本身）与 `audit_output_consistency.py`（28 项断言，检验已发布输出文件）。结论：① AlleleShare 的多重集语义正确——纯合×杂合每位点只共享**一个**等位基因（不是两个），异型×异型共享 1 个时 AS=0.5，指纹完全相同为 1.0000，无共享为 0.0000；② 恒等式 **AS = 0.5 + (I − Mmn)/(2L)** 在三套真实数据上**零违例**——日本梨 435 对、甜樱桃 73,153 对、苹果 588,070 对（含缺失数据）；Mmn=0 时 AS 均 ≥ 0.5；③ 28 项输出一致性断言在苹果（1,085）与日本梨（30）两套输出上全部通过——矩阵对称性与取值域、由已发布矩阵重算的 Mmin/Mmax/Mavg/Mzmp/Dk、两个配对表与矩阵的对应关系、SharedLoci/AlleleShare 列与 L/AS 矩阵的逐格一致、D_k/C_k 累加阶梯、MMM_MGI.txt 与 Mmin 分布的重算值；④ MGI 定义确认为空 Dk 等级数 /(max Mmin + 1) 并与归档一致；⑤ Mmmd 行指纹判据与 SharedLoci QC 边界（ceil(0.8L)）均符合文档。本轮唯一代码改动为 `MMM_MGI.txt` 增加两行（**Empty Dk Grades** 与 **Total Dk Grades**），使该比值自解释——分母由单份最离群材料决定，可使 MGI 发生可观变动；既有 38 项数值审计仍 38/38 通过，`mmmas16.exe` 已按更新后源码重建。

**v1.5.0（2026-12-18）**

- `MMM_Zero_Mismatch_Pairs.csv` 与 `MMM_Mnp_Mismatch_Pairs.csv` 新增 `SharedLoci` 与 `AlleleShare` 两列：按与 Mmn 相同的有效位点规则，直接从基因型矩阵计算的成对等位基因共享信息
- 已在苹果（15 个 SSR，1085 份材料）与甜樱桃（13 个 SSR）上验证：唯一的 Mmmd=1 完全重复对与 AlleleShare=1.0000 精确重合；文献记录的 Stella 家系系谱（Sumste = Stella × Summit；Lapins = Van × Stella）均以 Mmn=0 恢复，并获得分级的 AlleleShare 值
- 修复：工作流启动时即创建输出目录，修复了 CLI 模式下检测到重复（Mmmd=1）时因目录不存在导致去重数据文件保存失败退出的问题

**v1.0.0（2026-07-19）**

- 首次发布：N×N 孟德尔错配矩阵、Mmin/Mmax/Mavg/Mzmp 指标、MES 分级（Dk/Ck/MGI）、Mmmd 重复检测、GUI 与 CLI 双模式

---

## 许可证

本项目基于 MIT 许可证开源，详见 [LICENSE](LICENSE) 文件。

---

## 引用

如在研究中使用本系统，请引用：

[![DOI](https://zenodo.org/badge/1215017107.svg)](https://doi.org/10.5281/zenodo.21441605)

---

## 联系方式

| 项目 | 信息 |
|---|---|
| 邮箱 | 26451851@qq.com |
| 单位 | 湖北省农业科学院果树茶叶研究所 |

如有问题或建议，请通过上述渠道联系我们。

## 论文分析代码（PlantsCode/）

`PlantsCode/` 目录归档了论文《MMM: A Deterministic Mendelian Mismatch Matrix
Framework for Germplasm Collection Quality Assessment, Demonstrated in Apple and
Sweet Cherry》（plants-4727127，MDPI Plants）的完整分析流程与数据，系应审稿人
2 要求公开：包含全部第一轮、第二轮审稿意见响应分析脚本（附固定随机种子）、
SSR 基因型输入（苹果、甜樱桃、日本梨）以及回复信中引用的全部分析输出。目录
结构与复现方法见 `PlantsCode/README.md`。

编码说明：`PlantsCode/data/genotypes/cherry_13SSR_383_genotypes.csv` 为
GB18030 编码（源自原始存档），其余 CSV 文件均为 UTF-8。
