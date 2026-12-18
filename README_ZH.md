# 孟德尔错配矩阵分析系统（MMMAS）

[![Python Version](https://img.shields.io/badge/python-3.8%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

[English](REDME.MD) | 中文

## 简介

MMMAS（Mendelian Mismatch Matrix Analysis System，孟德尔错配矩阵分析系统）是基于布尔孟德尔排除原理的种质预筛查工具。其核心创新是将成对排除逻辑扩展为 N×N 对称错配矩阵，提出 Mmin（最小错配数）、Mavg（平均错配数）、Mzmp（零错配伙伴数）三个关键指标，构建孟德尔穷举分级（MES）框架，用于重复检测、系谱验证、层级评价、种质挖掘和遗传兼容性分析。系统不依赖任何先验遗传模型，仅基于孟德尔分离定律推导的布尔排除逻辑，保证结果客观、可复现。计算复杂度为 O(N²L)（N = 材料数，L = 标记位点数），适用于种质收集品的快速预筛查。当前版本针对 SSR 标记优化，SNP 支持将在后续版本加入。

---

## 核心概念与术语

### 基本指标

| 缩写 | 全称 | 定义 |
|---|---|---|
| MMM | 孟德尔错配矩阵 | N×N 矩阵，元素 M[i,j] 为材料 i 与 j 之间的孟德尔不相容位点数 |
| Mmn | 孟德尔错配数 | 两个特定材料之间的不相容位点数 |
| Mmin | 孟德尔最小错配数 | 某材料在所有成对比较中的最小错配值 |
| Mmax | 孟德尔最大错配数 | 某材料在所有成对比较中的最大错配值 |
| Mavg | 孟德尔平均错配数 | 某材料在所有成对比较中的平均错配值 |
| Mzmp | 孟德尔零错配伙伴数 | 与某材料零错配（Mmn=0）的其他材料数量 |
| Mmmd | 孟德尔错配模式重复 | 零错配对是否为完全重复（1=重复，0=非重复） |
| SharedLoci | 共享有效位点数 | 一对材料双方均有分型（非缺失）的位点数，与 Mmn 的有效位点口径一致 |
| AlleleShare | 等位基因共享率 | 各共享位点上含重复的共享等位基因数之和 ÷（2 × SharedLoci），保留 4 位小数（v1.5.0+） |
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
python MMMAS.py
```

---

## 快速开始

### 方式一：图形界面（推荐初学者）

无参数运行自动启动 GUI：

```bash
python MMMAS.py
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
python MMMAS.py -i <输入文件> -o <输出目录> [选项]
```

#### 常用示例

```bash
# 基本用法
python MMMAS.py -i apple_genotype.csv -o ./apple_results/

# 指定 SNP 数据
python MMMAS.py -i snp_data.csv -m SNP -o ./snp_results/

# 大规模数据（>1000 份）
python MMMAS.py -i large_dataset.csv -o ./large_results/ -cs 500

# 英文界面
python MMMAS.py -i data.csv -o ./results/ -l en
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
| `--chunk-size` | `-cs` | 分块大小 | 1000 |
| `--language` | `-l` | 界面语言（zh/en） | zh |
| `--version` | `-v` | 显示版本信息 | - |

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
| `MMM_Matrix.csv` | N×N 对称矩阵，记录材料 i 与 j 之间的孟德尔不相容位点数；对角线为 NA |
| `MMM_Effective_Loci_Matrix.csv` | N×N 矩阵，记录每对材料可有效比较的位点数 |
| `MMM_Mmr_Matrix.csv` | N×N 矩阵，记录每对材料的孟德尔错配率（Mmn/L） |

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

### 报告文件

| 文件名 | 说明 |
|---|---|
| `MMM_Analytical_Report.csv` | 包含运行参数、验证结果、分级概要的表格报告 |
| `MMM_Build_Report.txt` | 包含耗时、各阶段计时、输出文件列表及说明的文本报告 |
| `MMM_MGI.txt` | 孟德尔等级间隙指数、Max Mmin、总材料数 |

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

### 孟德尔不相容判定

对于两个二倍体基因型 `(a,b)` 和 `(c,d)`：

- 相容（M=0）：两个基因型共享至少一个等位基因
- 不相容（M=1）：两个基因型无共享等位基因

形式化表达：

- 相容条件：`{a,b} ∩ {c,d} ≠ ∅`
- 不相容条件：`{a,b} ∩ {c,d} = ∅`

### 错配数计算

对于材料 i 和 j，错配数 M[i,j] 为所有有效位点上孟德尔不相容判定之和：

```
M[i,j] = Σ(Incompatible(G[i,l], G[j,l]))  对所有有效位点 l
```

其中 `Incompatible()` 在不相容时返回 1，相容时返回 0。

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
| AlleleShare = 1.0000 | 指纹完全一致；与 Mmmd=1 完全重复精确重合 |
| AlleleShare ≥ 0.85（Mmn=0） | 近重复 / 同物异名或芽变候选——优先人工核验 |
| AlleleShare ≈ 0.50 且（几乎）每个位点恰好共享 1 个等位基因 | 候选亲子对 |
| AlleleShare 0.65–0.85（Mmn=0） | 一级亲属（亲子、半同胞），属同一家系簇 |
| Mmn=1–2 但 AlleleShare ≥ 0.70 | 近重复材料的单元点分歧；在 SSR 面板中约 80–90% 此类对恰好只差 1 个位点，约三分之一差异等位基因相差 ≤ 2 bp（一个重复单元），且常见"杂合 × 纯合"模式——提示空等位基因、等位基因分档误差或单步突变，已标记待人工复核 |

**文献验证案例（甜樱桃，13 个 SSR，Stella 家系）**：'Sumste' 为文献记录的杂交后代（Stella × Summit，Summerland，1973 年杂交，选种编号 13S-5-22）。输出中 Summit × Sumste 为 Mmn=0 / AlleleShare=0.8077；'Lapins'（Van × Stella）与两个登记亲本均为 Mmn=0（与 Van 的 AS 为 0.7308，与 Stella 为 0.6923）；半同胞对 Lapins × Sumste 的 AS 达 0.8846；收集品中唯一的 Mmmd=1 完全重复对 AlleleShare 恰为 1.0000。唯一出现单元点例外的登记亲子对（Stella × Sumste，Mmn=1）正是上述单元点分歧筛查应标记人工复核的条目。

**边界说明**：AlleleShare 是状态相同（IBS）共享比例，而非同源相同（IBD）亲缘系数。高 AlleleShare 提示近缘，但单独不能证明重复；重复判定仍以 Mmmd=1（等价于 AlleleShare=1.0000 且错配轮廓完全一致）为准。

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
python MMMAS.py -i large.csv -o ./output/ -cs 500
```

### Q2：Mzmp 值高说明什么？

Mzmp（零错配伙伴数）高，说明该材料在收集品中有许多符合亲子遗传模式的材料，通常是：

- 广泛栽培的授粉品种
- 历史上重要的核心育种亲本

### Q3：Mmmd=0 和 Mmmd=1 有什么区别？

- **Mmmd=1**：两个材料与所有其他材料的错配轮廓完全一致，判定为重复
- **Mmmd=0**：两个材料仅彼此零错配，但与第三方材料的错配轮廓不同，提示极近的亲缘关系

### Q4：如何解读 MGI 值？

| MGI 范围 | 解读 |
|---|---|
| MGI = 0 | 等级连续，无空档（理想状态） |
| MGI < 0.1 | 等级基本连续 |
| MGI 0.1~0.3 | 存在明显空档 |
| MGI > 0.3 | 等级严重不连续，数据质量可能需要检查 |

### Q5：Dk 分级的生物学意义是什么？

| Dk 等级 | 生物学意义 |
|---|---|
| Dk=0 | 该等级材料在收集品中至少与一份材料零错配（所有位点符合孟德尔亲子传递模式），不能排除亲子关系。 |
| Dk=1 | 该等级材料与收集品中所有其他材料至少有 1 个错配（1 个位点不符合孟德尔亲子传递模式）。 |
| Dk≥2 | 该等级材料与收集品中所有其他材料至少有 K 个错配（K 个位点不符合孟德尔亲子传递模式）。 |

### Q6：如何解读 AlleleShare 与 SharedLoci 两列（v1.5.0+）？

- **SharedLoci** 告诉你该比较实际基于多少个位点——在采信任何单对数值前先看它（MMMAS 要求合格对的有效位点 ≥ 80%）。
- **AlleleShare** 在同一 Mmn 类内分级关系强度：Mmn=0 的对从 ≈0.50（每个位点恰好共享 1 个等位基因，典型于候选亲子对）到 1.0000（指纹完全一致 = Mmmd=1 重复）。Mmn=1–2 但 AlleleShare ≥ 0.70 的对是单元点分歧，值得人工查看（可能是空等位基因或分型/分档误差）。
- AlleleShare 是 IBS 共享比例而非亲缘系数；用于候选排序，重复确认需结合来源与表型记录。

---

## 版本信息

- **当前版本**：v1.5.0
- **发布日期**：2026-12-18
- **作者**：陈启亮、陈刘秀、范净、杨晓平、胡红菊

### 更新日志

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
