# OmicsBag

[English](README.md) | **简体中文**

[![Release](https://img.shields.io/github/v/release/zhaoqlab/OmicsBag?include_prereleases)](https://github.com/zhaoqlab/OmicsBag/releases)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)

OmicsBag 通过对 Bootstrap 重采样数据拟合正则化模型并聚合其结果，从单组学和多组学数据中筛选特征。软件返回特征排序表和入选特征集合（panel），并提供可选策略，将组学块规模、生物学网络证据及袋外（out-of-bag，OOB）预测性能纳入特征选择过程。

[教程](#教程) · [安装](#安装) · [基础调用](#1-按结局类型进行基础调用) · [可选模块](#2-可选模块) · [特征筛选阈值](#3-特征筛选阈值cutoff) · [v1.0.0 发布版本](https://github.com/zhaoqlab/OmicsBag/releases/tag/v1.0.0)

**引用。** 如需引用已安装的 OmicsBag 版本，请在 R 中运行 `citation("OmicsBag")`。如需 BibTeX 格式，请运行 `toBibtex(citation("OmicsBag"))`。

**问题反馈。** 如遇安装问题或异常结果，请在 [GitHub Issues](https://github.com/zhaoqlab/OmicsBag/issues) 中提供 OmicsBag 版本、最小可复现示例及 `sessionInfo()` 的输出。

## 教程

- [OmicsBag 入门教程（英文）](vignettes/OmicsBag.Rmd)：以疗效应答分析为例，介绍从 CSV 导入到特征集合筛选、模型配置和配对比较的全过程。
- [网络先验与特征映射教程（英文）](vignettes/network-priors.Rmd)：介绍自动、手动和自定义先验、来源覆盖率、标识符映射及本地数据库快照格式。

[安装包含 vignette 教程的软件包](#安装) 后，可在 R 中打开渲染后的 HTML 教程：

```r
vignette("OmicsBag", package = "OmicsBag")
vignette("network-priors", package = "OmicsBag")
```

| 教程 | 章节 |
| --- | --- |
| 基础调用 | [输入数据](#准备输入数据) · [二分类](#二分类) · [连续结局](#连续结局) · [生存分析](#cox-生存分析) · [基学习器](#配置基学习器) |
| 可选模块 | [多组学整合与规模先验](#21-多组学整合与组学规模先验) · [网络先验](#22-网络先验) · [OOB 聚合](#23-oob-聚合) |
| 特征集合筛选 | [CEP、PST 与 PERT](#3-特征筛选阈值cutoff) |
| 高级配置 | [标识符映射与自定义来源](#4-高级网络配置) · [可复现性](#5-可复现性) |

## 安装

使用 R 4.3 或更高版本。以下命令安装 GitHub 当前 main 分支并构建 HTML 教程：

```r
install.packages(c("BiocManager", "remotes", "knitr", "rmarkdown"))
BiocManager::install("SummarizedExperiment")
remotes::install_github("zhaoqlab/OmicsBag", ref = "main", build_vignettes = TRUE,
                        dependencies = NA)
```

为确保分析可复现，可将 `main` 替换为研究实际使用的 Git 提交 SHA。现有 `v1.0.0` 标签对应最初的发布版本。

构建教程需要 Pandoc。主软件包包含示例 CSV 文件。可选的网络数据包需单独安装，详见[网络先验](#22-网络先验)。

## 推荐工作流程

首次使用时，建议运行[二分类示例](#二分类)，查看特征排序及入选特征集合。当研究包含配对组学数据、外部生物学证据，或需要根据预测性能对 Bootstrap 投票进行加权时，可选择下图中的相应分支。

```mermaid
%%{init: {"htmlLabels": false, "flowchart": {"padding": 25, "wrappingWidth": 260, "nodeSpacing": 40, "rankSpacing": 50}}}%%
flowchart TD
    A["单组学"] --> C["样本对齐"]
    B["配对多组学"] --> D["组学块对齐"]
    D --> E["添加特征 ID 前缀"]

    C --> F["模型输入"]
    E --> F

    E --> G["可选组学规模先验"]
    F --> H["可选网络先验"]

    G --> I["特征先验整合与惩罚因子"]
    H --> I

    F --> J["Bootstrap 基学习器拟合"]
    I --> J
    K["LASSO / Elastic Net"] --> J

    J --> L["选择频数"]
    J --> M["OOB 加权"]

    L --> N["CEP / PST / PERT"]
    M --> O["CEP / PST"]

    N --> P["输出特征排序及入选集合"]
    O --> P
```

## 1. 按结局类型进行基础调用

### 示例输入数据

示例模拟一个包含 96 例患者的实体瘤治疗队列（应答和非应答各 48 例）。治疗前采集配对 RNA 和蛋白组数据，作为候选预测特征。两个组学 CSV 文件均以特征为行、样本 ID 为列；临床 CSV 文件每行对应一例患者，包含首次影像评估（治疗后第 2 个月）的疗效应答、靶病灶大小变化百分比，以及自治疗开始计算的无进展生存期（PFS）。所有测量值与结局均为教学用途的模拟数据。下表展示后续代码所用文件的部分内容。

**RNA 表达量** · 16 个特征 · [下载 rna.csv](inst/extdata/toy/rna.csv)

| feature_id | S001 | S002 | S003 |
| --- | --- | --- | --- |
| TP53 | -1.302 | 2.53 | -0.375 |
| MYC | 0.616 | 0.954 | -1.558 |
| KRAS | 0.219 | -0.618 | 0.095 |

**蛋白丰度** · 4 个特征 · [下载 protein.csv](inst/extdata/toy/protein.csv)

| feature_id | S001 | S002 | S003 |
| --- | --- | --- | --- |
| TP53 | -1.174 | -0.328 | -0.943 |
| EGFR | -0.781 | 0.833 | 0.528 |
| AKT1 | 0.437 | -0.535 | 0.899 |

**临床结局** · [下载 clinical.csv](inst/extdata/toy/clinical.csv)

| sample_id | response | tumor_change_pct | pfs_time | pfs_status |
| --- | --- | ---: | ---: | ---: |
| S001 | NR | -2.9 | 4.025 | 1 |
| S002 | R | -47.4 | 23.879 | 0 |
| S003 | NR | 34.6 | 2.000 | 1 |
| S004 | R | -71.7 | 15.535 | 0 |

| 字段 | 定义 |
| --- | --- |
| `sample_id` | 唯一患者/样本标识符 |
| `response` | 首次评估的疗效应答：R = 应答（部分缓解）；NR = 非应答（疾病稳定或进展） |
| `tumor_change_pct` | 第 2 个月靶病灶直径总和相对基线的变化百分比，负值表示缩小 |
| `pfs_time` | 自治疗开始至疾病进展、死亡或末次无进展随访的时间（月） |
| `pfs_status` | 1 = 疾病进展或死亡；0 = 截至末次随访未观察到事件（右删失） |

### 准备输入数据

**使用包内示例**：直接运行下方代码，再选择二分类、连续结局或 Cox 示例。

**使用自己的数据**：准备带表头的逗号分隔文件（CSV），按上面的三张示例表排布。单组学分析只需一张组学表和一张临床表。联合分析为每种组学各准备一张表。

| 文件 | 第一列 | 其余各列 |
| --- | --- | --- |
| RNA 或蛋白组 | 每行一个特征，填写该组学内唯一的特征 ID | 每列一个样本，列名为唯一的样本 ID，单元格为预处理后的有限数值。基因名以外的注释列应单独保存。 |
| 临床表 | 每行一个样本，填写与组学表列名完全一致的样本 ID | 每列一个临床变量。只需提供本次分析用到的结局列；参与拟合的样本须有完整结局。 |

**改哪里**：把下方的整行 `example_dir <- system.file(...)` 换成 `example_dir <- "data/my_study"`，再把三个文件名改为自己的文件名。这个相对路径从 R 当前工作目录（`getwd()`）开始。单组学分析可以忽略 `protein_file`。随后在所选模型的 `OmicsBag()` 调用中按下表替换参数。

| 分析 | 临床表举例 | 调用中对应的参数 |
| --- | --- | --- |
| 二分类 | `response` 列含 `R`、`NR` | `outcome = "response", positive_class = "R"`。前者填列名，后者填阳性类别的实际取值。 |
| 连续结局 | `tumor_change_pct` 列为数值 | `outcome = "tumor_change_pct", family = "gaussian"` |
| Cox 生存分析 | `pfs_time` 为随访时间，`pfs_status` 中 1 为事件、0 为删失 | `outcome = c("pfs_time", "pfs_status"), family = "cox", cox_event = 1`。先填时间列，再填状态列；若事件标签为 `"died"`，则填 `cox_event = "died"`。 |

```r
library(OmicsBag)
example_dir <- system.file("extdata", "toy", package = "OmicsBag", mustWork = TRUE)
rna_file <- "rna.csv"
clinical_file <- "clinical.csv"
protein_file <- "protein.csv"

read_assay <- function(path) {
  as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
}

rna <- read_assay(file.path(example_dir, rna_file))
clinical <- read.csv(file.path(example_dir, clinical_file), row.names = 1, check.names = FALSE)

make_se <- function(assay, clinical) {
  stopifnot(is.numeric(assay), all(is.finite(assay)),
            !is.null(rownames(assay)), !anyDuplicated(rownames(assay)),
            !is.null(colnames(assay)), !anyDuplicated(colnames(assay)),
            all(colnames(assay) %in% rownames(clinical)))
  SummarizedExperiment::SummarizedExperiment(
    assays = list(expression = assay),
    colData = clinical[colnames(assay), , drop = FALSE]
  )
}

se <- make_se(rna, clinical)
```

如果仅开展联合分析，而部分 RNA 样本缺少临床记录，可跳过上述最后一行，在第 2.1 节完成组学数据与临床结局匹配后再构建 `se_multi`。

OmicsBag 使用 `SummarizedExperiment` 中的第一个 assay，并调用 `as.matrix()`。因此，稀疏矩阵或延迟加载的数据在转换为稠密矩阵时可能需要较多内存。拟合前请根据数据平台完成适当的归一化、数值变换、质量控制和缺失值处理。评估预测性能时，应在每个训练集划分内确定数据依赖的预处理参数并执行特征选择。

所有 `OmicsBag()` 拟合默认显示 bootstrap 进度条；并行运行时分别显示各工作进程的完成数。置换分析还会显示有效置换数和尝试数。批量运行时可设置 `verbose = FALSE` 关闭进度提示。

### 二分类

应答列包含两个类别。如果标签不是 0/1 或 FALSE/TRUE，请显式指定 `positive_class`。默认聚合方式为 Frequency（选择频数），默认特征集合筛选规则为 CEP。

```r
single <- OmicsBag(
  se, outcome = "response", family = "binomial",
  positive_class = "R", bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(single)
```

该模拟数据的参考运行结果筛选出 `TP53`、`MYC` 和 `JAK1`（R 4.5.0，glmnet 4.1-10）。教程采用较少的 Bootstrap 次数以加快运行速度，软件默认值为 1,000。

使用 `head(single$results[, c("feature", "frequency", "score")])` 查看特征排序表，使用 `omicsbag_selected_features(single)` 提取入选特征集合。可按需导出：

```r
write.csv(single$results, "rna_feature_ranking.csv", row.names = FALSE)
writeLines(omicsbag_selected_features(single), "rna_selected_features.txt")
```

### 连续结局

为筛选与肿瘤大小变化程度相关的治疗前分子特征，使用 `family = "gaussian"`，直接指定初始化时载入的数值型结局列 `tumor_change_pct`，复用 `se` 对象。

```r
continuous <- OmicsBag(
  se, outcome = "tumor_change_pct", family = "gaussian",
  bootstrap_replicates = 20, seed = 1
)
head(continuous$results[, c("feature", "frequency", "score")])
omicsbag_selected_features(continuous)
```

在 20 次 Bootstrap、`seed = 1` 的参考运行中，最终筛选出
`TP53` 和 `MYC`。该结果仅用于示范，可能随随机种子、Bootstrap 次数、
基学习器设置或软件版本变化。

### Cox 生存分析

为筛选与 PFS 相关的治疗前分子特征，使用 `family = "cox"`，按顺序指定 `pfs_time` 和 `pfs_status`。时间单位为月；`pfs_status = 1` 表示疾病进展或死亡，`pfs_status = 0` 表示截至末次随访未观察到事件（右删失）。

```r
survival_fit <- OmicsBag(
  se, outcome = c("pfs_time", "pfs_status"), family = "cox", cox_event = 1,
  bootstrap_replicates = 20, seed = 1
)
head(survival_fit$results[, c("feature", "frequency", "score")])
omicsbag_selected_features(survival_fit)
```

在 20 次 Bootstrap、`seed = 1` 的参考运行中，最终筛选出 `MYC`。
Cox 结果复现时应固定 R 和 `glmnet` 版本，因为不同依赖版本对 ties 的处理能力可能不同。glmnet 学习器默认请求 Efron；glmnet 4.1-10 实际使用 Breslow，请求 Efron 时会给出兼容性警告。支持 `cox.ties` 的版本使用指定方法。通过 `survival_fit$settings$glmnet_cox_ties_requested` 和 `survival_fit$settings$glmnet_cox_ties_effective` 分别查看请求方法和实际方法。可选 Cox 预筛选的 `filter_cox_ties` 独立设置。

使用自己的数据时，`outcome` 依次指定随访时间列和事件状态列，`cox_event` 指定状态列中代表事件发生的标签（而非列名）。例如，状态列使用 `0/1` 时可设置 `cox_event = 1`；使用 `"censored"/"event"` 时设置 `cox_event = "event"`；若总生存结局使用 `"alive"/"died"`，则设置 `cox_event = "died"`。软件将指定标签编码为事件（1），另一状态编码为未观察到事件（0）。随访时间单位应统一，拟合前请处理所选结局的缺失值。 预检使用相同的事件标签，例如 `omicsbag_preflight(se, c("os_time", "os_status"), family = "cox", cox_event = "died")`。

**事件数如何影响 Cox 分析。** 输入检查要求入模队列至少有 2 个观察事件。默认学习器在每次 bootstrap 的入袋患者中按事件状态分层做交叉验证；当事件和删失两组都存在时，三折 CV 要求每组至少有 3 名不同患者，重复抽中同一患者只计一次。如果启用 OOB 加权，每次重采样还需至少 5 个袋外事件才能计算该次 Cox 评分（默认 `oob_min_event = 5`）。

**常见问题：** 如果 Cox 模型拟合过程中出现收敛警告，建议使用 `glmnet` ≥ 5.2，该版本修正了 Efron 方法处理并列事件时间时的数值计算问题。也可以通过 `learner = omicsbag_glmnet(cox_ties = "breslow")` 指定 Breslow 近似方法。

### 配置基学习器

默认基学习器为 LASSO（`alpha = 1`），通过内部四折交叉验证选择 `lambda.min`。使用 Elastic Net 时，可选择 0 与 1 之间的固定 alpha 值。以下示例使用五折内部交叉验证，并选择交叉验证误差最小值一个标准误范围内的最大 lambda。Alpha 控制 L1/L2 惩罚的混合比例，特征先验和组学块先验控制不同特征之间的相对惩罚。

```r
en <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  learner = omicsbag_glmnet(alpha = 0.5, lambda_type = "lambda.1se"),
  nfolds = 5, bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(en)
```

如果希望自动选择 Elastic Net 的 alpha，在 `omicsbag_glmnet()` 中直接通过 `alpha_grid` 指定候选值，并使用 `alpha_selection = "cv.min"` 根据训练数据的交叉验证误差选择 alpha。选出的 alpha 用于后续 Bootstrap 拟合：

```r
en_auto <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  learner = omicsbag_glmnet(
    alpha_grid = c(0.2, 0.4, 0.6, 0.8),
    alpha_selection = "cv.min", lambda_type = "lambda.min"
  ),
  nfolds = 5, bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(en_auto)
```

## 2. 可选模块

各模块均可独立启用。除非另有说明，下方示例均复用已准备好的二分类 RNA 数据；多组学示例则使用整合后的矩阵。

### 2.1 多组学整合与组学规模先验

#### 样本匹配与预处理

联合分析使用一个样本 × 特征矩阵，每个最终纳入的样本必须在所有参与整合的组学块中具有测量数据。采用默认交集策略时，**无需提前手动筛选配对样本**。但各组学与临床数据必须使用一致的样本 ID，每个输入矩阵均应非空、为有限数值，且样本及特征 ID 唯一。软件在匹配前会检查输入矩阵，因此即使某个样本之后会被剔除，也需要在整合前处理其中的缺失值。

| `sample_policy` | 各组学样本集合不同时的处理方式 |
| --- | --- |
| `"intersect"`（默认） | 仅保留所有组学共有的样本 ID，按第一个组学的样本顺序排列；丢弃样本时发出警告；无共有样本时报错。 |
| `"error"` | 要求样本 ID 集合完全一致；样本顺序不同时自动对齐；任一组学缺少样本即报错。 |

例如，RNA 有 100 个样本、蛋白组有 80 个样本，二者共有 70 个样本 ID，默认整合后保留 70 个样本，剔除 30 个仅有 RNA 数据的样本及 10 个仅有蛋白组数据的样本。该函数不取样本并集、不对缺失的整个组学进行插补，也不会按行位置直接配对。应检查保留队列中的样本损失、类别不平衡及潜在选择偏倚。如果完整配对样本分析不适合研究设计，可考虑分别进行单组学分析，或采用专门针对组学模态缺失设计的方法。

#### 定义组学块名称并合并数据

在调用 `integrate_omics_data()` 时，直接在 `list()` 中定义组学块名称。例如，`list(RNA = t(rna), PROTEIN = t(protein))` 中等号左侧的 `RNA` 和 `PROTEIN` 是用户指定的名称，右侧是相应的数值矩阵（原始 CSV 以特征为行，因此这里使用 `t()` 转置）。名称不是软件规定的固定参数值，可以改为 `transcriptome`、`protein_panel` 等；每个名称必须唯一、非空，且不能包含分隔符 `prefix_sep`（默认 `::`）。原始特征 ID 也不能包含该分隔符。

软件将名称作为特征前缀，并通过 `blocks$omics_groups` 返回各特征所属的组学块。例如：

| `list()` 中指定的名称 | 原始特征 | 合并后特征 ID |
| --- | --- | --- |
| `RNA` | TP53 | `RNA::TP53` |
| `PROTEIN` | TP53 | `PROTEIN::TP53` |
| `transcriptome` | TP53 | `transcriptome::TP53` |

下面使用 `RNA` 和 `PROTEIN` 作为统一的示例名称。若要添加第三个配对组学，可在同一列表中增加 `METHYLATION = t(meth)`（假设 `meth` 已载入）。

如果希望使用自定义组学块名称，可以直接在命名列表中设置：

```r
protein <- read_assay(file.path(example_dir, protein_file))
named_blocks <- integrate_omics_data(
  list(
    transcriptome = t(rna),
    protein_panel = t(protein)
  ),
  sample_policy = "intersect", prefix_sep = "::"
)

head(named_blocks$omics_groups)
```

该代码会生成 `transcriptome::TP53` 和 `protein_panel::TP53` 等特征 ID。使用网络先验时，可用 `omics_type = c(transcriptome = "RNA", protein_panel = "PROTEIN")` 映射到标准组学类型；自定义规模权重时使用相同名称，例如 `omics_weights = c(transcriptome = 1, protein_panel = 1.5)`。

```r
protein <- read_assay(file.path(example_dir, protein_file))

# Inspect overlap before integrating (input CSVs have samples in columns).
shared <- intersect(colnames(rna), colnames(protein))
length(shared)
setdiff(colnames(rna), shared)
setdiff(colnames(protein), shared)

# Default: align and keep common samples, even when sample sets differ.
blocks <- integrate_omics_data(
  list(RNA = t(rna), PROTEIN = t(protein)),
  sample_policy = "intersect", prefix_sep = "::"
)
blocks$sample_report
blocks$sample_ids
head(blocks$feature_map)

# Clinical matching is separate; every retained sample needs an outcome.
stopifnot(all(blocks$sample_ids %in% rownames(clinical)))
se_multi <- make_se(t(blocks$matrix), clinical)
```

#### 可选：预先筛选配对样本并严格合并

如果希望显式控制纳入分析的队列，可先获取各组学与临床数据共有的样本 ID，剔除所选结局缺失的样本，再执行严格匹配。以下以二分类结局为例，组学块名称沿用上方定义：

```r
paired <- Reduce(intersect, list(colnames(rna), colnames(protein),
                                rownames(clinical)))
paired <- paired[!is.na(clinical[paired, "response"])]
stopifnot(length(paired) > 0)
blocks_strict <- integrate_omics_data(
  list(RNA = t(rna[, paired, drop = FALSE]),
       PROTEIN = t(protein[, paired, drop = FALSE])),
  sample_policy = "error", prefix_sep = "::"
)
se_multi_strict <- make_se(t(blocks_strict$matrix), clinical)
```

`integrate_omics_data()` 负责样本对齐及特征 ID 前缀处理，不负责组学归一化、批次校正、特征过滤或缺失值插补。对于两个以上的组学块，函数计算所有组学块的样本交集。输入矩阵以样本为行；传入 `SummarizedExperiment` 前，需要转置整合后的矩阵，使其以特征为行。

#### 不启用规模校正的联合分析

```r
multi_baseline <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups, size_prior = "none",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(multi_baseline)
```

#### 启用组学规模先验

默认 `size_prior = "none"`，即不启用组学块规模校正。设置 `size_prior = "stabilized"` 可根据各组学块中符合条件的候选特征数量调整相对惩罚。校正强度由 `size_gamma` 控制，取值范围为 0–1（默认 0.25；设置为 0 时不进行规模校正）。

```r
multi <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups, size_prior = "stabilized", size_gamma = 0.25,
  bootstrap_replicates = 20, seed = 1
)

multi$settings$size_prior_block_weights
```

在本示例中，规模较小的蛋白组块获得较高的先验权重。

| 组学块 | 候选特征数 | 先验权重 |
|---|---:|---:|
| RNA | 16 | 0.9167 |
| PROTEIN | 4 | 1.0833 |

较高的先验权重对应较低的相对模型惩罚，从而调节不同组学块中特征之间的选择竞争。

#### 比较规模校正前后的结果

比较启用组学规模先验前后的特征选择频数：

```r
comparison <- merge(
  multi_baseline$results[, c("feature", "frequency")],
  multi$results[, c("feature", "frequency")],
  by = "feature", all = TRUE,
  suffixes = c("_baseline", "_prior")
)

comparison$frequency_baseline[is.na(comparison$frequency_baseline)] <- 0
comparison$frequency_prior[is.na(comparison$frequency_prior)] <- 0

comparison$delta_frequency <-
  comparison$frequency_prior - comparison$frequency_baseline

comparison[order(-comparison$delta_frequency), ]
```

下表展示部分特征在规模校正前后的选择频数。

| Feature | Baseline | Size prior | Difference |
|---|---:|---:|---:|
| PROTEIN::AKT1 | 13 | 16 | +3 |
| PROTEIN::MAPK1 | 2 | 4 | +2 |
| PROTEIN::TP53 | 20 | 20 | 0 |
| PROTEIN::EGFR | 20 | 20 | 0 |
| RNA::AKT1 | 13 | 11 | −2 |
| RNA::BRAF | 6 | 4 | −2 |

在本示例中，组学规模先验提高了部分蛋白组特征的选择频数，同时保持了相近的平均 Bootstrap 模型大小（9.45 vs. 9.20），体现了规模先验对跨组学特征选择竞争的调节作用。

#### 查看与导出结果

查看特征的共识排序，并提取最终筛选出的特征：

```r
head(multi$results[, c("feature", "frequency", "score")])

selected <- omicsbag_selected_features(multi)
selected
```

下表展示特征排序结果的前六行。在默认 Frequency 聚合下，`frequency` 统计选中该特征的 Bootstrap 拟合次数，`score` 与该频数相等。

| Feature | Frequency | Score |
|---|---:|---:|
| RNA::TP53 | 20 | 20 |
| RNA::MYC | 20 | 20 |
| PROTEIN::TP53 | 20 | 20 |
| PROTEIN::EGFR | 20 | 20 |
| PROTEIN::AKT1 | 16 | 16 |
| RNA::STAT3 | 12 | 12 |

在本示例中，默认 CEP 筛选规则在不启用规模先验时筛选出 4 个特征，启用规模先验后筛选出 11 个特征。最终特征集合取决于共识排序及相应的截断位置。

将最终筛选出的特征及完整排序结果分别导出：

```r
writeLines(selected, "selected_features.txt")

write.csv(
  multi$results, "feature_ranking.csv",
  row.names = FALSE
)
```

`selected_features.txt` 包含最终入选的特征 ID，每行一个；`feature_ranking.csv` 包含完整的特征排序及筛选信息。

#### 自定义组学规模先验权重

除根据组学块规模自动计算权重外，还可以设置 `size_prior = "custom"` 手动指定各组学块的相对权重。

`omics_weights` 的名称必须与整合时定义的组学块名称一致，每个组学块对应一个正值。以下示例将 RNA 和 PROTEIN 的相对权重分别设置为 1 和 1.5。

```r
custom_size <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  size_prior = "custom", omics_weights = c(RNA = 1, PROTEIN = 1.5),
  bootstrap_replicates = 20, seed = 1
)

custom_size$settings$size_prior_block_weights
omicsbag_selected_features(custom_size)
```

用户可以根据研究目标、组学数据质量或已有生物学知识设置相对权重。

### 2.2 网络先验

#### 安装配套数据包

基础分析、规模校正及 OOB 加权仅需 OmicsBag 主软件包。对于自动构建人类网络先验的分析，请从 [v1.0.0 发布页面](https://github.com/zhaoqlab/OmicsBag/releases/tag/v1.0.0) 下载 `OmicsBagNetworkData_1.0.0.tar.gz`，下载后通过本地文件的完整路径安装（将示例路径替换为实际路径）：

```r
install.packages(
  "/the/path/to/package/OmicsBagNetworkData_1.0.0.tar.gz",
  repos = NULL, type = "source"
)
packageVersion("OmicsBagNetworkData")
```

也可直接使用 GitHub Release 的附件 URL 远程安装，无需手动下载。由于数据包较大，下面适当延长下载超时；本地安装和远程安装任选其一。

```r
options(timeout = max(1200, getOption("timeout")))
remotes::install_url(
  "https://github.com/zhaoqlab/OmicsBag/releases/download/v1.0.0/OmicsBagNetworkData_1.0.0.tar.gz",
  upgrade = "never"
)
```

若远程下载失败，请通过浏览器下载附件后按上述本地安装方式操作。

手动模式可以使用本地快照及显式指定的注释资源包；仅使用自定义来源时，若提供显式特征映射，可在不安装配套数据包的情况下运行。对于需要自动发现内置人类网络资源的示例，请安装配套数据包。

#### 选择网络先验模式

| 模式 | 功能 | 用户需提供的内容 |
|---|---|---|
| `none` | 不使用网络证据 | 无 |
| `auto` | 使用兼容的内置人类网络资源 | `OmicsBagNetworkData` |
| `manual` | 按需组合内置来源与自定义来源 | 来源名称、权重；按需提供本地快照或自定义来源 |
| `custom` | 使用用户定义的证据表 | `omicsbag_custom_source()` 对象 |

#### 内置网络来源名称

`network_sources` 接受以下预定义适配器名称：

| 来源名称 | 证据类型 | 公开自动资源 | 手动输入 |
|---|---|---|---|
| `STRING` | 蛋白/基因相互作用 | 是，需安装 `OmicsBagNetworkData` | 可选本地 STRING 快照 |
| `Reactome` | 通路成员关系 | 是，需安装 `OmicsBagNetworkData` | 可选本地 Reactome 快照 |
| `SIGNOR` | 信号传导关系 | 是，需安装 `OmicsBagNetworkData` | 可选本地 SIGNOR 快照 |
| `KEGG` | 通路成员关系 | 无公开内置快照 | 用户提供 KEGG 快照 |
| `TargetScan` | miRNA 靶标评分 | 无公开内置评分快照 | 用户提供 TargetScan 快照 |
| `Hetionet` | 疾病特异性网络证据 | 无默认自动资源 | 用户提供 Hetionet 快照及疾病 ID |

这些名称用于选择 OmicsBag 内置的解析器和评分适配器，并非任意数据库标签。在手动模式中，也可选择通过 `custom_sources` 定义的自定义来源。对于采用其他格式或评分模型的数据库，使用 `network_prior = "custom"`，并通过 `omicsbag_custom_source()` 定义来源。

#### 支持的组学类型及默认网络配置

`omics_type` 指定网络模块使用的组学类型。软件会统一处理大小写、空格、下划线及连字符，并将支持的别名转换为标准类型。推荐直接使用下表中的标准名称。

| 标准类型 | 支持的输入示例 | 默认来源及初始权重 |
|---|---|---|
| `RNA` | `RNA`, `RNA-seq`, `transcriptome`, `transcriptomics`, `gene_expression` | STRING 1/2、Reactome 1/2 |
| `PROTEIN` | `PROTEIN`, `PROT`, `proteomics`, `RPPA` | STRING 1/3、SIGNOR 1/3、Reactome 1/3 |
| `PHOSPHOPROTEIN` | `PHOSPHOPROTEIN`, `PHOS`, `PHOSPHO`, `phosphoproteomics` | SIGNOR 1/2、STRING 1/2 |
| `METHYLATION` | `METHYLATION`, `METH`, `DNA methylation` | STRING 1/2、Reactome 1/2（需要基因映射） |
| `CNV` | `CNV`, `CNA`, `copy_number`, `copy_number_alteration` | STRING 1/2、Reactome 1/2 |
| `MUTATION` | `MUTATION`, `MUT`, `SNV` | STRING 1/2、Reactome 1/2 |
| `MIRNA` | `MIRNA`, `microRNA` | 无；可通过 manual 使用 TargetScan |
| `METABOLOMICS` | `METABOLOMICS`, `METAB`, `metabolite` | 无；可使用自定义证据 |

自动模式按组学类型选择内置人类网络资源，并对不同证据类别赋予相等权重；同一类别内的来源平分该类别权重。表中为所有默认来源均可用且保留时的初始配置，实际权重根据保留来源重新计算。

`auto` 模式使用预设来源组合，不接受 `network_sources`、`network_source_weights` 或 `custom_sources`；如需指定来源及权重，请使用 `manual`。

对于 miRNA，公开数据包不包含 TargetScan，直接使用 `auto` 会报错；可使用 `manual` 并提供 TargetScan 快照、来源权重和必要映射，或使用 `custom`。代谢组及未识别的类型没有默认网络来源，可使用适合的自定义证据。若其他组学块仍保留有效网络来源，无默认来源的块可保持中性；若整个分析没有可用来源，则拟合停止。Hetionet 不在任何默认配置中；显式提供疾病 ID 和本地快照可在适用组学中启用该来源。

#### 单组学数据的自动网络先验

安装配套数据包后，查看默认配置并检查实际候选特征的证据覆盖率。`network_preflight()` 使用 `network_mode`，而 `OmicsBag()` 使用 `network_prior`。

```r
omicsbag_network_defaults("RNA")
pre <- network_preflight(
  rownames(rna), omics_type = "RNA", network_mode = "auto",
  strength = 0.25, lower = 0.5, upper = 2
)
pre$source_summary[, c("source", "coverage", "status", "effective_weight")]

net <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "auto", omics_type = "RNA",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(net)
```

#### 主要参数设置

| 参数 | `OmicsBag()` 中的默认值 | 用途 |
| --- | --- | --- |
| `network_prior` | `"none"` | 显式启用 `auto`、`manual` 或 `custom` 模式。 |
| `omics_type` | `NULL` | 组学类型；单组学时显式指定，或提供从组学块名称到标准类型的命名向量。 |
| `network_strength` | `0.25` | 证据到先验权重转换的强度（0 对应中性权重；支持范围 0–20）。 |
| `network_min_coverage` | `0.05` | 保留网络来源所需的最低模型特征证据覆盖率。 |
| `final_prior_bounds` | `c(0.5, 2)` | 最终特征先验权重的上下限；下限须大于 0 且小于 1，上限须大于 1。 |
| `network_source_error_action` | `"warn_exclude"`（自动发现；显式提供快照、映射、注释资源包、来源、来源权重或来源选项时默认 `"error"`） | 控制可排除来源的评分失败处理；手动模式下指定来源缺失、评分失败或覆盖不足时停止。 |
| `feature_mapping` | `NULL` | 可选的显式特征到靶标映射。 |
| `annotation_bundle` | `NULL` | 按需使用内置人类注释资源；也可提供兼容的本地资源包。 |
| `network_sources`, `network_source_weights` | `NULL` | 手动模式中指定来源及命名的正权重。 |
| `network_snapshots` | `NULL` | 自动发现包内资源或覆盖指定来源路径。 |
| `network_options` | `NULL` | 以命名列表提供各来源特异性的评分参数。 |
| `custom_sources`, `hetionet_disease_id` | `NULL` | 提供外部证据或在适用时启用疾病特异性 Hetionet 评分。 |

上述预检查示例显式传入 `strength = 0.25, lower = 0.5, upper = 2`，以匹配主拟合函数。底层预检查辅助函数具有独立的默认边界（`0.75` 和 `4/3`）。

例如，可以修改 STRING 的置信度阈值或 Opsahl 度/强度指数参数：

```r
net_tuned <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "auto", omics_type = "RNA",
  network_options = list(STRING = list(score_threshold = 700, centrality_alpha = 0.5)),
  network_strength = 0.25, network_min_coverage = 0.05,
  final_prior_bounds = c(0.5, 2), network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)
net_tuned$network_audit$source_summary
```

STRING 阈值基于原始 0–1000 评分尺度（默认 700），而非转换后的 0–1 尺度。来源特异性的参数可能触发基于原始快照重新评分，而非使用内置预计算缓存，因此需保证相应快照可读。

#### 多组学数据的自动网络先验

`omics_type` 将用户定义的组学块名称映射到软件支持的标准网络组学类型。等号左侧必须与 `integrate_omics_data()` 中的组学块名称一致，右侧为标准组学类型。例如，自定义名称 `transcriptome` 和 `protein_panel` 对应 `omics_type = c(transcriptome = "RNA", protein_panel = "PROTEIN")`。以下沿用前面的 `RNA` 和 `PROTEIN`。

```r
multi_net <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "auto", size_prior = "none",
  bootstrap_replicates = 20, seed = 1
)
multi_net$network_audit$source_summary
omicsbag_selected_features(multi_net)
```

RNA 和 PROTEIN 分别使用各自的默认来源配置：RNA 为 STRING 和 Reactome，PROTEIN 为 STRING、SIGNOR 和 Reactome。查看 `source_summary` 中的 `block`、`source`、`coverage`、`status` 和 `effective_weight`，确认各组学块实际保留的来源及权重。若组学块名称本身为可识别类型，也可由软件推断类型；自定义名称建议显式映射。

#### 联合使用网络先验与组学规模先验

`network_prior = "auto"` 按组学块生成网络证据先验；`size_prior = "stabilized"` 根据各组学块的候选特征数量生成规模先验。两者可独立启用，也可同时使用。

```r
multi_net_size <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "auto", size_prior = "stabilized", size_gamma = 0.25,
  bootstrap_replicates = 20, seed = 1
)

multi_net_size$network_audit$source_summary
multi_net_size$settings$size_prior_block_weights
head(multi_net_size$network_prior$weights)
head(multi_net_size$penalty_factor)
omicsbag_selected_features(multi_net_size)
```

`effective_weight` 是组学块内的网络来源权重，`size_prior_block_weights` 是组学规模权重，`network_prior$weights` 是网络证据转换后的特征层面先验权重。两种先验同时启用时，软件将特征层面的两类权重按等权几何平均组合，进行中心化和边界约束后转换为模型惩罚。`penalty_factor` 返回完整候选特征的模型惩罚因子。网络先验与 `prior_features`、`prior_weights` 互斥。

对于整合后的数据，显式映射中的特征 ID 必须包含组学块前缀，详见[特征映射](#将组学特征映射到网络靶标)。若不同组学块需要不同的内置来源或自定义证据，请参见[为不同组学块指定网络来源与权重](#为不同组学块指定网络来源与权重)。

#### 手动选择内置来源

使用手动模式选择部分数据库或设置自定义来源权重。以下示例仅使用配套数据包提供的资源：

```r
net_manual <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "manual", omics_type = "RNA",
  network_sources = c("STRING", "Reactome"),
  network_source_weights = c(STRING = 2, Reactome = 1),
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)
net_manual$network_audit$source_summary
```

权重在每个组学块内进行归一化；两个来源均保留时，STRING 和 Reactome 的权重分别为 2/3 和 1/3。如仅使用自定义先验，请参考完整的[自定义 RNA 示例](#基于内置-rna-数据构建自定义先验)。关于平台特异性的 ID 映射或本地快照（KEGG、TargetScan、Hetionet），请参见[高级网络配置](#4-高级网络配置)。

### 2.3 OOB 聚合

#### 默认 Frequency 聚合

默认不启用 OOB。基础调用返回单个拟合结果对象；使用 `$results` 查看排序表，使用 `omicsbag_selected_features()` 提取入选特征集合。

```r
freq <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  aggregation = "frequency", bootstrap_replicates = 20, seed = 1
)
head(freq$results)
```

#### 仅启用 OOB 加权

```r
oob <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  aggregation = "oob", oob_score_metric = "auc", oob_weight_strategy = "raw",
  bootstrap_replicates = 20, seed = 1
)
head(oob$results)
omicsbag_selected_features(oob)
oob$settings$aggregation
oob$settings$aggregation_fallback_reason
table(oob$bootstrap$summary$oob_failure_reason, useNA = "ifany")
```

`aggregation = "oob"` 返回单个拟合结果，而不是包含 Frequency 和 OOB 拟合结果的列表。启用 OOB 后，默认加权策略为 `raw`。

| 策略 | 作用 |
| --- | --- |
| `raw`（默认） | 使用原始的非负预测技能权重。 |
| `rank` | 对正权重进行排序，并将其均值归一化至 1。 |
| `shrink` | 将有效 Bootstrap 的权重向等权投票收缩；无效 Bootstrap 的权重仍为 0。 |

使用 `shrink` 时，可设置 `oob_gamma`（默认 0.25，范围 0–1）和 `oob_weight_bounds`（默认 `c(0.75, 1.25)`）。

| 结局类型 | OOB 预测技能指标 |
| --- | --- |
| Binomial | 高于随机水平的 AUC（默认），或相对于袋内类别比例模型的 Brier 技能分数 |
| Gaussian | 相对于袋内均值模型的预测技能分数 |
| Cox | 高于随机水平的 C-index |
| Poisson | 相对于袋内均值的、基于偏差（deviance）的预测技能分数 |
| Multinomial | Log-loss 技能分数（默认）、Brier 技能分数或高于多数类别基线的准确率 |
| Mgaussian | 各响应变量预测技能分数的平均值 |

二分类结局使用 `oob_score_metric = "auc"` 或 `"brier"`；多分类结局使用 `oob_multiclass_metric = "logloss"`、`"brier"` 或 `"accuracy"`。`oob_min_class = 5` 和 `oob_min_event = 5` 分别为分类及生存结局的默认 OOB 评分阈值。 Cox 分析要求每个参与评分的 bag 至少含有 5 个袋外事件。可用上例的诊断表查看各 bag 的评分情况。

#### 从同一 Bootstrap 集成返回两种排序结果

`aggregation = "both"` 基于同一组 Bootstrap 拟合返回两种排序。Frequency 统计特征选择次数，OOB 聚合根据每次拟合在该次重采样未抽中样本上的预测性能对其投票加权。通过 `oob_weight_strategy` 选择 `"raw"`、`"rank"` 或 `"shrink"`。OOB 要求有放回抽样、固定 alpha（不使用 `alpha_grid`）且不使用 `cv_group`。`both` 支持 CEP 和 PST，不支持 PERT，并要求 `permutation = FALSE`。此处每次 Bootstrap 的 AUC 用于确定投票权重。评估入选特征集合的预测性能时，应在留出样本上评价，并在每个训练集划分内重新进行特征选择。

```r
both <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  aggregation = "both", oob_score_metric = "auc", oob_weight_strategy = "rank",
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(both$frequency)
if (!is.null(both$oob)) {
  print(head(both$oob$results[, c("feature", "frequency", "score")]))
  print(omicsbag_selected_features(both$oob))
}
```

| 返回对象 | 访问方式 |
| --- | --- |
| Frequency 分支 | `both$frequency$results`、`omicsbag_selected_features(both$frequency)` |
| OOB 分支 | 非 NULL 时使用 `both$oob$results`、`omicsbag_selected_features(both$oob)` |
| 共享拟合信息 | `both$shared`（Bootstrap、调参、惩罚及网络信息） |
| 整体配置 | `both$settings` |

如果所有 OOB 权重均为 0，单独运行 OOB 时将返回 Frequency 回退结果，并在设置中记录原因。在 `both` 模式中，Frequency 分支仍然可用，而 `both$oob` 为 `NULL`。解释 `score` 前请检查实际生效的聚合方式。

## 3. 特征筛选阈值（cutoff）

| 规则 | 特征集合筛选方式 | 需要查看的结果 |
| --- | --- | --- |
| CEP（默认） | 在排序分数曲线中寻找拐点。 | 实际生效的方法，以及未保留拐点时的回退原因。 |
| Frequency-PST | 在 Frequency 聚合下，基于共同的二项分布零假设检验整数选择频数；校正值作为探索性筛选阈值。 | `frequency`、`pst_p_value` 和 `pst_p_adjust`。 |
| OOB-PST | 将各特征的 OOB 加权选择率转换为有效 Bootstrap 次数尺度下的等效计数（按半入法取整），再应用二项分布 PST 算子。该方法仍属探索性。 | `weighted_selection_rate`、`pst_equivalent_count`、`pst_p_value`、`pst_p_adjust` 和 `fit$inference$pst$calibration`。 |
| PERT | 置换结局后重复执行特征选择，使用 Frequency 聚合。 | 结果表中的经验 `p_value` 和校正后的 `p_adjust`。 |

### CEP：默认的拐点筛选方法

```r
cep <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  selection_method = "CEP", cep_elbow = "middle", kneedle_sensitivity = 10,
  bootstrap_replicates = 20, seed = 1
)
omicsbag_selected_features(cep)
cep$settings$selection_method_effective
```

`cep_elbow` 可设置为 `"first"`、`"middle"`（默认）或 `"last"`。如果 CEP 无法识别拐点，OmicsBag 将回退至 PST 并记录回退信息。入选特征集合可能为空。

### PST 与 PERT：统计筛选规则

首个 RNA 示例采用 CEP。若需对相同输入应用 PST 或 PERT：

```r
pst <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  selection_method = "PST", bootstrap_replicates = 20, seed = 1
)
head(pst$results[, c("feature", "pst_p_value", "pst_p_adjust")])

pert <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  selection_method = "PERT", aggregation = "frequency",
  bootstrap_replicates = 20, permutation_replicates = 20,
  max_permutation_replicates = 20, seed = 1
)
omicsbag_selected_features(pert)
```

PERT 适用于 Frequency 聚合；请使用固定 alpha、非分组交叉验证及无结局依赖过滤的设置。本例最多尝试 20 次置换，若有效置换不足 20 次会报错。正式分析应按所需的 P 值分辨率选择置换次数。

### 检查实际筛选规则与回退信息

如果入选特征集合为空，请查看 `single$status$inference`、`single$settings$selection_method_effective` 和 `single$settings$cutoff_fallback_reason`。对于组合拟合，应查看相应分支中的这些字段。

## 4. 高级网络配置

以下章节进一步介绍网络模块的平台特异性映射、来源组合及外部数据库格式。请先运行第 1 节的输入初始化代码。本地快照路径和自定义文件均为模板，需由用户提供。

### 将组学特征映射到网络靶标

以下表格说明映射文件的结构。请使用经过验证、与数据平台及注释版本相匹配的标识符。

#### 映射文件格式要求

创建一个名为 `feature_mapping.tsv` 的制表符分隔文件：

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| ENSG00000141510.17 | RNA | TP53 | symbol |
| ENSG00000146648.15 | RNA | EGFR | symbol |
| A05000 | PROTEIN | EGFR | symbol |
| A02000 | PROTEIN | AKT1 | symbol |
| probe_A | METHYLATION | TP53 | symbol |
| probe_B | METHYLATION | TP53 | symbol |
| hsa-miR-21-5p | MIRNA | miR-21 | targetscan_family |

| 列名 | 含义 | 示例 |
|---|---|---|
| `feature_id` | 组学矩阵中的确切行名 | `A05000` |
| `omics_type` | 组学类型 | `PROTEIN` |
| `target_id` | 生物学/网络靶标 | `EGFR` |
| `target_id_type` | 标识符命名空间 | `symbol` |

必需列为 `feature_id`、`omics_type` 和 `target_id`。为保证分析可复现，强烈建议提供 `target_id_type`。常用取值包括 `symbol`、`ensembl_gene`、`entrez`、`uniprot`、`methylation_probe`、`mature_name`、`targetscan_family` 和 `raw`。

#### 一对多映射

一个特征可能映射到多个基因。例如，可使用多行表示一个甲基化探针：

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| probe_A | METHYLATION | TP53 | symbol |
| probe_A | METHYLATION | MDM2 | symbol |

OmicsBag 保留一对多映射关系，对各靶标分别评分，再将来源证据取平均并映射回原始模型特征。即使映射至同一个基因，不同 RPPA 特征也仍然独立保留：

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| AKT_pS473 | PHOSPHOPROTEIN | AKT1 | symbol |
| AKT_pT308 | PHOSPHOPROTEIN | AKT1 | symbol |
| AKT_total | PROTEIN | AKT1 | symbol |

软件包内置 RNA 示例的行名为基因符号。下方代码创建的映射文件也可用于后续手动 RNA 网络先验示例。对于带组学前缀的多组学数据，应使用完整的矩阵行名作为 `feature_id`。

```r
mapping <- data.frame(
  feature_id = rownames(rna), omics_type = "RNA",
  target_id = rownames(rna), target_id_type = "symbol"
)
write.table(mapping, "feature_mapping.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
report <- network_preflight(rownames(rna), omics_type = "RNA", feature_mapping = mapping)
report$source_summary[, c("source", "coverage", "status", "effective_weight")]
```

覆盖率表示组学特征中具有可用来源证据的比例。请检查各保留来源的状态及实际生效权重。以下情况需要区分：

- 特征可能成功映射到已知基因，但在某个保留来源中缺少证据；该来源对该特征提供中性证据。
- 如果来源整体覆盖率低于阈值，或快照无法读取，且允许排除该来源，则后续来源组合将不纳入该来源。
- 在下方手动模式示例中，`network_source_error_action = "error"` 使来源失败时停止拟合，而不是排除该来源。

### 手动组合网络来源

#### 使用固定权重组合内置来源

`auto` 使用软件包预设的组学特异性配置。如果希望自行选择网络来源及其相对权重，请使用 `network_prior = "manual"`。手动模式可从已安装的 `OmicsBagNetworkData` 中自动发现内置网络资源。

以下示例沿用前面构建的 RNA 数据及特征映射表，将 STRING 和 Reactome 的权重分别设为 3/4 和 1/4。

```r
fit_mixed_sources <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "manual", omics_type = "RNA",
  network_sources = c("STRING", "Reactome"),
  network_source_weights = c(STRING = 0.75, Reactome = 0.25),
  feature_mapping = mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)

fit_mixed_sources$network_audit$source_summary
head(fit_mixed_sources$network_prior$weights)
omicsbag_selected_features(fit_mixed_sources)
```

当两个来源均被保留时，其实际生效权重如下：

| 网络来源 | 实际生效权重 |
|---|---:|
| STRING | 0.75 |
| Reactome | 0.25 |

`network_source_weights` 接受命名的正数向量，软件自动将权重归一化，因此 `c(STRING = 3, Reactome = 1)` 与上述权重配置等价。权重名称应与选定的来源名称一致。若无需使用某个来源，直接将其从来源列表及权重向量中移除。

当不同组学块需要不同的来源组合时，可将 `network_sources` 和 `network_source_weights` 设置为命名列表，分别指定各组学块的网络来源及相对权重。权重在各组学块内独立归一化。

`source_summary` 中的 `effective_weight` 表示网络来源在所属组学块内的实际贡献；`network_prior$weights` 则返回转换并组合后的特征层面网络先验权重。

手动模式还支持通过 `network_snapshots` 引入本地数据库资源或覆盖指定来源的快照路径，具体配置见[本地数据库快照格式](#本地数据库快照格式)。

#### 将自定义来源与内置数据库结合

`custom_sources` 有两种用法：

| 配置 | 含义 |
|---|---|
| `network_prior = "custom"` | 自动组合适用的自定义来源，不使用内置来源 |
| `network_prior = "manual"` 加 `custom_sources` | 按用户指定权重显式组合自定义来源与内置来源 |

因此，如果希望一个自定义证据表与 STRING、Reactome 各贡献三分之一的先验权重，应使用手动模式，并在 `network_sources` 与 `network_source_weights` 中均包含自定义来源名称：

```r
my_interactions <- omicsbag_custom_source(
  data.frame(
    source_id = c("TP53", "EGFR", "KRAS"),
    target_id = c("MDM2", "GRB2", "BRAF"),
    weight = c(0.92, 0.85, 0.80),
    stringsAsFactors = FALSE
  ),
  evidence_type = "interaction",
  id_type = "target_id"
)

fit_custom_plus_built_in <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "manual",
  omics_type = "RNA",
  network_sources = c("my_interactions", "STRING", "Reactome"),
  network_source_weights = c(
    my_interactions = 1/3,
    STRING = 1/3,
    Reactome = 1/3
  ),
  custom_sources = list(my_interactions = my_interactions),
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 20,
  seed = 1
)

fit_custom_plus_built_in$network_audit$source_summary
head(fit_custom_plus_built_in$network_prior$weights)
omicsbag_selected_features(fit_custom_plus_built_in)
```

自定义来源不得使用 `STRING`、`KEGG` 或 `Reactome` 等内置名称。若希望使用其他组合，请修改上述完整 `OmicsBag()` 调用中与来源相关的三个参数，而不是将这些参数作为独立赋值语句运行。

相同规则仍然适用：命名的本地快照路径仅覆盖对应的内置来源，未指定的内置来源则从 `OmicsBagNetworkData` 中发现。选定的来源名称与权重名称必须完全匹配。

#### 为不同组学块指定网络来源与权重

`network_prior` 是整个模型的配置，而不是逐组学块设置的参数。若希望 RNA 使用默认内置来源、蛋白组使用自定义证据，应选择 `manual`，并通过命名列表分别设置各组学块的来源和权重。手动模式仍可自动发现已安装数据包中的内置快照，但与 `auto` 的预计算缓存路径不一定相同。

以下示例沿用前面的 `blocks` 和 `se_multi`。RNA 使用 STRING 与 Reactome（各 1/2），PROTEIN 仅使用 `custom_protein`（权重 1）。自定义评分仅用于演示，较高评分表示较强证据。内置 toy 数据的原始特征 ID 均为基因符号，因此将 `blocks$feature_mapping` 的 `target_id_type` 显式设为 `"symbol"`；实际数据应使用与平台匹配的标识符。`omics_groups` 和 `omics_type` 将自定义来源限定于指定蛋白组块。

```r
protein_scores <- data.frame(
  feature_id = c("TP53", "EGFR", "AKT1"),
  score = c(0.9, 0.7, 0.5)
)
custom_protein <- omicsbag_custom_source(
  protein_scores, evidence_type = "feature_score",
  id_type = "target_id", score_direction = "higher",
  omics_type = "PROTEIN", omics_groups = "PROTEIN"
)

multi_mapping <- blocks$feature_mapping
multi_mapping$target_id_type <- "symbol"

multi_mixed <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "manual",
  network_sources = list(
    RNA = c("STRING", "Reactome"),
    PROTEIN = "custom_protein"
  ),
  network_source_weights = list(
    RNA = c(STRING = 1, Reactome = 1),
    PROTEIN = c(custom_protein = 1)
  ),
  custom_sources = list(custom_protein = custom_protein),
  feature_mapping = multi_mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)

multi_mixed$network_audit$source_summary
omicsbag_selected_features(multi_mixed)
```

| 组学块 | 来源 | 归一化来源权重 |
|---|---|---|
| RNA | STRING、Reactome | 1/2、1/2 |
| PROTEIN | custom_protein | 1 |

若希望蛋白组同时使用内置网络与自定义来源，可在同一手动模式中组合四个来源：

```r
multi_mixed_plus <- OmicsBag(
  se_multi, outcome = "response", family = "binomial", positive_class = "R",
  omics_groups = blocks$omics_groups,
  omics_type = c(RNA = "RNA", PROTEIN = "PROTEIN"),
  network_prior = "manual",
  network_sources = list(
    RNA = c("STRING", "Reactome"),
    PROTEIN = c("STRING", "SIGNOR", "Reactome", "custom_protein")
  ),
  network_source_weights = list(
    RNA = c(STRING = 1, Reactome = 1),
    PROTEIN = c(STRING = 1, SIGNOR = 1, Reactome = 1, custom_protein = 1)
  ),
  custom_sources = list(custom_protein = custom_protein),
  feature_mapping = multi_mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 20, seed = 1
)

multi_mixed_plus$network_audit$source_summary
omicsbag_selected_features(multi_mixed_plus)
```

所有来源均保留时，归一化后 RNA 的两个来源各占 1/2，PROTEIN 的四个来源各占 1/4。各组学块内的权重独立归一化；实际生效权重及覆盖率以 `network_audit$source_summary` 为准。若还需要组学规模校正，可在上述调用中加入 `size_prior = "stabilized", size_gamma = 0.25`。

### 自定义证据表

当证据来源不属于内置适配器时，使用 `network_prior = "custom"`。支持数据框、TSV/TXT、CSV、JSON、JSONL 及 GMT 格式。

#### 自定义来源文件格式要求

文件中应包含生物学证据，而非模型输入矩阵本身。最低列要求取决于 `evidence_type`：

| `evidence_type` | 必需列 | 可选列 | 典型用途 |
|---|---|---|---|
| `interaction` | `source_id`, `target_id` | `weight` | 蛋白相互作用、信号传导、TF–靶标关系 |
| `pathway` | `feature_id`, `set_id` | 无 | 基因/通路成员关系 |
| `regulatory_score` | `regulator_id`, `target_id`, `score` | 无 | miRNA 或调控因子的靶标评分 |
| `feature_score` | `feature_id`, `score` | 无 | 已聚合的特征层面证据 |

文件中的标识符必须与所提供的 `feature_mapping` 或内置注释使用相同的命名空间。例如，如果映射使用基因符号，来源文件也应使用基因符号。自定义来源文件中不应包含样本列或结局值。

#### 基于内置 RNA 数据构建自定义先验

本示例仅使用主软件包及首次拟合所用的 RNA 数据。四个评分用于演示输入格式。实际分析时，请替换为研究中外部定义的证据。

```r
scores <- data.frame(
  feature_id = c("TP53", "MYC", "KRAS", "STAT3"), score = c(4, 3, 2, 1)
)
panel <- omicsbag_custom_source(
  scores, evidence_type = "feature_score", id_type = "target_id"
)
sources <- list(example_panel = panel)
raw_mapping <- data.frame(
  feature_id = rownames(rna), omics_type = "RNA",
  target_id = rownames(rna), target_id_type = "raw"
)
check <- network_preflight(
  rownames(rna), omics_type = "RNA", network_mode = "custom",
  feature_mapping = raw_mapping, custom_sources = sources
)
check$source_summary[, c("source", "coverage", "status", "effective_weight")]
custom_fit <- OmicsBag(
  se, outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "custom", omics_type = "RNA",
  feature_mapping = raw_mapping, custom_sources = sources,
  bootstrap_replicates = 20, seed = 1
)
w <- custom_fit$network_prior$weights
prior_diagnostics(w)$summary
head(custom_fit$results[, c("feature", "frequency", "score")])
omicsbag_selected_features(custom_fit)
```

#### 相互作用文件示例

创建名为 `my_interactions.tsv` 的制表符分隔文件：

```text
source_id	target_id	weight
TP53	MDM2	0.92
EGFR	GRB2	0.85
KRAS	BRAF	0.80
```

```r
# Interaction evidence
interactions <- data.frame(
  source_id = c("TP53", "EGFR", "KRAS"),
  target_id = c("MDM2", "GRB2", "BRAF"),
  weight = c(0.92, 0.85, 0.80)
)

write.table(
  interactions, "my_interactions.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

读取该文件并用作自定义来源：

```r
my_interactions <- omicsbag_custom_source(
  "my_interactions.tsv",
  evidence_type = "interaction",
  id_type = "symbol"
)

fit <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "custom",
  omics_type = "RNA",
  custom_sources = list(my_interactions = my_interactions),
  feature_mapping = "feature_mapping.tsv",
  bootstrap_replicates = 100,
  seed = 1
)
```

同一个来源也可在手动模式中与内置来源组合：

```r
fit <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "manual",
  omics_type = "RNA",
  network_sources = c("my_interactions", "STRING"),
  network_source_weights = c(
    my_interactions = 1/2,
    STRING = 1/2
  ),
  custom_sources = list(my_interactions = my_interactions),
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 20,
  seed = 1
)
```

#### 通路/GMT 文件

对于通路表，创建 `my_pathways.tsv`，每行对应一个特征与集合的成员关系：

```text
feature_id	set_id
TP53	DNA_REPAIR
EGFR	RTK_SIGNALING
KRAS	MAPK_SIGNALING
```

```r
pathways <- data.frame(
  feature_id = c("TP53", "EGFR", "KRAS"),
  set_id = c("DNA_REPAIR", "RTK_SIGNALING", "MAPK_SIGNALING")
)

write.table(
  pathways, "my_pathways.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

较大的集合可保存为 GMT 文件，每行一个集合：

```text
DNA_REPAIR	DNA repair genes	TP53	BRCA1	ATM
RTK_SIGNALING	Receptor tyrosine kinase genes	EGFR	ERBB2	GRB2
MAPK_SIGNALING	MAPK pathway genes	KRAS	BRAF	MAP2K1
```

```r
gmt <- c(
  "DNA_REPAIR\tDNA repair genes\tTP53\tBRCA1\tATM",
  "RTK_SIGNALING\tReceptor tyrosine kinase genes\tEGFR\tERBB2\tGRB2",
  "MAPK_SIGNALING\tMAPK pathway genes\tKRAS\tBRAF\tMAP2K1"
)

writeLines(gmt, "my_pathways.gmt")
```

可按以下方式使用上述任一格式：

```r
pathway_source <- omicsbag_custom_source(
  "my_pathways.tsv",
  evidence_type = "pathway",
  columns = c(feature_id = "feature_id", set_id = "set_id"),
  id_type = "symbol"
)
```

使用 GMT 文件时，省略 `columns`：

```r
pathway_source <- omicsbag_custom_source(
  "my_pathways.gmt",
  evidence_type = "pathway",
  id_type = "symbol"
)
```

#### 定量调控证据

创建 `regulatory_scores.tsv`：

```text
regulator_id	target_id	score
miR-21	PTEN	-0.68
miR-21	TP53	-0.42
```

```r
regulatory_scores <- data.frame(
  regulator_id = c("miR-21", "miR-21"),
  target_id = c("PTEN", "TP53"),
  score = c(-0.68, -0.42)
)

write.table(
  regulatory_scores, "regulatory_scores.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

此示例以 `miR-21` 为调控因子，以 `PTEN` 和 `TP53` 为其靶基因。适配器对映射到调控因子 ID 的特征聚合调控因子到靶标的定量证据，并非将相同评分直接赋予 RNA 组学矩阵中的靶基因行。

```r
reg_source <- omicsbag_custom_source(
  "regulatory_scores.tsv", evidence_type = "regulatory_score",
  id_type = "target_id",
  columns = c(regulator_id = "regulator_id",
              target_id = "target_id", score = "score"),
  score_direction = "lower"
)
```

仅当数值评分具有明确的生物学方向时使用 `regulatory_score`。二元 TF–靶标关系表或信号传导关系表通常应使用 `interaction`。

#### 特征层面评分文件

如果外部数据库已聚合为每个模型特征一个评分，则使用 `feature_score`。创建 `my_feature_scores.tsv`：

```text
feature_id	score
TP53	0.91
EGFR	0.76
KRAS	0.44
```

```r
feature_scores <- data.frame(
  feature_id = c("TP53", "EGFR", "KRAS"),
  score = c(0.91, 0.76, 0.44)
)

write.table(
  feature_scores, "my_feature_scores.tsv",
  sep = "\t", row.names = FALSE, quote = FALSE
)
```

```r
feature_score_source <- omicsbag_custom_source(
  "my_feature_scores.tsv",
  evidence_type = "feature_score",
  id_type = "symbol",
  score_direction = "higher"
)

fit <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "custom",
  omics_type = "RNA",
  custom_sources = list(external_score = feature_score_source),
  feature_mapping = "feature_mapping.tsv",
  bootstrap_replicates = 100,
  seed = 1
)
```

仅当评分方向、尺度及聚合过程已明确记录时使用 `feature_score`。OmicsBag 读取证据后应用统一的有界先验转换，不会自动推断较大的外部评分表示更强还是更弱的证据。

### 本地数据库快照格式

OmicsBag 保留以下适配器，但公开网络数据包未附带其原始快照。请从官方来源下载固定版本，记录版本及校验值，并通过 `network_snapshots` 提供本地目录。

#### KEGG

所需目录结构：

```text
KEGG_human/
├── hsa_pathway_links.tsv
└── hsa_genes.tsv
```

关系文件的前两列分别为基因和通路：

| gene_id | pathway_id |
|---|---|
| hsa:7157 | path:hsa04115 |
| hsa:1956 | path:hsa04010 |

基因文件第一列为 KEGG 基因 ID，最后一列为描述：

| gene_id | description |
|---|---|
| hsa:7157 | TP53, tumor protein p53 |
| hsa:1956 | EGFR, epidermal growth factor receptor |

从 KEGG REST 接口下载原始文件：

- [KEGG REST 基因–通路关系](https://rest.kegg.jp/link/pathway/hsa)
- [KEGG REST 人类基因列表](https://rest.kegg.jp/list/hsa)

将文件分别保存为 `hsa_pathway_links.tsv` 和 `hsa_genes.tsv`，置于同一个本地目录中。解析器读取各文件的前两列，无需表头。KEGG 数据再分发与 FTP 访问可能需要协议或订阅，分发前请核查适用条款。

```r
kegg_fit <- OmicsBag(
  data = se, outcome = "response", family = "binomial",
  positive_class = "R", network_prior = "manual",
  network_sources = "KEGG",
  network_source_weights = c(KEGG = 1),
  network_snapshots = c(KEGG = "path/to/KEGG_human"),
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 100, seed = 1
)
```

对于 `TP53`、`EGFR` 等以基因符号命名的组学矩阵行，解析器可从 `hsa_genes.tsv` 的描述列解析基因符号。为显式控制映射，可在 `feature_mapping.tsv` 中提供 Entrez Gene ID，如 `7157`（TP53）及 `1956`（EGFR），并设置 `target_id_type = "entrez"`。OmicsBag 在将这些基因映射至 KEGG 快照时会添加 `hsa:` 前缀。

#### TargetScan

TargetScan 用于 miRNA 特征。靶标层面的快照需要：

```text
TargetScan_human/
└── Predicted_Targets_Context_Scores.default_predictions.txt
```

必需列包括：

| miR Family | Gene Symbol | Cumulative weighted context++ score |
|---|---|---:|
| miR-21 | TP53 | -0.42 |
| miR-21 | PTEN | -0.68 |

适配器也接受包含 `miRNA`、`Gene Symbol` 和 `weighted context++ score` 的 TargetScan v8 位点层面表格，同时需要包含 `miR family`、`MiRBase ID` 及 `Species ID` 的 `miR_Family_Info.txt`。

| feature_id | omics_type | target_id | target_id_type |
|---|---|---|---|
| hsa-miR-21-5p | MIRNA | miR-21 | targetscan_family |

仅包含家族名称或预测靶标、而没有可用 context++ 评分的表格只能作为来源记录或家族注释，无法用于 TargetScan 自动评分。

从 [TargetScan 数据下载页面](https://www.targetscan.org/cgi-bin/targetscan/data_download.vert72.cgi) 下载原始文件，将 `Predicted_Targets_Context_Scores.default_predictions.txt` 放在本地目录中。下载页面可能需要浏览器访问或有效的 TargetScan 会话；OmicsBag 不会自动下载该文件。

以下是独立的 miRNA 分析模板，需要名为 `miRNA_se` 的 miRNA 组学对象、应答列、匹配的特征映射行及上述本地 TargetScan 快照；该模板并非直接延续内置 RNA 示例。

```r
# miRNA_se is your miRNA assay with a response column. Match its row names here.
targetscan_mapping <- data.frame(
  feature_id = c("hsa-miR-21-5p", "hsa-let-7a-5p"),
  omics_type = "MIRNA",
  target_id = c("miR-21", "let-7"),
  target_id_type = "targetscan_family",
  stringsAsFactors = FALSE
)

targetscan_fit <- OmicsBag(
  data = miRNA_se,
  outcome = "response", family = "binomial", positive_class = "R",
  network_prior = "manual",
  network_sources = "TargetScan",
  network_source_weights = c(TargetScan = 1),
  network_snapshots = c(TargetScan = "path/to/TargetScan_human"),
  feature_mapping = targetscan_mapping,
  network_source_error_action = "error",
  bootstrap_replicates = 100, seed = 1
)
```

靶标层面文件必须包含 `miR Family`、`Gene Symbol` 以及 context++ 评分列（例如 `Cumulative weighted context++ score`）。若同目录中存在 `miR_Family_Info.txt`，也支持 v8 位点层面文件。

#### Hetionet

`Hetionet` 是预定义的内置适配器，并非用户自定义来源名称。其提供疾病特异性证据，且不包含在默认自动配置中。使用时，设置 `network_sources = "Hetionet"`（或将其加入更大的来源向量），提供 `hetionet_disease_id` 及可读的本地快照。本地快照需要：

```text
Hetionet_v1/
├── hetionet-v1.0-nodes.tsv
└── hetionet-v1.0-edges.sif.gz
```

节点表必须包含 `id`、`name` 和 `kind`，边表必须包含 `source`、`metaedge` 和 `target`：

| source | metaedge | target |
|---|---|---|
| Gene::123 | GiG | Gene::456 |
| Disease::DOID:xxxx | DaG | Gene::123 |

使用确切的疾病节点 ID（包括 `Disease::` 前缀）；不支持自由文本疾病名称或省略前缀的 `DOID:...`：

```r
fit <- OmicsBag(
  data = se, outcome = "response", family = "binomial",
  positive_class = "R", network_prior = "manual",
  network_sources = "Hetionet",
  network_source_weights = c(Hetionet = 1),
  network_snapshots = c(Hetionet = "snapshots/Hetionet_v1"),
  hetionet_disease_id = "Disease::DOID:xxxx",
  feature_mapping = "feature_mapping.tsv"
)
```

Hetionet 也可与其他来源结合使用。例如，以下代码使用本地 KEGG 和 Hetionet 快照，同时从 `OmicsBagNetworkData` 自动发现 STRING：

```r
fit_with_disease_network <- OmicsBag(
  data = se,
  outcome = "response",
  family = "binomial",
  positive_class = "R",
  network_prior = "manual",
  network_sources = c("STRING", "KEGG", "Hetionet"),
  network_source_weights = c(
    STRING = 1/2,
    KEGG = 1/4,
    Hetionet = 1/4
  ),
  network_snapshots = c(
    KEGG = "path/to/KEGG_human",
    Hetionet = "path/to/Hetionet_v1"
  ),
  hetionet_disease_id = "Disease::DOID:xxxx",
  feature_mapping = "feature_mapping.tsv",
  network_source_error_action = "error",
  bootstrap_replicates = 100,
  seed = 1
)
```

该示例中，STRING 从已安装的公开数据包中发现，KEGG 和 Hetionet 则分别从两个本地目录读取。如果未安装数据包，还需提供本地 STRING 目录。Hetionet 要求确切的疾病节点 ID（包括 `Disease::` 前缀）；疾病名称或省略前缀的 `DOID:...` 均不足以进行映射。

从 [Hetionet TSV 目录](https://github.com/hetio/hetionet/tree/main/hetnet/tsv) 下载原始文件：

- `hetionet-v1.0-nodes.tsv`
- `hetionet-v1.0-edges.sif.gz`

通过 `network_snapshots` 传入仓库根目录或其 `hetnet/tsv` 子目录。Hetionet 具有疾病特异性，不属于任何默认自动配置。显式提供 `hetionet_disease_id` 和可读的本地 Hetionet 快照时，也可在适用的基因层面组学块中通过 `auto` 启用。

