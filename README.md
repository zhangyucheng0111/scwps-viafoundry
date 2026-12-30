# scWPS · ViaFoundry

用于线虫 scWPS 的 Nextflow DSL2 流程。默认参考为 C. elegans WS298。R1 提取 barcode 和 UMI，R2 进入 Trim Galore、STAR、去重和 HTSeq。网页默认输出两份原始矩阵、分步 QC 和 UMI 阈值比较。

## 在 ViaFoundry 试跑

本仓库提供流程和参数表单。运行需要已配置的服务器，依赖项见[运行环境](#运行环境)。

1. 在 ViaFoundry 中新建 Pipeline，选择 **Import Pipeline → Remote Repository**。
2. Repository Type 选择 **Public**，Repository URL 填 `https://github.com/zhangyucheng0111/scwps-viafoundry`，Branch 填 `main`，Pipeline type 选择 **Nextflow**。首次导入留空 Existing Pipeline Group，点 **Pull Pipeline**。
3. 在自己的项目中新建 Run。选择能访问服务器本地 Conda 和共享数据的执行配置，保持本机执行，避免强制指定其他流程的容器镜像。输出目录由平台分配。
4. 勾选 **使用服务器小样试跑**（`demo`），FASTQ、矩阵和两种 barcode 输入框均留空。保留 `check_only=false`、`qc_mode=standard`、`downstream=metrics` 和 `umi_cutoffs=0,250,500`，点击 Run。勾选“仅检查”只做预检，不生成矩阵和报告。

网页结果先看 **QC steps** 和 **UMI 阈值比较**，再看 **scWPS** 和 **MultiQC**。多线程 STAR 可能改变相同坐标记录的顺序，进而影响个别去重结果。新版 RData 按 df_gene 补齐旧版中可能缺失的矩阵行名，与 h5ad 的基因索引一致。

## 正式运行

关闭 `demo` 后，在以下入口中选一个。建议每批新建 Run。

| 入口 | 输入 |
|---|---|
| 多个 PCR | `reads` 填服务器 FASTQ 目录，或两端都能匹配的路径模式 |
| 单个 PCR | 只填 `read1` 和 `read2`，可用成对上传文件 |
| 已有矩阵 | 只填 `matrix_input`，指向本流程的原始 `sci_summary.h5ad`。可跳过 FASTQ 和比对，重复看 UMI 比较或运行下游 |

- 每对 FASTQ 作为独立 PCR 处理。支持 `_1/_2`、`_R1/_R2`、`.R1/.R2`、`_R1_001/_R2_001` 和 `.fq`、`.fastq` 及相应 gzip 文件。
- FASTQ 模式默认复用服务器上的全量白名单和查找表（96 RT × 192 ligation）。使用子集时按当批设计填写对应的文本白名单，顺序与实验设计一致。每行一条大写 A/C/G/T 序列，RT 为 10 bp，ligation 为 9 或 10 bp。支持只替换其中一份。
- 上游 `cutoff` 按去重后 alignment 数筛选，默认 100。矩阵 X 的行和为已分配 UMI。下游先按 `max_ribo_pct` 筛选，默认保留核糖体计数占比 ≤10% 或占比未定义的细胞。填 100 关闭此项筛选。
- `umi_cutoffs` 可填多个非负整数，逗号分隔。0 表示不再限制 UMI。每档单独统计，一页分布图，保留率以核糖体筛选后为分母。

## 输出

| 文件或目录 | 作用 |
|---|---|
| `matrices/sci_summary.h5ad`、`matrices/sci_summary.RData` | 保留原始 exon + intron 计数 |
| `output/report/QC_pipeline_steps_readable/` | 分样本和总计步骤、细胞和基因分配类别四份 TSV |
| `output/report/qc_steps.html` | 总表及可展开的 PCR 统计，千分位仅用于显示。已有矩阵若同时保留原目录结构，也会校验并呈现原步骤表 |
| `output/report/umi_qc/` | 多阈值网页、PDF、按 PCR、RT 和 ligation 的指标和逐细胞频数 |
| `output/report/extended_qc/` | Barcode、修剪、比对、去重、基因分配和单细胞指标 |
| `output/report/multiqc/` | MultiQC 网页和来源核验表 |
| `input/`、`output/stats/`、`output/report/celegans_count/` | 输入记录、字典快照、分步计数、稀疏矩阵及注释 |

`qc_mode=standard` 运行已匹配 barcode 的 R2 的 FastQC，并汇总 Cutadapt、STAR 和 FastQC。`full` 再检查原始 R1/R2、修剪后 R2，并对 MAPQ 过滤后、去重前的单端比对运行 Picard 和 RSeQC。`legacy` 仅运行旧版 FASTQ 流程并生成 QC steps 网页。大型中间 FASTQ 和 SAM 保存在 Nextflow 工作目录。

## 可选下游

`downstream` 默认为 `metrics`。其他选项从比较结果中只取 `umi_min` 指定的一档，默认 500。测试联合聚类可将小样的 `umi_min` 设为 100。正式数据按实际分布选择。

- `filter` 保存选定阈值的原始计数矩阵。
- `doublets` 按 PCR 运行 scDblFinder。种子 111 和 112 均判为 doublet 才去除，`doublet_rate` 为先验比例，默认 0.10。输出逐细胞分数和去除前后指标。
- `cluster` 继续进行 Scanpy 归一化、高变基因分析、PCA、UMAP 和 8 档 Leiden。保留所有基因的 log1p 表达。
- `singler` 再用 CAWA Day 1 参考和 Wilcoxon 方法做 SingleR，筛选 marker 时排除 rpl-/rps-。保留原标签、剪枝后标签及组织统计。

## 运行环境

仓库只含流程和测试代码。实验数据、白名单、查找字典、Conda 环境和 SingleR 参考缓存留在执行服务器上。需要预先配置好的执行账号。换账号时留意本机用户目录和数据访问权限。

- Nextflow 25.04.8、Java 21、local executor。服务器上的 `~/.conda/envs/` 提供 sci3_py2、sc_env、sc_env_r、fastqc_env，SingleR 还使用相邻 sce_r 中的 scrapper。
- 服务器资源根目录默认为 `~/.local/share/scwps-viafoundry`，可由执行环境变量 `SCWPS_HOME` 指定。其下 `full/` 保存受信任的全量白名单、两份 pickle2、组合表和校验清单。`demo/` 提供小样 FASTQ。`qc/` 提供 MultiQC、RSeQC、Picard 和 day1.rds。
- FASTQ 模式还需要资源根目录下的 `legacy/`。该目录包含实验室适配的 `rm_dup_barcode_UMI_no_mismatch.py`、`rm_dup_barcode_UMI.py`、`sam_split.py`、`sciRNAseq_count_celegans.py` 和 `matrix.R`。这五份脚本由执行服务器提供。已有矩阵模式可独立跳过这些步骤。
- 服务器的 `/data/resource/` 提供 WS298、核糖体基因和 WormBase 映射。模板只接受文本白名单作为用户输入。资源和样本请勿提交到 Git。
- 在服务器上从新的工作目录运行 `bash /path/to/scwps-viafoundry/run-local.sh --demo true --outdir results` 也可以测试。

在仓库根目录执行单元测试时，可将 Scanpy 等依赖的缓存放在临时目录中。

```bash
cache_dir=$(mktemp -d)
XDG_CACHE_HOME="$cache_dir" NUMBA_CACHE_DIR="$cache_dir/numba" MPLCONFIGDIR="$cache_dir/mpl" \
  ~/.conda/envs/sc_env_r/bin/python -B -m unittest discover -s tests -v
```

如需与旧版结果核对，可用 `~/.conda/envs/sc_env_r/bin/python tests/compare_smoke.py 新结果目录 旧结果目录 --strict`。两个目录下都应有 `matrices/` 和 `output/`。

本流程沿用实验室 scWPS 分析规则，去重及计数代码基于 [sci-RNA-seq3_pipeline](https://github.com/JunyueC/sci-RNA-seq3_pipeline) 的线虫适配版本。
