# TCGA-BRCA 差异表达基因分析及 KM 生存曲线分析

本项目用于分析 TCGA-BRCA 数据集中的差异表达基因（DEGs），并对 Top3 显著差异基因进行 Kaplan-Meier 生存曲线分析。

## 功能概述

1. **表达矩阵提取**：从 TSV 文件中提取 unstranded 表达矩阵
2. **样本 ID 映射**：将 UUID 列名转换为 TCGA barcode
3. **样本分组**：根据 barcode 第 4 段前两位分组（01=patients, 11=normal）
4. **数据清洗**：移除空基因名，去重重复基因
5. **差异表达分析**：使用 pydeseq2 进行 DEGs 分析
6. **结果筛选**：筛选显著差异基因（padj<0.05 & |log2FC|>1）
7. **可视化**：绘制火山图
8. **生存分析**：对 Top3 差异基因进行 Kaplan-Meier 生存曲线分析

## 环境要求

- Python 3.8+
- 虚拟环境管理工具：uv

## 依赖安装

```bash
# 创建虚拟环境
uv venv

# 激活虚拟环境
source .venv/bin/activate  # macOS/Linux

# 安装依赖包
uv pip install pandas numpy pydeseq2 matplotlib seaborn openpyxl lifelines
```

## 使用方法

### 1. 修改配置

在脚本中修改以下路径：

```python
# 输入文件路径
TSV_DIR    = Path("/path/to/your/tsv_files")
METADATA   = "/path/to/your/metadata.cart.2026-06-09.json"
CLINICAL_PATH = "/path/to/your/clinical.tsv"

# 输出目录
OUT_DIR    = "/path/to/your/output_directory"
```

### 2. 运行脚本

```bash
python TCGA-BRCA-deg_km-analysis.py
```

或者使用 uv 运行：

```bash
uv run python TCGA-BRCA-deg_km-analysis.py
```

## 输入文件说明

| 文件 | 说明 |
|------|------|
| `*.tsv` | TCGA 表达量文件（位于 `all_tsv_files/` 目录） |
| `metadata.cart.2026-06-09.json` | TCGA 元数据文件，包含文件名到 barcode 的映射 |
| `clinical.tsv` | TCGA 临床数据文件，包含生存信息 |

## 输出文件说明

| 文件 | 说明 |
|------|------|
| `unstranded_matrix_patient_id.csv` | 转换后的表达矩阵（行为基因，列为 TCGA barcode） |
| `sample_grouping.csv` | 样本分组信息（sample_id, type） |
| `deseq2_all_results.csv` | 所有基因的差异表达分析结果 |
| `deseq2_significant.csv` | 显著差异基因（padj<0.05 & \|log2FC\|>1） |
| `volcano_plot.png` | 火山图 |
| `km_survival_*.png` | Top3 差异基因的生存曲线图（3 张） |
| `km_survival_data.csv` | KM 生存分析数据汇总 |

## 差异表达分析结果字段说明

| 字段 | 说明 |
|------|------|
| `gene_name` | 基因名 |
| `log2FoldChange` | log₂ 倍数变化（正值=上调，负值=下调） |
| `lfcSE` | log₂ 倍数变化的标准误 |
| `stat` | Wald 检验统计量 |
| `pvalue` | 原始 p 值 |
| `padj` | 校正后的 p 值（Benjamini-Hochberg） |
| `padj_filled` | 填充 NaN 后的 padj 值 |
| `direction` | 方向标记（up/down/not significant） |

## 筛选标准

- **显著差异基因**：`padj < 0.05` 且 `|log2FoldChange| > 1`
- **Top3 基因**：按 `|log2FoldChange|` 降序排列的前 3 个基因

## 生存分析说明

- **分组方式**：按基因表达量的中位数分为 High 和 Low 组
- **生存时间**：以月为单位（days / 30.44）
- **事件定义**：死亡（event=1），存活/失访（event=0）
- **统计检验**：Log-rank test

## 示例输出

```
============================================================
Step 1: 提取 unstranded 表达矩阵 ...
共发现 1231 个 TSV 文件
  读取完毕, 合并 1231 个样本...
  初始矩阵大小: (60664, 1231)

============================================================
Step 2: UUID 列名 → TCGA barcode 映射 ...
  矩阵大小: (60664, 1231)
  列名示例(前3): ['TCGA-E9-A1NF-11A-73R-A14D-07', ...]

============================================================
Step 3: 生成样本分组信息 ...
  分组统计:
    patients: 1092 个
    normal: 139 个

============================================================
Step 5: 运行 DESeq2 ...
  DESeq2 拟合完成!
  结果: 60664 个基因

============================================================
Step 6: 筛选显著差异基因 ...
  显著 DEGs (padj<0.05 & |log2FC|>1): 1234 个 (上调 678, 下调 556)

============================================================
Step 8: Top3 差异基因 KM 生存曲线分析 ...
  Top 3 基因 (按 |log₂FC|): ['GENE1', 'GENE2', 'GENE3']
  有效生存数据: 1090 (Dead=234, Alive=856)
  表达-生存匹配: 1080 个样本

============================================================
 全部完成！
  📊 全部基因结果:   /output/deseq2_all_results.csv
  🔴 显著差异基因:   /output/deseq2_significant.csv
  🏷️  样本分组信息:   /output/sample_grouping.csv
  🧬 表达矩阵(barcode): /output/unstranded_matrix_patient_id.csv
  📈 火山图:         /output/volcano_plot.png
  🩺 生存曲线:       /output/km_survival_*.png
============================================================
```

## 注意事项

1. 确保输入文件路径正确
2. 临床数据文件需包含 `cases.submitter_id`、`demographic.vital_status`、`demographic.days_to_death`、`diagnoses.days_to_last_follow_up` 字段
3. 内存需求较大，建议至少 8GB RAM
4. 运行时间取决于样本数量，约 10-30 分钟

## 常见问题

### Q: 提示 `ModuleNotFoundError: No module named 'lifelines'`

A: 安装缺失的包：
```bash
uv pip install lifelines
```

### Q: 提示 `FileNotFoundError`

A: 检查输入文件路径是否正确，确保文件存在

### Q: 提示 `PermissionError`

A: 检查输出目录是否有写入权限，或修改输出路径

## 许可证

本项目仅供学术研究使用。

## 联系方式

如有问题，请联系项目维护者。