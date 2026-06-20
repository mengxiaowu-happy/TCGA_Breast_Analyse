"""
=============================================================================
TCGA-BRCA 差异表达基因分析及top3基因km分析
=============================================================================
步骤:
  1. 从 TSV 文件提取 unstranded 表达矩阵（UUID 列名）
  2. 通过 metadata.json 将 UUID 列名 → TCGA barcode
  3. 生成样本分组信息文件 (sample_grouping.csv)
  4. 按 barcode 第4段前两位分组: 01=patients, 11=normal
  5. 清洗重复基因名
  6. pydeseq2 差异表达分析
  7. 筛选显著 DEGs + 绘制火山图
=============================================================================
"""

import pandas as pd
import numpy as np
import json
import os
from pathlib import Path
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
import warnings
warnings.filterwarnings("ignore")

# ============================================================
# 0. 路径配置
# ============================================================
TSV_DIR    = Path("/Users/xiao/Desktop/TCGA/GDCdata/TCGA-BRCA/Transcriptome_Profiling/all_tsv_files")
METADATA   = "/Users/xiao/Desktop/TCGA/GDCdata/TCGA-BRCA/Transcriptome_Profiling/metadata.cart.2026-06-09.json"
OUT_DIR    = "/Users/xiao/Downloads/TNBC_TCGA/deseq2_results"

os.makedirs(OUT_DIR, exist_ok=True)

# ============================================================
# 1. 从 TSV 文件提取 unstranded 表达矩阵
# ============================================================
print("=" * 60)
print("Step 1: 提取 unstranded 表达矩阵 ...")

sample_files = sorted(TSV_DIR.glob("*.tsv"))
n_total = len(sample_files)
print(f"共发现 {n_total} 个 TSV 文件")

df_list = []
for i, fpath in enumerate(sample_files):
    df = pd.read_csv(fpath, sep="\t", comment="#")
    df = df[["gene_name", "unstranded"]].set_index("gene_name")
    df.columns = [fpath.name]
    df_list.append(df)
    if (i + 1) % 200 == 0:
        print(f"  读取进度: {(i + 1) / n_total * 100:.0f}%")

print(f"  读取完毕, 合并 {n_total} 个样本...")
matrix = pd.concat(df_list, axis=1)

print(f"  初始矩阵大小: {matrix.shape}")

# ============================================================
# 2. UUID 列名 → TCGA barcode
# ============================================================
print("\n" + "=" * 60)
print("Step 2: UUID 列名 → TCGA barcode 映射 ...")

with open(METADATA) as f:
    meta = json.load(f)

name_map = {}
for m in meta:
    filename = m["file_name"]
    barcode  = m["associated_entities"][0]["entity_submitter_id"]
    name_map[filename] = barcode

matrix.columns = [name_map.get(col, col) for col in matrix.columns]
print(f"  矩阵大小: {matrix.shape}")
print(f"  列名示例(前3): {list(matrix.columns[:3])}")

# 保存 barcode 转换后的表达矩阵
matrix.to_csv(f"{OUT_DIR}/unstranded_matrix_patient_id.csv")
print(f"  已保存: {OUT_DIR}/unstranded_matrix_patient_id.csv")

# ============================================================
# 3. 生成样本分组文件
# ============================================================
print("\n" + "=" * 60)
print("Step 3: 生成样本分组信息 ...")

def get_type(barcode):
    """TCGA barcode 去'-'后第11-12位: 01=patients, 11=normal"""
    code = barcode.replace("-", "")[10:12]
    return {"01": "patients", "11": "normal"}.get(code, "other")

group_info = pd.DataFrame({
    "sample_id": matrix.columns,
    "type": [get_type(c) for c in matrix.columns],
})
group_info.to_csv(f"{OUT_DIR}/sample_grouping.csv", index=False)

type_counts = group_info["type"].value_counts()
print("  分组统计:")
for t, c in type_counts.items():
    print(f"    {t}: {c} 个")

# ============================================================
# 4. 清洗基因名 & 按分组过滤
# ============================================================
print("\n" + "=" * 60)
print("Step 4: 清洗基因名 & 过滤分组 ...")

# 4a. 移除空 / NaN 基因名
before = matrix.shape[0]
matrix = matrix[matrix.index.notna() & (matrix.index != "") & (matrix.index != "nan")]
print(f"  移除空基因名: {before} → {matrix.shape[0]}")

# 4b. 去重: 保留平均表达量最高的行
dups = matrix.index.duplicated(keep=False)
print(f"  重复基因名行数: {dups.sum()}")

matrix["__mean__"] = matrix.mean(axis=1)
matrix = matrix.sort_index().sort_values("__mean__", ascending=False)
matrix = matrix[~matrix.index.duplicated(keep="first")].sort_index()
matrix = matrix.drop(columns=["__mean__"])
print(f"  去重后基因数: {matrix.shape[0]}")

# 4c. 只保留 patients 和 normal 样本
keep = [c for c in matrix.columns if get_type(c) in ("patients", "normal")]
matrix = matrix[keep]
types = [get_type(c) for c in matrix.columns]
print(f"  过滤后: {matrix.shape[0]} 基因 × {matrix.shape[1]} 样本")
print(f"    patients: {types.count('patients')}, normal: {types.count('normal')}")

# ============================================================
# 5. pydeseq2 差异表达分析
# ============================================================
print("\n" + "=" * 60)
print("Step 5: 运行 DESeq2 ...")

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

counts_df = matrix.T.astype(int)
meta_df   = pd.DataFrame({"condition": types}, index=counts_df.index)

dds = DeseqDataSet(
    counts=counts_df,
    metadata=meta_df,
    design="~condition",
    refit_cooks=True,
)
dds.deseq2()
print("  DESeq2 拟合完成!")

# Wald 检验 → 提取结果
stat_res = DeseqStats(dds, contrast=("condition", "patients", "normal"))
stat_res.run_wald_test()
stat_res.summary()  # 打印结果表并存入 self.results_df
res = stat_res.results_df.reset_index().rename(columns={"index": "gene_name"})

print(f"  结果: {res.shape[0]} 个基因")

# ============================================================
# 6. 筛选显著 DEGs & 保存
# ============================================================
print("\n" + "=" * 60)
print("Step 6: 筛选显著差异基因 ...")

# 填充 NaN padj
res["padj_filled"] = res["padj"].fillna(1)

sig_mask = (res["padj_filled"] < 0.05) & (abs(res["log2FoldChange"]) > 1)
sig = res[sig_mask].copy()

up   = (sig["log2FoldChange"] > 1).sum()
down = (sig["log2FoldChange"] < -1).sum()
print(f"  显著 DEGs (padj<0.05 & |log2FC|>1): {len(sig)} 个 (上调 {up}, 下调 {down})")

# 保存 CSV
res.to_csv(f"{OUT_DIR}/deseq2_all_results.csv", index=False)
sig.to_csv(f"{OUT_DIR}/deseq2_significant.csv", index=False)

print(f"\n  输出文件:")
print(f"    {OUT_DIR}/deseq2_all_results.csv    ({res.shape[0]:,} 行)")
print(f"    {OUT_DIR}/deseq2_significant.csv    ({sig.shape[0]:,} 行)")
print(f"    {OUT_DIR}/sample_grouping.csv       ({group_info.shape[0]} 行)")

# ============================================================
# 7. 火山图
# ============================================================
print("\n" + "=" * 60)
print("Step 7: 绘制火山图 ...")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

res["direction"] = "not significant"
res.loc[(res["padj_filled"] < 0.05) & (res["log2FoldChange"] >  1), "direction"] = "up"
res.loc[(res["padj_filled"] < 0.05) & (res["log2FoldChange"] < -1), "direction"] = "down"

palette = {
    "not significant": "#B0B0B0",
    "up":              "#E74C3C",
    "down":            "#2980B9",
}
order = ["not significant", "up", "down"]

plt.figure(figsize=(10, 8))
for lab in order:
    sub = res[res["direction"] == lab]
    plt.scatter(
        sub["log2FoldChange"],
        -np.log10(sub["padj_filled"].clip(lower=1e-300)),
        c=palette[lab], alpha=0.6, s=12, edgecolors="none",
        label=f"{lab} (n={len(sub)})",
    )

plt.axhline(-np.log10(0.05), color="#555", ls="--", lw=1)
plt.axvline(-1, color="#555", ls="--", lw=1)
plt.axvline( 1, color="#555", ls="--", lw=1)

plt.xlabel("log₂ Fold Change", fontsize=14)
plt.ylabel("-log₁₀(adjusted p-value)", fontsize=14)
plt.title("TCGA-BRCA: Tumor vs Normal", fontsize=15, pad=15)
plt.legend(fontsize=11, framealpha=0.9, loc="upper right")
plt.xlim(-10, 10)
plt.tight_layout()

volcano_path = f"{OUT_DIR}/volcano_plot.png"
plt.savefig(volcano_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"  火山图: {volcano_path}")

# ============================================================
# 8. Top3 差异基因 KM 生存曲线分析
# ============================================================
print("\n" + "=" * 60)
print("Step 8: Top3 差异基因 KM 生存曲线分析 ...")

CLINICAL_PATH = "/Users/xiao/Desktop/TCGA/clinical.cart.2026-06-06/clinical.tsv"

# 8a. 选 top3 基因
sig_sorted = sig.sort_values("log2FoldChange", key=abs, ascending=False)
top3 = sig_sorted["gene_name"].head(3).tolist()
print(f"  Top 3 基因 (按 |log₂FC|): {top3}")

# 8b. 整理生存数据
clin = pd.read_csv(CLINICAL_PATH, sep="\t", low_memory=False)

surv = clin[[
    "cases.submitter_id",
    "demographic.vital_status",
    "demographic.days_to_death",
    "diagnoses.days_to_last_follow_up",
]].copy()
surv.columns = ["patient_id", "vital_status", "days_to_death", "days_to_last_follow_up"]
surv = surv.drop_duplicates(subset="patient_id", keep="first")

surv["days_to_death"]          = pd.to_numeric(surv["days_to_death"], errors="coerce")
surv["days_to_last_follow_up"] = pd.to_numeric(surv["days_to_last_follow_up"], errors="coerce")
surv["event"] = (surv["vital_status"] == "Dead").astype(int)
surv["time_days"] = np.where(
    surv["event"] == 1,
    surv["days_to_death"],
    surv["days_to_last_follow_up"],
)
surv["time_months"] = surv["time_days"] / 30.44
surv = surv.dropna(subset=["time_months"])
surv = surv[surv["time_months"] > 0]
print(f"  有效生存数据: {surv.shape[0]} (Dead={surv['event'].sum()}, Alive={(surv['event']==0).sum()})")

# 8c. 提取 top3 基因在 tumor 样本中的表达
def barcode2patient(bc):
    return bc[:12]

tumor_cols = [c for c in matrix.columns if get_type(c) == "patients"]
exp_t = matrix.loc[top3, tumor_cols]
exp_t.columns = [barcode2patient(c) for c in exp_t.columns]
exp_t = exp_t.T
exp_t = exp_t[~exp_t.index.duplicated(keep="first")]

# 匹配生存数据
merged = exp_t.merge(
    surv[["patient_id", "event", "time_months"]],
    left_index=True, right_on="patient_id", how="inner"
).set_index("patient_id")
print(f"  表达-生存匹配: {merged.shape[0]} 个样本")

# 8d. KM 分析 & 绘图
km_results = []

for gene in top3:
    expr = merged[gene]
    median_v = expr.median()
    high = expr > median_v
    low  = expr <= median_v

    kmf_h = KaplanMeierFitter()
    kmf_l = KaplanMeierFitter()
    kmf_h.fit(merged.loc[high, "time_months"], merged.loc[high, "event"],
              label=f"High (n={high.sum()})")
    kmf_l.fit(merged.loc[low,  "time_months"], merged.loc[low,  "event"],
              label=f"Low  (n={low.sum()})")

    lr = logrank_test(
        merged.loc[high, "time_months"], merged.loc[low, "time_months"],
        event_observed_A=merged.loc[high, "event"],
        event_observed_B=merged.loc[low,  "event"],
    )

    # ---- 单独绘图 ----
    fig, ax = plt.subplots(figsize=(7, 5.5))
    kmf_h.plot_survival_function(ax=ax, ci_show=True, color="#E74C3C", linewidth=2)
    kmf_l.plot_survival_function(ax=ax, ci_show=True, color="#2980B9", linewidth=2)

    fc = sig[sig["gene_name"] == gene]["log2FoldChange"].values[0]
    ax.set_title(f"{gene}\nlog₂FC={fc:.2f}, log-rank p={lr.p_value:.2e}", fontsize=13)
    ax.set_xlabel("Time (months)", fontsize=12)
    ax.set_ylabel("Survival Probability", fontsize=12)
    ax.legend(fontsize=10, framealpha=0.9)
    ax.set_ylim(0, 1.05)
    ax.grid(alpha=0.3)

    plt.tight_layout()
    km_path = f"{OUT_DIR}/km_survival_{gene}.png"
    plt.savefig(km_path, dpi=300, bbox_inches="tight")
    plt.close()

    km_results.append({
        "gene": gene, "median_expr": median_v,
        "high_n": high.sum(), "low_n": low.sum(),
        "logrank_p": lr.p_value,
    })
    print(f"    {gene}: median={median_v:.1f}, high={high.sum()}, low={low.sum()}, "
          f"log-rank p={lr.p_value:.2e}")

pd.DataFrame(km_results).to_csv(f"{OUT_DIR}/km_survival_data.csv", index=False)
print(f"\n  生存曲线图: {OUT_DIR}/km_survival_*.png (3 张)")

# ============================================================
print("\n" + "=" * 60)
print(" 全部完成！")
print(f"  📊 全部基因结果:   {OUT_DIR}/deseq2_all_results.csv")
print(f"  🔴 显著差异基因:   {OUT_DIR}/deseq2_significant.csv")
print(f"  🏷️  样本分组信息:   {OUT_DIR}/sample_grouping.csv")
print(f"  🧬 表达矩阵(barcode): {OUT_DIR}/unstranded_matrix_patient_id.csv")
print(f"  📈 火山图:         {OUT_DIR}/volcano_plot.png")
print(f"  🩺 生存曲线:       {OUT_DIR}/km_survival_top3.png")
print("=" * 60)
