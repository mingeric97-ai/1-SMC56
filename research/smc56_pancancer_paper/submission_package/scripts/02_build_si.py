#!/usr/bin/env python3
"""
02_build_si.py — SI 矩阵构建 (从 UCSC Xena 真实数据源)

数据源:
  - TCGA TPM: https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz
  - ProbeMap: https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap
  - Phenotype: https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz

输出:
  - cache/si_matrix.parquet (含 SI, CBS_STABLE, 表型分值)

基因集收敛 (Step 1):
  - 主集合 (8个): SMC5, SMC6, NSMCE1, NSMCE2, NSMCE3, SLF1, SLF2, SIMC1
  - Supplementary: NSMCE4A (EID3 同源注释噪音, 不参与主 SI)

SI 定义 (Step 2, A):
  - z = zscore_across_samples(gene_i) for i in 7-8 subunits
  - SI_j = var(z)
  - 数据单位: log2(TPM+1) space

CBS 定义 (Step 2):
  - E_repair = mean(z_SLF1, z_SLF2)
  - E_silence = mean(z_SIMC1, z_SLF2)
  - CBS = (E_repair - E_silence) / (|E_repair| + |E_silence| + 1e-6)

红线:
  - 无 np.random 造数据
  - barcode 对齐用 col[:15] (TCGA 样本 ID 截断)
  - 缺失列立刻 raise ValueError("MISSING: ...")
  - 不将 log2(TPM+1) 混称为 "TPM"
"""

import sys, gzip, warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# ── 路径 ──────────────────────────────────────────────
BASE = Path(__file__).resolve().parent.parent
CACHE = BASE / "cache"
RAW = BASE / "data" / "raw"
CACHE.mkdir(exist_ok=True, parents=True)
RAW.mkdir(exist_ok=True, parents=True)

# ── 基因集 ────────────────────────────────────────────
# 主集合 (Step 1 收敛): NSMCE4A 排除, 放入 supplementary audit
CORE_SUBUNITS = ["SMC5", "SMC6", "NSMCE1", "NSMCE2", "NSMCE3", "SLF1", "SLF2", "SIMC1"]
NSMCE4A_AUDIT = ["NSMCE4A"]  # EID3 同源注释噪音

# URL 源
URLS = {
    "tcga_tpm": "https://toil.xenahubs.net/download/tcga_RSEM_gene_tpm.gz",
    "probemap": "https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap",
    "phenotype": "https://pancanatlas.xenahubs.net/download/TCGA_phenotype_denseDataOnlyDownload.tsv.gz",
}


def download_file(url: str, dest: Path) -> None:
    """Download a file with streaming support."""
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [SKIP] {dest.name} 已存在 ({dest.stat().st_size / 1e6:.1f} MB)")
        return
    import requests
    print(f"  [DL] {url} → {dest}")
    r = requests.get(url, stream=True, timeout=300)
    r.raise_for_status()
    with open(dest, "wb") as f:
        for chunk in r.iter_content(chunk_size=1 << 20):
            f.write(chunk)
    print(f"  [OK] {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")


def load_tcga_tpm(path: Path) -> pd.DataFrame:
    """Load Toil TCGA TPM (gzipped, log2(TPM+1), genes as rows)."""
    print(f"  [LOAD] TCGA TPM: {path}")
    df = pd.read_csv(path, sep="\t", compression="gzip", index_col=0, low_memory=False)
    print(f"    Raw shape: {df.shape}")
    # Xena 格式: gene rows × sample columns
    # 转置为 sample rows × gene columns
    df = df.T
    df.index.name = "sample_id"
    print(f"    Transposed: {df.shape}")
    return df


def resolve_genes(expr: pd.DataFrame, probemap: pd.DataFrame) -> dict:
    """Map gene symbols to ENSG IDs via probemap."""
    gene_map = {}
    for _, row in probemap.iterrows():
        ensg = row["id"].split(".")[0]
        symbol = row["gene"]
        if symbol in expr.columns:
            gene_map[symbol] = ensg
        # Also check if ENSG is in columns
        if ensg in expr.columns and symbol not in gene_map:
            gene_map[symbol] = ensg
    return gene_map


def validate_genes(expr: pd.DataFrame, genes: list, label: str) -> list:
    """Validate that all required genes are present. Raise if missing."""
    found = [g for g in genes if g in expr.columns]
    missing = [g for g in genes if g not in expr.columns]
    if missing:
        raise ValueError(f"MISSING: {label} — {missing} 在表达矩阵中未找到")
    print(f"    {label}: {len(found)}/{len(genes)} 基因已确认")
    return found


def zscore_by_group(df: pd.DataFrame, genes: list, group_col: str = "cancer_type") -> pd.DataFrame:
    """Z-score normalize genes within each cancer type group."""
    result = df.copy()
    for g in genes:
        mu = df.groupby(group_col)[g].transform("mean")
        sd = df.groupby(group_col)[g].transform("std").replace(0, np.nan)
        result[f"z_{g}"] = (df[g] - mu) / sd
    return result


def compute_si(df: pd.DataFrame, genes: list) -> pd.Series:
    """SI_j = var(z_i) for i in subunits."""
    z_cols = [f"z_{g}" for g in genes]
    avail = [c for c in z_cols if c in df.columns]
    return df[avail].var(axis=1, ddof=0)


def compute_cbs_stable(df: pd.DataFrame) -> pd.Series:
    """
    CBS = (E_repair - E_silence) / (|E_repair| + |E_silence| + 1e-6)
    E_repair = mean(z_SLF1, z_SLF2)
    E_silence = mean(z_SIMC1, z_SLF2)
    """
    z_SLF1 = df.get("z_SLF1", pd.Series(np.nan, index=df.index))
    z_SLF2 = df.get("z_SLF2", pd.Series(np.nan, index=df.index))
    z_SIMC1 = df.get("z_SIMC1", pd.Series(np.nan, index=df.index))

    E_repair = (z_SLF1 + z_SLF2) / 2
    E_silence = (z_SIMC1 + z_SLF2) / 2

    cbs = (E_repair - E_silence) / (E_repair.abs() + E_silence.abs() + 1e-6)
    return cbs.clip(-1.0, 1.0)


def main():
    print("=" * 70)
    print("  02_build_si.py — SI 矩阵构建")
    print("  Data: UCSC Xena Toil (toil.xenahubs.net) / PanCan Atlas")
    print("=" * 70)

    # ── 1. Download data ─────────────────────────────
    print("\n[1/6] 下载数据 (若本地无缓存)...")
    for key, url in URLS.items():
        dest = RAW / Path(url).name
        download_file(url, dest)

    # ── 2. Load expression ───────────────────────────
    print("\n[2/6] 加载 TCGA TPM...")
    tpm_path = RAW / "tcga_RSEM_gene_tpm.gz"
    expr = load_tcga_tpm(tpm_path)
    print(f"    单位: log2(TPM+1) [Toil RSEM recompute, gencode v23]")

    # ── 3. 基因集验证 (Step 1) ──────────────────────
    print("\n[3/6] 基因集 audit (Step 1 — 收敛为 7+1)...")
    found_core = validate_genes(expr, CORE_SUBUNITS, "主集合 (8个)")
    print(f"    主集合: {found_core}")

    # NSMCE4A audit
    ns_avail = [g for g in NSMCE4A_AUDIT if g in expr.columns]
    print(f"    NSMCE4A (supplementary audit): {'存在' if ns_avail else '不存在'}")

    # ── 4. 加载表型 → 对齐 barcode ─────────────────
    print("\n[4/6] 加载表型数据...")
    pheno_path = RAW / "TCGA_phenotype_denseDataOnlyDownload.tsv.gz"
    pheno = pd.read_csv(pheno_path, sep="\t", compression="gzip", low_memory=False)

    # TCGA barcode 对齐: sample_id[:15]
    expr.index = expr.index.str[:15]
    pheno_col = None
    for c in pheno.columns:
        if "sample" in c.lower() or "bcr" in c.lower():
            pheno_col = c
            break
    if pheno_col is None:
        # 第一列通常是 sample ID
        pheno_col = pheno.columns[0]
    pheno = pheno.set_index(pheno_col)
    pheno.index = pheno.index.str[:15]

    # ── 5. Merge ─────────────────────────────────────
    print("\n[5/6] 合并表达 + 表型...")
    common_idx = expr.index.intersection(pheno.index)
    lost = len(expr) - len(common_idx)
    lost_pct = lost / len(expr) * 100
    print(f"    表达样本: {len(expr)}, 表型样本: {len(pheno)}, 共同: {len(common_idx)}")
    print(f"    lost-sample %: {lost_pct:.2f}%")

    merged = expr.loc[common_idx].join(pheno.loc[common_idx], how="inner")
    print(f"    合并后: {merged.shape}")

    # 提取 cancer_type (从表型列找 "acronym" 或 "type" 或 "study")
    ct_col = None
    for candidate in ["acronym", "cancer_type", "type", "study", "disease"]:
        if candidate in merged.columns:
            ct_col = candidate
            break
    if ct_col is None:
        print("  [WARN] 未找到 cancer_type 列, 尝试用 _primary_site")
        ct_col = [c for c in merged.columns if "site" in c.lower() or "type" in c.lower()]
        ct_col = ct_col[0] if ct_col else None

    if ct_col is None:
        raise ValueError("MISSING: cancer_type column not found in phenotype data")

    # ── 6. Compute SI + CBS ─────────────────────────
    print("\n[6/6] 计算 SI + CBS_STABLE...")
    print(f"    分组: {ct_col}")

    merged = zscore_by_group(merged, found_core, ct_col)
    merged["SI"] = compute_si(merged, found_core)

    # CBS: RNA-level 极性摘要 (不是化学计量证明)
    merged["CBS_STABLE"] = compute_cbs_stable(merged)

    # 关键列
    keep_cols = ["sample_id", ct_col, "SI", "CBS_STABLE"] + [f"z_{g}" for g in found_core]
    keep_cols = [c for c in keep_cols if c in merged.columns or c == "sample_id"]

    out = merged.reset_index().rename(columns={"index": "sample_id"})
    # Keep only key columns + phenotype columns
    si_cols = ["SI", "CBS_STABLE"] + [f"z_{g}" for g in found_core]
    final_cols = ["sample_id", ct_col] + si_cols
    final_cols = [c for c in final_cols if c in out.columns]
    out = out[final_cols].copy()
    out = out.rename(columns={ct_col: "cancer_type"})

    # ── 输出 ──────────────────────────────────────────
    out_path = CACHE / "si_matrix.parquet"
    out.to_parquet(out_path, index=False)
    print(f"\n    写入: {out_path}")
    print(f"    样本数: {len(out)}")
    print(f"    SI range: [{out['SI'].min():.4f}, {out['SI'].max():.4f}]")
    print(f"    CBS_STABLE range: [{out['CBS_STABLE'].min():.4f}, {out['CBS_STABLE'].max():.4f}]")

    # ── Gene set audit report ────────────────────────
    print("\n" + "=" * 70)
    print("  Gene Set Audit (Step 1)")
    print("=" * 70)
    for g in CORE_SUBUNITS:
        present = "✓" if g in expr.columns else "✗"
        print(f"    {present} {g}")
    for g in NSMCE4A_AUDIT:
        present = "✓ (supplementary)" if g in expr.columns else "✗ (not found)"
        print(f"    [?] {g} — {present}")

    print("\n" + "=" * 70)
    print("  完成!")
    print(f"  输出: {out_path}")
    print("=" * 70)


if __name__ == "__main__":
    main()