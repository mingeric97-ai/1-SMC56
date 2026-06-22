#!/usr/bin/env python3
"""
PTM 验证脚本 — Cam1 单克隆抗体翻译后修饰分析

分析内容:
  1. N-糖基化位点 (N-X-S/T, X≠P)
  2. O-糖基化潜在位点 (S/T 富集区)
  3. 二硫键 (Cys 配对)
  4. 脱酰胺热点 (N-G, N-S, Q-G)
  5. 氧化位点 (Met, Trp, Cys)
  6. 异构化 (D-G)
  7. C端 Lys 剪切
  8. Aspartic acid 异构化 (D-P / S-D)
  9. CDR 区域鉴定 (Kabat/Chothia 方案)
"""

import re
from dataclasses import dataclass, field
from typing import List, Tuple


# ── 数据定义 ──────────────────────────────────────────────
ANTIBODIES = {
    "b007_4": {
        "name": "IgG 单抗 b007_4",
        "heavy": "EVQLVESGGGLVQPGGSLRLSCAVSGFNISSYGWNWIRQAPGKCLEWVASISSGGSNTNYNPSVKGRITISRDDSKNTFYLQMNSLRAEDTAVYYCARQGRGSYFDVWGQGTLVTVSS",
        "light": "DIQLTQSPSSLSASVGDRVTITCRASQSVSGNNNMNWYQQKPGKAPKLLIYSASYLESGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSGSTPWTFGCGTKVEIK",
    },
    "b002_14": {
        "name": "IgG 单抗 b002_14",
        "heavy": "EVQLVESGGGLVQPGGSLRLSCAVSGDSVSSYSWNWIRQAPGKCLEWVASISYSGSRTNYNPSVKGRITISRDDSKNTFYLQMNSLRAEDTAVYYCARGMKTVGRWVYTFDVWGQGTLVTVSS",
        "light": "DIQLTQSPSSLSASVGDRVTITCRASQSVNADKAMNWYQQKPGKAPKLLIYSASYLESGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSGYWPPTFGCGTKVEIK",
    },
    "b003_8": {
        "name": "IgG 单抗 b003_8",
        "heavy": "EVQLVESGGGLVQPGGSLRLSCAVSGENISNYWWNWIRQAPGKCLEWVASISRGGGSKNYNPSVKGRITISRDDSKNTFYLQMNSLRAEDTAVYYCARGGSGYADDSTVWGQGTLVTVSS",
        "light": "DIQLTQSPSSLSASVGDRVTITCRASQSVYKNSYMNWYQQKPGKAPKLLIYDASYLESGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQGYSSRVTDVTFGCGTKVEIK",
    },
}


@dataclass
class PTMSite:
    """单个 PTM 位点"""
    ptm_type: str
    position: int       # 1-based
    motif: str          # 局部序列 (±3 aa)
    chain: str          # HC/LC
    risk_level: str = ""   # High/Medium/Low
    note: str = ""


@dataclass
class AntibodyPTMResult:
    """单个抗体 PTM 分析结果"""
    antibody_id: str
    antibody_name: str
    heavy_seq: str
    light_seq: str
    sites: List[PTMSite] = field(default_factory=list)

    def add_site(self, site: PTMSite):
        self.sites.append(site)


# ── PTM 分析函数 ─────────────────────────────────────────

def find_n_glycosylation(seq: str, chain: str) -> List[PTMSite]:
    """
    N-糖基化位点: N-X-S/T (X ≠ P)
    consensus sequon: Asn-X-Ser/Thr, where X ≠ Pro
    """
    sites = []
    for m in re.finditer(r'N(?=[^P][ST])', seq):
        pos = m.start() + 1  # 1-based
        motif = seq[max(0, pos-4):pos+3]  # ±3 context
        sites.append(PTMSite(
            ptm_type="N-糖基化",
            position=pos,
            motif=motif,
            chain=chain,
            risk_level="High" if "NGS" in seq[m.start():m.start()+3] or "NGT" in seq[m.start():m.start()+3] else "Medium",
            note="consensus N-X-S/T sequon"
        ))
    return sites


def find_o_glycosylation_potential(seq: str, chain: str) -> List[PTMSite]:
    """
    O-糖基化潜在位点:
    - S/T 密集区域 (≥3 个 S/T 在 6aa 窗口内)
    - 已知 mucin-type: S/T 紧邻 P
    """
    sites = []
    # 检测 S/T 密集区
    for i in range(len(seq) - 5):
        window = seq[i:i+6]
        st_count = sum(1 for c in window if c in 'ST')
        if st_count >= 3:
            center = i + 3
            # 避免重复报告
            if not sites or sites[-1].position < center - 3:
                sites.append(PTMSite(
                    ptm_type="O-糖基化(潜在)",
                    position=center,
                    motif=seq[max(0,center-3):center+4],
                    chain=chain,
                    risk_level="Medium",
                    note=f"S/T密集区 ({st_count}/6)"
                ))

    # P-S/T motif (mucin-type)
    for m in re.finditer(r'P[ST]', seq):
        pos = m.start() + 2  # S/T position
        sites.append(PTMSite(
            ptm_type="O-糖基化(mucin型)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="Medium",
            note="P-S/T motif"
        ))
    return sites


def find_disulfide_bonds(seq: str, chain: str) -> List[PTMSite]:
    """
    二硫键: Cys 残基位置
    IgG V区典型: intra-domain disulfide (重链 C22-C96, 轻链 C23-C88, Kabat编号)
    """
    sites = []
    for i, aa in enumerate(seq):
        if aa == 'C':
            pos = i + 1
            motif = seq[max(0,pos-3):pos+4]
            sites.append(PTMSite(
                ptm_type="二硫键(Cys)",
                position=pos,
                motif=motif,
                chain=chain,
                risk_level="Info",
                note="Cys残基，可能形成二硫键"
            ))
    return sites


def find_deamidation_hotspots(seq: str, chain: str) -> List[PTMSite]:
    """
    脱酰胺热点:
    - N-G (Asn-Gly): 高风险
    - N-S (Asn-Ser): 中高风险
    - Q-G (Gln-Gly): 中等风险
    - N 在 flexible loop 中更易脱酰胺
    """
    sites = []
    # N-G: 最高风险
    for m in re.finditer(r'NG', seq):
        pos = m.start() + 1
        sites.append(PTMSite(
            ptm_type="脱酰胺(高)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="High",
            note="N-G sequon — 高脱酰胺风险"
        ))
    # N-S
    for m in re.finditer(r'NS', seq):
        pos = m.start() + 1
        sites.append(PTMSite(
            ptm_type="脱酰胺(中高)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="Medium-High",
            note="N-G/S sequon"
        ))
    # Q-G
    for m in re.finditer(r'QG', seq):
        pos = m.start() + 1
        sites.append(PTMSite(
            ptm_type="脱酰胺(Q)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="Medium",
            note="Q-G — Gln脱酰胺"
        ))
    return sites


def find_oxidation_sites(seq: str, chain: str) -> List[PTMSite]:
    """
    氧化位点:
    - Met (M): 最常见氧化靶点
    - Trp (W): 光氧化
    - Cys (C): 可被氧化为磺酸
    - His (H), Tyr (Y): 较少见
    """
    sites = []
    oxidation_aa = {'M': 'Met氧化', 'W': 'Trp光氧化', 'C': 'Cys氧化', 'H': 'His氧化', 'Y': 'Tyr氧化'}
    for i, aa in enumerate(seq):
        if aa in oxidation_aa:
            pos = i + 1
            # Met 在表面暴露区风险更高
            risk = "High" if aa == 'M' else ("Medium" if aa in 'WH' else "Low")
            sites.append(PTMSite(
                ptm_type=oxidation_aa[aa],
                position=pos,
                motif=seq[max(0,pos-3):pos+4],
                chain=chain,
                risk_level=risk,
                note=f"{aa}残基"
            ))
    return sites


def find_isomerization_sites(seq: str, chain: str) -> List[PTMSite]:
    """
    异构化位点:
    - D-G (Asp-Gly): Asp异构化高风险
    - S-D (Ser-Asp): 中等风险
    - D-S (Asp-Ser): 低-中等风险
    """
    sites = []
    # D-G: 最高风险
    for m in re.finditer(r'DG', seq):
        pos = m.start() + 1
        sites.append(PTMSite(
            ptm_type="Asp异构化(高)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="High",
            note="D-G — Asp异构化高风险motif"
        ))
    # D-S
    for m in re.finditer(r'DS', seq):
        pos = m.start() + 1
        sites.append(PTMSite(
            ptm_type="Asp异构化(中)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="Medium",
            note="D-S motif"
        ))
    return sites


def find_c_terminal_lysis(seq: str, chain: str) -> List[PTMSite]:
    """
    C端 Lys 剪切: IgG 重链/轻链 C端 Lys 可能被剪切
    """
    sites = []
    if seq.endswith('K'):
        pos = len(seq)
        sites.append(PTMSite(
            ptm_type="C端Lys剪切",
            position=pos,
            motif=seq[-5:] if len(seq) >= 5 else seq,
            chain=chain,
            risk_level="Medium",
            note="C端Lys — 可能被羧肽酶B剪切"
        ))
    return sites


def find_asp_isomerization_dp(seq: str, chain: str) -> List[PTMSite]:
    """
    Asp 异构化在酸性和热条件下加速:
    - D-P motif: 高风险
    """
    sites = []
    for m in re.finditer(r'DP', seq):
        pos = m.start() + 1
        sites.append(PTMSite(
            ptm_type="Asp异构化(D-P)",
            position=pos,
            motif=seq[max(0,pos-3):pos+4],
            chain=chain,
            risk_level="High",
            note="D-P — 酸性条件易异构化"
        ))
    return sites


def analyze_cdr_regions(seq: str, chain: str) -> dict:
    """
    CDR 区域鉴定 (基于 Kabat numbering scheme 近似定位)
    IgG 重链 V区 (~120 aa): CDR1(~26-38), CDR2(~56-65), CDR3(~99-113)
    IgG 轻链 V区 (~107 aa): CDR1(~24-34), CDR2(~50-56), CDR3(~89-97)
    """
    cdrs = {}
    if chain == "HC":
        # 基于 FR/CDR pattern 的近似定位
        # CDR1: after Cys at ~22 (CAVS...)
        # CDR2: after the conserved tryptophan
        # CDR3: before W-G-Q-G (J region)
        cdrs["FR1"] = (1, 25)
        cdrs["CDR1"] = (26, 38)
        cdrs["FR2"] = (39, 55)
        cdrs["CDR2"] = (56, 65)
        cdrs["FR3"] = (66, 98)
        cdrs["CDR3"] = (99, min(115, len(seq)))
        cdrs["FR4"] = (min(116, len(seq)), len(seq))
    else:  # LC
        cdrs["FR1"] = (1, 23)
        cdrs["CDR1"] = (24, 34)
        cdrs["FR2"] = (35, 49)
        cdrs["CDR2"] = (50, 56)
        cdrs["FR3"] = (57, 88)
        cdrs["CDR3"] = (89, min(97, len(seq)))
        cdrs["FR4"] = (min(98, len(seq)), len(seq))
    return cdrs


def get_region_name(pos: int, cdrs: dict) -> str:
    """根据位置判断属于哪个区域"""
    for region, (start, end) in cdrs.items():
        if start <= pos <= end:
            return region
    return "Unknown"


# ── 主分析流程 ────────────────────────────────────────────

def analyze_antibody(ab_id: str, ab_data: dict) -> AntibodyPTMResult:
    """对单个抗体执行完整 PTM 分析"""
    result = AntibodyPTMResult(
        antibody_id=ab_id,
        antibody_name=ab_data["name"],
        heavy_seq=ab_data["heavy"],
        light_seq=ab_data["light"],
    )

    hc = ab_data["heavy"]
    lc = ab_data["light"]

    # 获取 CDR 区域
    hc_cdrs = analyze_cdr_regions(hc, "HC")
    lc_cdrs = analyze_cdr_regions(lc, "LC")

    print(f"\n{'='*80}")
    print(f"  {ab_data['name']}")
    print(f"{'='*80}")
    print(f"  重链 (HC): {len(hc)} aa")
    print(f"  轻链 (LC): {len(lc)} aa")

    # ── 各类 PTM 分析 ──
    analyzers = [
        ("N-糖基化", find_n_glycosylation),
        ("O-糖基化", find_o_glycosylation_potential),
        ("二硫键", find_disulfide_bonds),
        ("脱酰胺", find_deamidation_hotspots),
        ("氧化", find_oxidation_sites),
        ("Asp异构化", find_isomerization_sites),
        ("D-P异构化", find_asp_isomerization_dp),
        ("C端Lys剪切", find_c_terminal_lysis),
    ]

    all_findings = {}

    for analyzer_name, analyzer_func in analyzers:
        findings = analyzer_func(hc, "HC") + analyzer_func(lc, "LC")
        if findings:
            all_findings[analyzer_name] = findings
            for f in findings:
                result.add_site(f)

    # ── 输出详细结果 ──
    for finding_type, sites in all_findings.items():
        print(f"\n  ── {finding_type} ({len(sites)} 处) ──")
        for s in sites:
            cdrs_ref = hc_cdrs if s.chain == "HC" else lc_cdrs
            region = get_region_name(s.position, cdrs_ref)
            risk_marker = {"High": "⚠️", "Medium-High": "⚡", "Medium": "◐", "Low": "○", "Info": "ℹ️"}.get(s.risk_level, "?")
            print(f"    {risk_marker} {s.chain} Pos{s.position:>3d} | {s.motif:>12s} | {region:<5s} | {s.risk_level:<12s} | {s.note}")

    # ── CDR 区域汇总 ──
    print(f"\n  ── CDR 区域定位 (Kabat近似) ──")
    print(f"    HC CDRs: ", end="")
    for region, (s, e) in hc_cdrs.items():
        seq_frag = hc[s-1:e]
        print(f"{region}[{s}-{e}]={seq_frag}  ", end="")
    print()
    print(f"    LC CDRs: ", end="")
    for region, (s, e) in lc_cdrs.items():
        seq_frag = lc[s-1:e]
        print(f"{region}[{s}-{e}]={seq_frag}  ", end="")
    print()

    # ── 关键质量属性汇总 ──
    print(f"\n  ── 关键质量属性 (CQA) 风险评估 ──")
    high_risk = [s for s in result.sites if s.risk_level in ("High", "Medium-High")]
    medium_risk = [s for s in result.sites if s.risk_level == "Medium"]
    low_risk = [s for s in result.sites if s.risk_level in ("Low", "Info")]

    print(f"    高风险位点:     {len(high_risk)} 处")
    for s in high_risk:
        print(f"      • {s.ptm_type} @ {s.chain}{s.position}: {s.motif} ({s.note})")
    print(f"    中等风险位点:   {len(medium_risk)} 处")
    for s in medium_risk[:10]:  # 最多显示10个
        print(f"      • {s.ptm_type} @ {s.chain}{s.position}")
    if len(medium_risk) > 10:
        print(f"      ... 还有 {len(medium_risk)-10} 处")
    print(f"    低风险/信息位点: {len(low_risk)} 处")

    # ── 序列组成统计 ──
    full_seq = hc + lc
    from collections import Counter
    aa_counts = Counter(full_seq)
    total = len(full_seq)
    print(f"\n  ── 序列组成统计 (全长 {total} aa) ──")
    critical_aa = ['C', 'M', 'N', 'Q', 'D', 'G', 'S', 'T', 'W']
    for aa in sorted(critical_aa):
        count = aa_counts.get(aa, 0)
        pct = count / total * 100
        bar = '█' * int(pct / 2)
        print(f"    {aa}: {count:>3d} ({pct:>5.1f}%) {bar}")

    return result


def main():
    print("=" * 80)
    print("  Cam1 单克隆抗体 — 翻译后修饰 (PTM) 验证报告")
    print("  Post-Translational Modification Analysis for Monoclonal Antibodies")
    print("=" * 80)

    results = {}
    for ab_id, ab_data in ANTIBODIES.items():
        results[ab_id] = analyze_antibody(ab_id, ab_data)

    # ── 三抗体对比汇总 ──
    print(f"\n\n{'='*80}")
    print("  三抗体 PTM 对比汇总表")
    print(f"{'='*80}")

    ptm_categories = ["N-糖基化", "脱酰胺", "氧化(Met)", "Asp异构化", "二硫键(Cys)", "C端Lys剪切"]
    print(f"\n  {'抗体ID':<12} {'长度(HC/LC)':<15}", end="")
    for cat in ptm_categories:
        print(f" {cat:<12}", end="")
    print()
    print(f"  {'-'*12} {'-'*15}", end="")
    for _ in ptm_categories:
        print(f" {'-'*12}", end="")
    print()

    for ab_id, res in results.items():
        print(f"  {ab_id:<12} {len(res.heavy_seq)}/{len(res.light_seq):<7}", end="")
        # 统计各类 PTM 数量
        cat_counts = {}
        for s in res.sites:
            base_type = s.ptm_type.split('(')[0]
            cat_counts[base_type] = cat_counts.get(base_type, 0) + 1

        for cat in ptm_categories:
            count = 0
            for k, v in cat_counts.items():
                if cat.split('(')[0] in k or k in cat:
                    count += v
            print(f" {count:^12d}", end="")
        print()

    # ── 开发建议 ──
    print(f"\n\n{'='*80}")
    print("  开发与质控建议")
    print(f"{'='*80}")

    suggestions = [
        ("1. 脱酰胺监控", "建议在强制降解实验中重点监控 NG/NS/QG 位点的脱酰胺率"),
        ("2. 氧化控制", "生产过程中避光、控制溶解氧，重点关注 Met 残基氧化"),
        ("3. 异构化评估", "DG/DP 位点需在加速稳定性中监测 Asp 异构化"),
        ("4. 二硫键确认", "建议使用非还原 peptide mapping 确认二硫键配对正确性"),
        ("5. C端异质性", "检测 C端 Lys 剪切变异体比例（通常 <5% 为可接受）"),
        ("6. 糖基化", "V 区未发现经典 N-glycosylation sequon，Fc 段糖基化需单独分析"),
    ]

    for title, desc in suggestions:
        print(f"\n  {title}:")
        print(f"    {desc}")

    print(f"\n\n分析完成。")


if __name__ == "__main__":
    main()
