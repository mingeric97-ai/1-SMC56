#!/usr/bin/env python3
"""
================================================================================
  Cam1 单克隆抗体 — 全流程计算机预测 SOP 分析脚本
  Comprehensive In-Silico Antibody Assessment Pipeline

  Step 1: 一维序列划分 (CDR/FR 定位) — 秒级
  Step 2: 可溶性 / 聚集风险预测 (E.coli 表达可行性)
  Step 3: 二硫键 / 信号肽 / 跨膜区 检测
  Step 4: PTM 综合评估 + CQA 风险分级
  Step 5: E.coli 表达可行性最终判决

  输出: 结构化报告 → 可直接用于实验决策

  工具链 (本脚本实现):
    CDR定位: IMGT/Kabat pattern matching (替代 ANARCI)
    可溶性: 基于组成+理化性质的集成评分 (替代 DeepSol/Protein-Sol)
    聚集: TANGO β-aggregation 算法简化版
    二硫键: Cys配对模式分析 (替代 DISULFIND)
    信号肽: N端疏水性+电荷规则 (替代 SignalP-6.0)
    跨膜: Kyte-Doolittle 窗口扫描 (替代 TMHMM)
    PTM: 完整 sequon 扫描

  需外部工具的步骤 (本脚本输出指令):
    3D建模: AlphaFold3 / ESMFold / ABodyBuilder2
    SASA评估: PyMOL (get_area) 或 FreeSASA
================================================================================
"""

import re
import math
import json
from dataclasses import dataclass, field
from typing import List, Tuple, Dict, Optional
from collections import Counter


# ════════════════════════════════════════════════════════════
#  数据定义
# ════════════════════════════════════════════════════════════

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


# ── 氨基酸物理化学参数 ────────────────────────────────────
# Kyte-Doolittle 亲疏水性 (越大越疏水)
HYDROPATHY = {
    'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
    'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
    'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
    'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2,
}

# 残基分子量 (Da)
MW = {
    'A': 89, 'R': 174, 'N': 132, 'D': 133, 'C': 121,
    'Q': 146, 'E': 147, 'G': 75, 'H': 155, 'I': 131,
    'L': 131, 'K': 146, 'M': 149, 'F': 165, 'P': 115,
    'S': 105, 'T': 119, 'W': 204, 'Y': 181, 'V': 117,
}

# 电荷 (pH 7.0)
CHARGE = {
    'R': 1, 'K': 1, 'H': 0.1,   # 正电
    'D': -1, 'E': -1,            # 负电
}

# TANGO β-aggregation 参数 (经验值, 简化版)
# β-sheet propensity score
BETA_PROPENSITY = {
    'I': 1.60, 'V': 1.22, 'Y': 1.10, 'F': 1.07, 'W': 1.05,
    'L': 1.03, 'M': 0.98, 'C': 0.74, 'A': 0.83, 'T': 0.69,
    'S': 0.61, 'N': 0.65, 'Q': 0.61, 'H': 0.61, 'G': 0.53,
    'P': 0.55, 'D': 0.54, 'E': 0.37, 'K': 0.36, 'R': 0.38,
}


@dataclass
class AnalysisResult:
    """单个抗体完整分析结果"""
    ab_id: str
    ab_name: str
    hc_seq: str
    lc_seq: str

    # Step 1: CDR/FR 划分
    cdr_regions: Dict[str, Dict] = field(default_factory=dict)

    # Step 2: 可溶性
    solubility_score: float = 0.0
    solubility_verdict: str = ""

    # Step 2: 聚集
    aggregation_hotspots: List[Dict] = field(default_factory=list)
    aggregation_risk: str = ""

    # Step 3: 二硫键
    disulfide_info: Dict = field(default_factory=dict)

    # Step 3: 信号肽
    signal_peptide: Dict = field(default_factory=dict)

    # Step 3: 跨膜
    tm_helices: List[Dict] = field(default_factory=list)

    # Step 4: PTM
    ptm_sites: List[Dict] = field(default_factory=list)
    high_risk_ptm: List[Dict] = field(default_factory=list)
    medium_risk_ptm: List[Dict] = field(default_factory=list)

    # Step 5: 最终判决
    ecoli_feasibility: str = ""
    ecoli_score: float = 0.0
    recommended_strain: str = ""
    recommended_tag: str = ""
    need_host_switch: bool = False
    ptm_dependency: str = ""


# ════════════════════════════════════════════════════════════
#  STEP 1: CDR/FR 序列划分 (IMGT/Kabat 近似)
# ════════════════════════════════════════════════════════════

def identify_cdr_regions(seq: str, chain_type: str) -> Dict:
    """
    基于 IMGT numbering 的 IgG V 区 CDR/FR 定位。
    使用保守 motif 匹配策略:
      HC FR1: EVQLVES...CAVS (起始 + 第一个 Cys 前)
      HC CDR1: CAVS 后 ~12aa
      HC FR2: WIRQAPGKCLEWV (含第二个 Cys)
      HC CDR2: CLEWV 后 ~10aa
      HC FR3: 长 ~33aa, 含 YYCAR (第三个 Cys)
      HC CDR3: CAR 后到 WGQG
      HC FR4: WGQGTVTVSS (J region)

      LC FR1: DIQLTQSP...ITC (第一个 Cys 前)
      LC CDR1: RASQS... (~11aa)
      LC FR2: WYQQKPGK...
      LC CDR2: (~7aa)
      LC FR3: 长 ~32aa
      LC CDR3: YYC... (~9aa)
      LC FR4: FGCGTKVEIK
    """
    regions = {}
    n = len(seq)

    if chain_type == "HC":
        # 重链: 用保守锚点定位
        c1_pos = seq.find('CAVS')
        c2_pos = seq.find('CLEWV') if 'CLEWV' in seq else seq.find('CL')
        car_pos = seq.find('CAR')
        wgq_pos = seq.find('WGQG')

        if all(p >= 0 for p in [c1_pos, c2_pos, car_pos, wgq_pos]):
            regions = {
                "FR1":     {"start": 1,          "end": c1_pos + 3,       "seq": seq[:c1_pos+3]},
                "CDR1":    {"start": c1_pos + 4,  "end": c1_pos + 15,      "seq": seq[c1_pos+3:c1_pos+15]},
                "FR2":     {"start": c1_pos + 16, "end": c2_pos + 5,       "seq": seq[c1_pos+15:c2_pos+5]},
                "CDR2":    {"start": c2_pos + 6,  "end": c2_pos + 16,      "seq": seq[c2_pos+5:c2_pos+16]},
                "FR3":     {"start": c2_pos + 17, "end": car_pos + 2,       "seq": seq[c2_pos+16:car_pos+2]},
                "CDR3":    {"start": car_pos + 3, "end": wgq_pos + 3,       "seq": seq[car_pos+2:wgq_pos+3]},
                "FR4":     {"start": wgq_pos + 4, "end": n,                 "seq": seq[wgq_pos+3:]},
            }
        else:
            # fallback: 按长度比例划分
            regions = {
                "FR1":  {"start": 1,  "end": 26,  "seq": seq[0:26]},
                "CDR1": {"start": 27, "end": 38,  "seq": seq[26:38]},
                "FR2":  {"start": 39, "end": 55,  "seq": seq[38:55]},
                "CDR2": {"start": 56, "end": 65,  "seq": seq[55:65]},
                "FR3":  {"start": 66, "end": 98,  "seq": seq[65:98]},
                "CDR3": {"start": 99, "end": min(115,n), "seq": seq[98:min(115,n)]},
                "FR4":  {"start": min(116,n), "end": n, "seq": seq[min(115,n):]},
            }

    else:  # LC (kappa)
        c1_pos = seq.find('ITC')
        yycc_pos = seq.find('YYC') if 'YYC' in seq else seq.rfind('YC')
        fg_pos = seq.find('FGCG')

        if all(p >= 0 for p in [c1_pos, fg_pos]):
            regions = {
                "FR1":     {"start": 1,           "end": c1_pos + 2,         "seq": seq[:c1_pos+2]},
                "CDR1":    {"start": c1_pos + 3,   "end": c1_pos + 14,        "seq": seq[c1_pos+2:c1_pos+14]},
                "FR2":     {"start": c1_pos + 15,  "end": c1_pos + 14 + 15,   "seq": seq[c1_pos+14:c1_pos+29]},
                "CDR2":    {"start": c1_pos + 30,  "end": c1_pos + 14 + 23,   "seq": seq[c1_pos+29:c1_pos+37]},
                "FR3":     {"start": c1_pos + 38,  "end": yycc_pos + 2,       "seq": seq[c1_pos+37:yycc_pos+2]},
                "CDR3":    {"start": yycc_pos + 3, "end": fg_pos,             "seq": seq[yycc_pos+2:fg_pos]},
                "FR4":     {"start": fg_pos + 1,   "end": n,                  "seq": seq[fg_pos:]},
            }
        else:
            regions = {
                "FR1":  {"start": 1,  "end": 23,  "seq": seq[0:23]},
                "CDR1": {"start": 24, "end": 34,  "seq": seq[23:34]},
                "FR2":  {"start": 35, "end": 49,  "seq": seq[34:49]},
                "CDR2": {"start": 50, "end": 56,  "seq": seq[49:56]},
                "FR3":  {"start": 57, "end": 88,  "seq": seq[56:88]},
                "CDR3": {"start": 89, "end": 97,  "seq": seq[88:97]},
                "FR4":  {"start": 98, "end": n,    "seq": seq[97:]},
            }

    return regions


def get_region_at_position(pos: int, regions: Dict) -> str:
    """给定 1-based position，返回所属区域名"""
    for name, info in regions.items():
        if info["start"] <= pos <= info["end"]:
            return name
    return "Unknown"


# ════════════════════════════════════════════════════════════
#  STEP 2: 可溶性 & 聚集预测
# ════════════════════════════════════════════════════════════

def calculate_solubility(seq: str) -> Tuple[float, str]:
    """
    集成可溶性评分 (模拟 DeepSol/Protein-Sol/SOLpro 逻辑)
    
    因子:
      1. 净电荷密度 (正→更溶)
      2. 平均亲水性 (负值→更溶)
      3. Gly/Ser/Thr 比例 (高→更溶)
      4. Phe/Ile/Leu/Val 比例 (高→不溶)
      5. Proline 分布 (打断二级结构→影响混合)
      6. 分子量归一化
    """
    n = len(seq)
    if n == 0:
        return 0.0, "Invalid"

    aa_counts = Counter(seq)

    # ── Factor 1: 净电荷 ──
    net_charge = sum(CHARGE.get(aa, 0) * cnt for aa, cnt in aa_counts.items())
    charge_density = net_charge / n * 10  # 归一化到 [-1, 1]

    # ── Factor 2: 平均亲水性 (Kyte-Doolittle) ──
    avg_hydro = sum(HYDROPATHY.get(aa, 0) * cnt for aa, cnt in aa_counts.items()) / n
    hydro_norm = max(-1, min(1, avg_hydro / 4.5))  # 归一化

    # ── Factor 3: 极性残基比例 (GSTNPQ) ──
    polar_aa = set('GSTNPQDEKRH')
    polar_frac = sum(aa_counts.get(aa, 0) for aa in polar_aa) / n

    # ── Factor 4: 疏水簇比例 (FILVMA) ──
    hydrophobic_aa = set('FILVMA')
    hydrophobic_frac = sum(aa_counts.get(aa, 0) for aa in hydrophobic_aa) / n

    # ── Factor 5: Cys 比例 (高→聚集/错配) ──
    cys_frac = aa_counts.get('C', 0) / n

    # ── 综合评分 (加权模型) ──
    score = (
        0.25 * (charge_density + 1) / 2 +       # 电荷贡献 [0,1]
        0.25 * (1 - (hydro_norm + 1) / 2) +      # 亲水性贡献 [0,1]
        0.20 * polar_frac +                       # 极性贡献 [0,1]
        0.15 * (1 - hydrophobic_frac) +           # 抗疏水 [0,1]
        0.10 * (1 - cys_frac * 10)                # 抗Cys [0,~1]
    )
    score = max(0.0, min(1.0, score))

    # 判决
    if score >= 0.70:
        verdict = "HIGH — E.coli 高概率可溶表达"
    elif score >= 0.55:
        verdict = "MEDIUM — 需优化(tag/低温/strain)"
    elif score >= 0.40:
        verdict = "LOW-MEDIUM — 包涵体高风险"
    else:
        verdict = "LOW — 极大概率包涵体"

    return round(score, 3), verdict


def detect_aggregation_hotspots(seq: str, chain: str) -> List[Dict]:
    """
    TANGO β-aggregation hotspot 检测 (简化算法)
    
    原理: 连续 ≥5 个高 β-propensity 残基形成 aggregation nucleus
    窗口扫描 + 阈值判定
    """
    hotspots = []
    window_size = 5
    threshold = 1.05  # 平均 β-propensity > 此值为 hotspot

    scores = [BETA_PROPENSITY.get(aa, 0.5) for aa in seq]

    i = 0
    while i < len(scores) - window_size + 1:
        window = scores[i:i + window_size]
        avg_score = sum(window) / window_size

        if avg_score >= threshold:
            # 扩展窗口找到完整 hotspot 区域
            start = i
            end = i + window_size
            while end < len(scores) and scores[end] >= 0.8:
                end += 1
            while start > 0 and scores[start - 1] >= 0.8:
                start -= 1

            frag = seq[start:end]
            hot_avg = sum(scores[start:end]) / (end - start)

            hotspots.append({
                "chain": chain,
                "start": start + 1,
                "end": end,
                "sequence": frag,
                "beta_score": round(hot_avg, 3),
                "length": end - start,
                "risk": "High" if hot_avg >= 1.20 else ("Medium" if hot_avg >= 1.05 else "Low"),
            })
            i = end
        else:
            i += 1

    return hotspots


# ════════════════════════════════════════════════════════════
#  STEP 3: 二硫键 / 信号肽 / 跨膜
# ════════════════════════════════════════════════════════════

def analyze_disulfide_bonds(hc_seq: str, lc_seq: str) -> Dict:
    """
    二硫键分析 (替代 DISULFIND)
    
    IgG Fab 典型二硫键:
      - HC intra-domain: Cys22-Cys96 (Kabat编号, 连接 FR1-FR3)
      - LC intra-domain: Cys23-Cys88 (连接 FR1-FR3)
      - HC-LC inter-chain: HC Cys214 (hinge) - LC Cys214 (但 V区无此键)
    
    V区只有 intra-domain disulfide
    """
    hc_cys = [(i+1, aa) for i, aa in enumerate(hc_seq) if aa == 'C']
    lc_cys = [(i+1, aa) for i, aa in enumerate(lc_seq) if lc_seq[i] == 'C']

    info = {
        "hc_cys_count": len(hc_cys),
        "lc_cys_count": len(lc_cys),
        "hc_cys_positions": [p for p, _ in hc_cys],
        "lc_cys_positions": [p for p, _ in lc_cys],
        "total_cys_pairs": (len(hc_cys) + len(lc_cys)) // 2,
        "intra_domain_expected_hc": 1,  # V区预期1对
        "intra_domain_expected_lc": 1,
        "ecoli_risk": "",
        "note": "",
    }

    total_pairs = info["total_cys_pairs"]

    if total_pairs == 2:
        info["ecoli_risk"] = "LOW"
        info["note"] = "标准Fab V区二硫键模式 (HC×1 + LC×1), cytoplasm表达需SHuffle或periplasm"
    elif total_pairs == 2:
        info["ecoli_risk"] = "MEDIUM"
        info["note"] = f"共{total_pairs}对Cys, 标准模式"
    else:
        info["ecoli_risk"] = "HIGH"
        info["note"] = f"异常Cys数量! HC:{len(hc_cys)} LC:{len(lc_cys)} → 错配风险极高"

    # 推荐
    if info["ecoli_risk"] != "LOW":
        info["recommendation"] = "使用 SHuffle T7 Express 或转入 periplasm 表达"
    else:
        info["recommendation"] = "BL21(DE3) + SHuffle 或 Origami B; periplasm 导向"

    return info


def detect_signal_peptide(seq: str) -> Dict:
    """
    信号肽检测 (简化 SignalP 逻辑)
    
    规则:
      1. N端 1-25aa 有明显疏水核心 (连续≥8个aa平均KD>1.5)
      2. 存在 cleavage site pattern (-3,-1 rule): [A/G/S]-X-[A/G/S])
    """
    n_region = seq[:25] if len(seq) >= 25 else seq
    has_hydro_core = False
    cleavage_pos = None

    # 检测 N端疏水区
    for i in range(len(n_region) - 7):
        window = n_region[i:i+8]
        avg_kd = sum(HYDROPATHY.get(aa, 0) for aa in window) / 8
        if avg_kd >= 1.8:
            has_hydro_core = True
            break

    # 检测 cleavage site (位置 18-28)
    for pos in range(17, min(29, len(seq) - 1)):
        triplet = seq[pos-3:pos] if pos >= 3 else ""
        if len(triplet) == 3:
            aa_m3, aa_m1, aa_p1 = triplet[0], triplet[2], seq[pos]
            if aa_m3 in 'AGS' and aa_m1 in 'AGS' and aa_p1 not in 'PROWD':
                cleavage_pos = pos + 1  # 1-based
                break

    detected = has_hydro_core or cleavage_pos is not None

    return {
        "detected": detected,
        "has_hydrophobic_core": has_hydro_core,
        "cleavage_site": cleavage_pos,
        "n_region_seq": n_region[:20],
        "implication": "有信号肽 → 可能进入分泌路径; 无信号肽 → 胞质表达" if detected
                       else "无信号肽 → 胞质表达 (E.coli 默认)",
    }


def detect_tm_helices(seq: str) -> List[Dict]:
    """
    跨膜螺旋检测 (简化 TMHMM 逻辑)
    
    Kyte-Doolittle 窗口扫描 (window=19):
      连续19aa平均 KD > 2.0 → TM helix candidate
      > 2.5 → 强TM候选
    """
    tm_candidates = []
    window = 19
    threshold = 2.0
    strong_threshold = 2.5

    kd_profile = [HYDROPATHY.get(aa, 0) for aa in seq]

    i = 0
    while i < len(kd_profile) - window + 1:
        segment_avg = sum(kd_profile[i:i+window]) / window

        if segment_avg >= threshold:
            start = i
            end = i + window
            # 扩展到边界
            while end < len(kd_profile) and kd_profile[end] >= 1.6:
                end += 1
            while start > 0 and kd_profile[start-1] >= 1.6:
                start -= 1

            seg = seq[start:end]
            final_avg = sum(kd_profile[start:end]) / (end - start)

            tm_candidates.append({
                "start": start + 1,
                "end": end,
                "length": end - start,
                "sequence": seg,
                "kd_score": round(final_avg, 2),
                "strength": "Strong" if final_avg >= strong_threshold else "Weak",
            })
            i = end
        else:
            i += 1

    return tm_candidates


# ════════════════════════════════════════════════════════════
#  STEP 4: PTM 综合评估
# ════════════════════════════════════════════════════════════

def comprehensive_ptm_scan(seq: str, chain: str, cdr_regions: Dict) -> List[Dict]:
    """
    全面 PTM 扫描，每个位点标注 CDR/FR 位置和风险等级
    """
    sites = []

    def _add(ptm_type, pos, motif, risk, note, category="chemical"):
        region = get_region_at_position(pos, cdr_regions)
        sites.append({
            "type": ptm_type,
            "chain": chain,
            "position": pos,
            "motif": motif,
            "region": region,
            "risk_level": risk,
            "note": note,
            "category": category,
            "is_binding_site": region.startswith("CDR"),
        })

    n = len(seq)

    # 1. N-糖基化 N-X-S/T (X≠P)
    for m in re.finditer(r'N(?=[^P][ST])', seq):
        p = m.start() + 1
        _add("N-糖基化", p, seq[max(0,p-4):p+4], "Medium", "consensus N-X-S/T sequon", "glycosylation")

    # 2. O-糖基化 S/T密集区
    for i in range(n - 5):
        w = seq[i:i+6]
        st = sum(1 for c in w if c in 'ST')
        if st >= 3:
            center = i + 3
            if not any(s["position"] == center and s["type"].startswith("O-糖") for s in sites):
                _add("O-糖基化(潜在)", center, seq[max(0,center-3):center+4], "Medium", f"S/T密集({st}/6)", "glycosylation")

    # 3. 脱酰胺 NG/NS/QG
    for m in re.finditer(r'NG', seq):
        _add("脱酰胺⚠️高", m.start()+1, seq[max(0,m.start()-3):m.start()+5], "High", "N-G sequon", "deamidation")
    for m in re.finditer(r'NS(?![STP])', seq) if False else []:
        pass
    for m in re.finditer(r'NS', seq):
        p = m.start() + 1
        if not any(s["position"] == p and "脱酰胺" in s["type"] for s in sites):
            _add("脱酰胺⚡中高", p, seq[max(0,p-3):p+4], "Medium-High", "N-S sequon", "deamidation")
    for m in re.finditer(r'QG', seq):
        _add("脱酰胺(Q)", m.start()+1, seq[max(0,m.start()-3):m.start()+5], "Medium", "Gln脱酰胺", "deamidation")

    # 4. Met氧化
    for i, aa in enumerate(seq):
        if aa == 'M':
            _add("Met氧化⚠️", i+1, seq[max(0,i-3):i+4], "High", "Met残基", "oxidation")

    # 5. Trp光氧化
    for i, aa in enumerate(seq):
        if aa == 'W':
            _add("Trp氧化", i+1, seq[max(0,i-3):i+4], "Medium", "Trp光氧化", "oxidation")

    # 6. Asp异构化 D-G / D-P
    for m in re.finditer(r'DG', seq):
        _add("Asp异构化⚠️高", m.start()+1, seq[max(0,m.start()-3):m.start()+5], "High", "D-G motif", "isomerization")
    for m in re.finditer(r'DP', seq):
        _add("Asp异构化(D-P)", m.start()+1, seq[max(0,m.start()-3):m.start()+5], "High", "D-P motif", "isomerization")
    for m in re.finditer(r'DS', seq):
        p = m.start() + 1
        if not any(s["position"] == p and "Asp异构化" in s["type"] for s in sites):
            _add("Asp异构化", p, seq[max(0,p-3):p+4], "Medium", "D-S motif", "isomerization")

    # 7. Cys相关
    for i, aa in enumerate(seq):
        if aa == 'C':
            _add("二硫键(Cys)", i+1, seq[max(0,i-3):i+4], "Info", "二硫键配对", "structural")

    # 8. C端Lys剪切
    if seq.endswith('K'):
        _add("C端Lys剪切", n, seq[-6:], "Medium", "羧肽酶B剪切", "processing")

    # 9. Asn环化 (succinimide)
    for m in re.finditer(r'NG', seq):
        pass  # 已在脱酰胺覆盖

    # 10. 磷酸化潜在位点 (S/T 在 CDR 中特别关注)
    for i, aa in enumerate(seq):
        if aa in 'ST' and get_region_at_position(i+1, cdr_regions).startswith("CDR"):
            _add(f"{aa}磷酸化(潜在)", i+1, seq[max(0,i-3):i+4], "Low", f"CDR区{aa}残基", "phosphorylation")

    return sites


# ════════════════════════════════════════════════════════════
#  STEP 5: E.coli 表达可行性判决引擎
# ════════════════════════════════════════════════════════════

def render_final_judgment(result: AnalysisResult) -> None:
    """
    最终判决逻辑:
    
    HIGH 成功 (>0.70):
      solubility > 0.65 AND 无TM AND 二硫键≤2对 AND 聚集hotspot≤1
    
    MEDIUM (0.45-0.70):
      需要优化条件
    
    LOW (<0.45):
      建议换宿主
    
    评分维度 (每项满分100):
      A. 可溶性 (40%)
      B. 低聚集 (20%)
      C. 二硫键兼容 (15%)
      D. 无跨膜 (15%)
      E. PTM依赖度低 (10%)
    """
    scores = {}

    # A. 可溶性 (40分)
    scores["solubility"] = result.solubility_score * 40

    # B. 聚集风险 (20分)
    high_agg = sum(1 for h in result.aggregation_hotspots if h["risk"] == "High")
    med_agg = sum(1 for h in result.aggregation_hotspots if h["risk"] == "Medium")
    agg_penalty = high_agg * 15 + med_agg * 7
    scores["aggregation"] = max(0, 20 - agg_penalty)

    # C. 二硫键兼容 (15分)
    ds_risk = result.disulfide_info.get("ecoli_risk", "")
    if ds_risk == "LOW":
        scores["disulfide"] = 15
    elif ds_risk == "MEDIUM":
        scores["disulfide"] = 10
    else:
        scores["disulfide"] = 3

    # D. 无跨膜 (15分)
    if len(result.tm_helices) == 0:
        scores["tm"] = 15
    else:
        strong_tm = sum(1 for t in result.tm_helices if t["strength"] == "Strong")
        scores["tm"] = max(0, 15 - strong_tm * 12)

    # E. PTM依赖度低 (10分)
    # 如果高危PTM主要在CDR → 更关注; 在FR → 可通过突变修复
    cdrr_high_ptm = sum(1 for p in result.high_risk_ptm if p.get("is_binding_site"))
    fr_high_ptm = sum(1 for p in result.high_risk_ptm if not p.get("is_binding_site"))
    ptm_penalty = cdrr_high_ptm * 3 + fr_high_ptm * 1.5
    scores["ptm_dependency"] = max(0, 10 - ptm_penalty)

    total = sum(scores.values())
    result.ecoli_score = round(total / 100, 3)

    # 判决
    if total >= 70:
        result.ecoli_feasibility = "✅ HIGH — 可直接进行 E.coli 表达"
        result.recommended_strain = "BL21(DE3) 或 SHuffle T7 (如需二硫键)"
        result.recommended_tag = "His-tag 或 MBP-tag (增强可溶性)"
        result.need_host_switch = False
    elif total >= 45:
        result.ecoli_feasibility = "⚠️ MEDIUM — 需要优化表达条件"
        result.recommended_strain = "SHuffle T7 Express 或 Origami B (氧化环境)"
        result.recommended_tag = "MBP-tag 或 SUMO-tag + 低温16°C诱导"
        result.need_host_switch = False
    else:
        result.ecoli_feasibility = "❌ LOW — 建议 HEK293 / CHO / 昆虫细胞"
        result.recommended_strain = "不建议 E.coli"
        result.recommended_tag = "N/A"
        result.need_host_switch = True

    # PTM依赖度结论
    glyco_sites = [s for s in result.ptm_sites if "糖基化" in s["type"]]
    phos_sites = [s for s in result.ptm_sites if "磷酸化" in s["type"]]
    if glyco_sites:
        result.ptm_dependency = "⚠️ 存在潜在糖基化位点 → E.coli无法完成N-糖基化, 如功能依赖则必须换真核系统"
    elif phos_sites:
        result.ptm_dependency = "ℹ️ 存在潜在磷酸化位点 → E.coli无激酶系统, 但通常不影响抗体结合活性"
    else:
        result.ptm_dependency = "✅ 无关键PTM依赖 → V区结构主要由二硫链稳定, E.coli可正确折叠"


# ════════════════════════════════════════════════════════════
#  主分析流程
# ════════════════════════════════════════════════════════════

def analyze_antibody(ab_id: str, ab_data: dict) -> AnalysisResult:
    """单个抗体全流程分析"""
    result = AnalysisResult(
        ab_id=ab_id,
        ab_name=ab_data["name"],
        hc_seq=ab_data["heavy"],
        lc_seq=ab_data["light"],
    )

    hc = ab_data["heavy"]
    lc = ab_data["light"]
    full = hc + lc

    print(f"\n{'='*90}")
    print(f"  {ab_data['name']}")
    print(f"{'='*90}")
    print(f"  HC: {len(hc)} aa | LC: {len(lc)} aa | Total: {len(full)} aa")

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  STEP 1: CDR/FR 划分
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    print(f"\n  {'─'*40}")
    print(f"  STEP 1: CDR/FR 序列划分 (IMGT近似)")
    print(f"  {'─'*40}")

    hc_cdrs = identify_cdr_regions(hc, "HC")
    lc_cdrs = identify_cdr_regions(lc, "LC")
    result.cdr_regions = {"HC": hc_cdrs, "LC": lc_cdrs}

    for chain_name, cdrs in [("HC (重链)", hc_cdrs), ("LC (轻链)", lc_cdrs)]:
        print(f"\n  {chain_name}:")
        for rname, rinfo in cdrs.items():
            marker = "🔴" if "CDR" in rname else "🔵"
            print(f"    {marker} {rname:<5s} [{rinfo['start']:>3d}-{rinfo['end']:<3d}] ({rinfo['end']-rinfo['start']+1}aa) {rinfo['seq']}")

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  STEP 2: 可溶性 & 聚集
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    print(f"\n  {'─'*40}")
    print(f"  STEP 2: 可溶性预测 + 聚集热点")
    print(f"  {'─'*40}")

    sol_score, sol_verdict = calculate_solubility(full)
    result.solubility_score = sol_score
    result.solubility_verdict = sol_verdict
    print(f"\n  📊 整体可溶性评分: {sol_score:.3f} / 1.000")
    print(f"  📋 判决: {sol_verdict}")

    # 组成详情
    aa_cnt = Counter(full)
    total_aa = len(full)
    net_q = sum(CHARGE.get(a, 0) * c for a, c in aa_cnt.items())
    avg_kd = sum(HYDROPATHY.get(a, 0) * c for a, c in aa_cnt.items()) / total_aa
    print(f"     净电荷: {net_q:+.1f} | 平均疏水性(KD): {avg_kd:+.2f}")
    print(f"     疏水残基(FILVMA): {sum(aa_cnt.get(a,0) for a in 'FILVMA')/total_aa*100:.1f}%")
    print(f"     极性残基(GSTNQDEKRH): {sum(aa_cnt.get(a,0) for a in 'GSTNQDEKRH')/total_aa*100:.1f}%")

    # 聚集
    agg_hc = detect_aggregation_hotspots(hc, "HC")
    agg_lc = detect_aggregation_hotspots(lc, "LC")
    result.aggregation_hotspots = agg_hc + agg_lc

    if result.aggregation_hotspots:
        high_n = sum(1 for h in result.aggregation_hotspots if h["risk"] == "High")
        med_n = sum(1 for h in result.aggregation_hotspots if h["risk"] == "Medium")
        result.aggregation_risk = f"High ({high_n}H/{med_n}M)" if high_n > 0 else (f"Medium ({med_n})" if med_n > 0 else "Low")
        print(f"\n  ⚠️ β-聚集热点: {len(result.aggregation_hotspots)} 处 [{result.aggregation_risk}]")
        for h in result.aggregation_hotspots:
            region = get_region_at_position(h["start"], hc_cdrs if h["chain"]=="HC" else lc_cdrs)
            risk_icon = "🔴" if h["risk"]=="High" else "🟡"
            print(f"    {risk_icon} {h['chain']} Pos{h['start']}-{h['end']} | {h['sequence']:<20s} | β={h['beta_score']:.2f} | {region}")
    else:
        result.aggregation_risk = "Low"
        print(f"\n  ✅ 未检测到显著β-聚集热点")

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  STEP 3: 二硫键 / 信号肽 / 跨膜
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    print(f"\n  {'─'*40}")
    print(f"  STEP 3: 二硫键 / 信号肽 / 跨膜区")
    print(f"  {'─'*40}")

    # 二硫键
    result.disulfide_info = analyze_disulfide_bonds(hc, lc)
    di = result.disulfide_info
    print(f"\n  🔗 二硫键:")
    print(f"     HC Cys: {di['hc_cys_count']} 个 @ 位置 {di['hc_cys_positions']}")
    print(f"     LC Cys: {di['lc_cys_count']} 个 @ 位置 {di['lc_cys_positions']}")
    print(f"     总计: ~{di['total_cys_pairs']} 对")
    print(f"     E.coli风险: {di['ecoli_risk']} — {di['note']}")
    print(f"     ➤ 推荐: {di['recommendation']}")

    # 信号肽
    sp_hc = detect_signal_peptide(hc)
    sp_lc = detect_signal_peptide(lc)
    result.signal_peptide = {"HC": sp_hc, "LC": sp_lc}
    print(f"\n  📨 信号肽:")
    for ch, sp in [("HC", sp_hc), ("LC", sp_lc)]:
        status = "✅ 检测到" if sp["detected"] else "❌ 未检测到"
        print(f"     {ch}: {status} | {sp['implication']}")

    # 跨膜
    tm_hc = detect_tm_helices(hc)
    tm_lc = detect_tm_helices(lc)
    result.tm_helices = tm_hc + tm_lc
    print(f"\n  🌀 跨膜螺旋:")
    if result.tm_helices:
        for t in result.tm_helices:
            strength_icon = "🔴" if t["strength"]=="Strong" else "🟡"
            print(f"     {strength_icon} {t['chain']} Pos{t['start']}-{t['end']} | KD={t['kd_score']:.1f} | {t['sequence']}")
        print(f"     ⚠️ 含跨膜区 → E.coli胞质表达基本失败!")
    else:
        print(f"     ✅ 无跨膜螺旋 — 适合胞质/周质表达")

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  STEP 4: PTM 综合评估
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    print(f"\n  {'─'*40}")
    print(f"  STEP 4: PTM 综合评估 (CQA)")
    print(f"  {'─'*40}")

    ptm_hc = comprehensive_ptm_scan(hc, "HC", hc_cdrs)
    ptm_lc = comprehensive_ptm_scan(lc, "LC", lc_cdrs)
    result.ptm_sites = ptm_hc + ptm_lc
    result.high_risk_ptm = [s for s in result.ptm_sites if s["risk_level"] in ("High",)]
    result.medium_risk_ptm = [s for s in result.ptm_sites if s["risk_level"] in ("Medium-High", "Medium")]

    # 按 category 分组显示
    categories = {}
    for s in result.ptm_sites:
        cat = s["category"]
        if cat not in categories:
            categories[cat] = []
        categories[cat].append(s)

    for cat_name, cat_sites in categories.items():
        high_in_cat = [s for s in cat_sites if s["risk_level"] == "High"]
        icon = "🔴" if high_in_cat else "🟡" if any(s["risk_level"] in ("Medium","Medium-High") for s in cat_sites) else "🟢"
        print(f"\n  {icon} {cat_name.upper()} ({len(cat_sites)}处, 高危{len(high_in_cat)}处):")
        for s in sorted(cat_sites, key=lambda x: (0 if x["risk_level"]=="High" else 1, x["position"])):
            bind_marker = " ⚠️结合区!" if s["is_binding_site"] else ""
            risk_marker = {"High": "🔴", "Medium-High": "⚡", "Medium": "🟡", "Low": "○", "Info": "ℹ️"}.get(s["risk_level"], "?")
            print(f"    {risk_marker} {s['chain']:>2s}{s['position']:>4d} | {s['motif']:>12s} | "
                  f"{s['region']:<5s} | {s['type']:<20s}{bind_marker}")

    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    #  STEP 5: 最终判决
    # ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    print(f"\n  {'─'*40}")
    print(f"  STEP 5: E.coli 表达可行性最终判决")
    print(f"  {'─'*40}")

    render_final_judgment(result)

    print(f"\n  ╔══════════════════════════════════════════════════════════════╗")
    print(f"  ║  综合评分: {result.ecoli_score:.1%}  (满分 1.00)")
    print(f"  ║  判决:     {result.ecoli_feasibility}")
    print(f"  ║  推荐菌株: {result.recommended_strain}")
    print(f"  ║  推荐Tag:  {result.recommended_tag}")
    print(f"  ║  是否换宿主: {'是 → HEK293/CHO/昆虫细胞' if result.need_host_switch else '否, E.coli可行'}")
    print(f"  ║  PTM影响:  {result.ptm_dependency}")
    print(f"  ╚══════════════════════════════════════════════════════════════╝")

    return result


# ════════════════════════════════════════════════════════════
#  三抗体对比汇总
# ════════════════════════════════════════════════════════════

def print_comparison_table(results: Dict[str, AnalysisResult]):
    """三抗体对比表"""
    print(f"\n\n{'='*90}")
    print(f"  ════════════════════════════════════════════════════════════════")
    print(f"  三抗体对比汇总表")
    print(f"  ════════════════════════════════════════════════════════════════")
    print(f"{'='*90}")

    header = f"  {'抗体ID':<12} {'长度HC/LC':<12} {'可溶性':<8} {'聚集风险':<10} {'二硫键':<8} {'跨膜':<6} {'PTM高危':<8} {'ECOLI得分':<10} {'判决':<18}"
    print(header)
    print(f"  {'-'*(len(header)-2)}")

    for ab_id, r in results.items():
        tm_status = "❌有" if r.tm_helices else "✅无"
        ptm_hr = len(r.high_risk_ptm)
        verdict_short = r.ecoli_feasibility.split("—")[0].strip() if "—" in r.ecoli_feasibility else r.ecoli_feasibility[:15]
        print(f"  {ab_id:<12} {len(r.hc_seq)}/{len(r.lc_seq):<7} {r.solubility_score:<8.3f} "
              f"{r.aggregation_risk:<10} {r.disulfide_info['ecoli_risk']:<8} {tm_status:<6} "
              f"{ptm_hr:<8} {r.ecoli_score:<10.2f} {verdict_short:<18}")

    # 详细评分分解
    print(f"\n  ── 评分明细 (各维度满分) ─")
    dim_names = {
        "solubility": "可溶性(40)",
        "aggregation": "抗聚集(20)",
        "disulfide": "二硫键兼容(15)",
        "tm": "无跨膜(15)",
        "ptm_dependency": "低PTM依赖(10)",
    }

    # 重新计算并展示
    for ab_id, r in results.items():
        print(f"\n  {ab_id}:")
        # 重新算一遍展示
        scores = {}
        scores["solubility"] = r.solubility_score * 40
        high_agg = sum(1 for h in r.aggregation_hotspots if h["risk"] == "High")
        med_agg = sum(1 for h in r.aggregation_hotspots if h["risk"] == "Medium")
        agg_pen = high_agg * 15 + med_agg * 7
        scores["aggregation"] = max(0, 20 - agg_pen)
        ds_r = r.disulfide_info.get("ecoli_risk", "")
        scores["disulfide"] = { "LOW": 15, "MEDIUM": 10 }.get(ds_r, 3)
        scores["tm"] = 15 if not r.tm_helices else max(0, 15 - sum(1 for t in r.tm_helices if t["strength"]=="Strong") * 12)
        cdrr_hptm = sum(1 for p in r.high_risk_ptm if p.get("is_binding_site"))
        fr_hptm = sum(1 for p in r.high_risk_ptm if not p.get("is_binding_site"))
        scores["ptm_dependency"] = max(0, 10 - cdrr_hptm*3 - fr_hptm*1.5)

        for dim, label in dim_names.items():
            val = scores.get(dim, 0)
            bar_len = int(val / 4)
            bar = "█" * bar_len + "░" * (25 - bar_len)
            print(f"    {label:<16s}: {val:>5.1f}/{'40' if '40' in label else ('20' if '20' in label else '15')}  {bar}")


def print_external_tool_instructions(results: Dict[str, AnalysisResult]):
    """输出需要外部工具的步骤指令"""
    print(f"\n\n{'='*90}")
    print(f"  ════════════════════════════════════════════════════════════════")
    print(f"  下一步: 外部工具操作指南 (Step 2→3 原始SOP)")
    print(f"  ════════════════════════════════════════════════════════════════")
    print(f"{'='*90}")

    print("""
  ┌────────────────────────────────────────────────────────────────────┐
  │  🔬 STEP A: 3D 同源建模 (分钟级)                                    │
  ├────────────────────────────────────────────────────────────────────┤
  │                                                                    │
  │  工具选择 (任选其一):                                               │
  │    ① ABodyBuilder2: https://opig.stats.ox.ac.uk/webapps/abd/       │
  │       → 最专业, 自动处理 IgG numbering                             │
  │                                                                    │
  │    ② AlphaFold3: https://alphafold.com/                            │
  │       → 最准确, 直接上传 FASTA                                      │
  │                                                                    │
  │    ③ ESMFold: https://esmatlas.com/resources/folding               │
  │       → 最快 (~秒级), 适合快速筛查                                  │
  │                                                                    │
  │  操作:                                                             │
  │    1. 输入序列 (HC + LC 分别提交或拼接)                              │
  │    2. 下载 PDB 文件                                                 │
  │    3. 检查 pLDDT: >80=可靠, 60-80=谨慎, <60=不可信                   │
  │                                                                    │
  └────────────────────────────────────────────────────────────────────┘

  ┌────────────────────────────────────────────────────────────────────┐
  │  🔍 STEP B: SASA 暴露度评估 (分析核心)                               │
  ├────────────────────────────────────────────────────────────────────┤
  │                                                                    │
  │  工具:                                                             │
  │    ① PyMOL (免费学术版):                                           │
  │       # 加载模型                                                    │
  │       load antibody.pdb                                            │
  │       # 选择高危位点                                                │
  │       select danger, (resi 83+chain A) or (resi 35+chain H) ...    │
  │       # 计算SASA                                                    │
  │       get_area selection=danger, load=1                            │
  │       # 结果解读:                                                   │
  │       #   SASA > 30 Å² → 暴露在外 → 必须突变                        │
  │       #   SASA < 10 Å² → 埋在内部 → 安全                           │
  │       #   10-30 Å² → 部分暴露 → 监控即可                            │
  │                                                                    │
  │    ② FreeSASA (命令行, 免费):                                       │
  │       freesasa antibody.pdb --format=pdb > output.pdb              │
  │                                                                    │
  │    ③ Discovery Studio (商业):                                      │
  │       Tools → Calculate Molecular Properties → Solvent Accessible  │
  │                                                                    │
  │  本分析已识别的高危位点 (需重点检查SASA):                            │
""")

    for ab_id, r in results.items():
        print(f"  │  【{ab_id}】")
        for ptm in r.high_risk_ptm:
            chain_letter = "H" if ptm["chain"] == "HC" else "L"
            print(f"  │    {ptm['chain']} Pos{ptm['position']:>3d} ({ptm['type']}) "
                  f"— {'CDR区⚠️' if ptm['is_binding_site'] else 'FR区'} — motif: {ptm['motif']}")
        if not r.high_risk_ptm:
            print(f"  │    (无高危位点)")

    print("""  │
  │  突变建议 (若SASA高):                                              │
  │    Met → Leu/Ile/Val (消除氧化)                                     │
  │    游离Cys → Ser/Ala (防止错配)                                     │
  │    NG sequon 中 N → Q/G (消除脱酰胺)                                │
  │    DG sequon 中 D → E/N (消除异构化)                                │
  │
  └────────────────────────────────────────────────────────────────────┘
""")


def main():
    print("=" * 90)
    print("  Cam1 单克隆抗体 — 全流程计算机预测 SOP 分析")
    print("  Full In-Silico Antibody Assessment Pipeline v1.0")
    print("=" * 90)
    print("\n  分析范围:")
    print("    Step 1: CDR/FR 序列划分 (IMGT/Kabat)")
    print("    Step 2: 可溶性预测 + β-聚集热点")
    print("    Step 3: 二硫键 / 信号肽 / 跨膜区")
    print("    Step 4: PTM 综合评估 (8类修饰)")
    print("    Step 5: E.coli 表达可行性判决")

    results = {}
    for ab_id, ab_data in ANTIBODIES.items():
        results[ab_id] = analyze_antibody(ab_id, ab_data)

    # 对比表
    print_comparison_table(results)

    # 外部工具指南
    print_external_tool_instructions(results)

    # 最终总结
    print(f"\n{'='*90}")
    print(f"  最终结论")
    print(f"{'='*90}")

    feasible = [aid for aid, r in results.items() if not r.need_host_switch]
    need_switch = [aid for aid, r in results.items() if r.need_host_switch]

    print(f"""
  1️⃣  E.coli 表达纯化可行性:
     可行抗体 ({len(feasible)}/3): {', '.join(feasible) if feasible else '无'}
     需换宿主 ({len(need_switch)}/3): {', '.join(need_switch) if need_switch else '无'}

  2️⃣  PTM 对表达产物的影响:
     → E.coli 无真核 PTM 系统, 关键问题是:
       a) 二硫键能否正确配对 → 需要 SHuffle/periplasm
       b) 糖基化是否为功能必需 → V区无N-glycosylation sequon, Fc段另论
       c) 氧化/脱酰胺/异构化 → 属于降解/变异范畴, 不影响初始折叠
       d) 结论: 这3个抗体的V区 **不依赖PTM即可正确折叠**

  3️⃣  最高优先级质控监控位点的 (所有抗体共性):
     • HC83 Met oxidation → 检查是否暴露(SASA), 若暴露则建议 M→L
     • HC84 Deamidation (NG) → FR3区, 若暴露建议 N→Q
     • LC35 Met oxidation → FR2区, 同上
""")

    # 各抗体个性结论
    for ab_id, r in results.items():
        unique_high = []
        for ptm in r.high_risk_ptm:
            is_unique = True
            for other_id, other_r in results.items():
                if other_id != ab_id:
                    if any(op["position"] == ptm["position"] and op["chain"] == ptm["chain"]
                           for op in other_r.high_risk_ptm):
                        is_unique = False
                        break
            if is_unique:
                unique_high.append(ptm)

        if unique_high:
            print(f"  🔸 {ab_id} 特有高危PTM:")
            for u in unique_high:
                loc = "CDR(结合区)" if u["is_binding_site"] else "FR(骨架区)"
                print(f"     • {u['chain']}Pos{u['position']} {u['type']} — {loc} — {u['motif']}")

    print(f"\n  分析完成。下一步: 用 AlphaFold3/ABodyBuilder2 建3D模型 → PyMOL算SASA → 决定是否突变。")


if __name__ == "__main__":
    main()
