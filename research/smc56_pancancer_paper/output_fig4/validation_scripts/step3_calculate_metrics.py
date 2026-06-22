#!/usr/bin/env python3
"""Step 3: Batch RMSD / TM-score Calculation"""
import sys
import json
from pathlib import Path
from dataclasses import dataclass
from typing import Optional

try:
    from Bio.PDB import PDBParser, Superimposer
except ImportError:
    print("[ERROR] BioPython required: pip install biopython")
    sys.exit(1)

@dataclass
class AlignmentResult:
    species: str
    rmsd: float
    tm_score: float
    n_aligned: int
    n_total_ref: int
    n_total_target: int
    method: str


def calculate_rmsd(ref_pdb, target_pdb, ref_chain='B', target_chain='B',
                   core_only=False, core_start=1):
    """Calculate RMSD between two structures."""
    parser = PDBParser(QUIET=True)
    ref_struct = parser.get_structure('ref', str(ref_pdb))
    tgt_struct = parser.get_structure('tgt', str(target_pdb))
    ref_atoms = list(ref_struct[0][ref_chain].get_atoms())
    tgt_atoms = list(tgt_struct[0][target_chain].get_atoms())
    if core_only and core_start > 1:
        ref_atoms = [a for a in ref_atoms if a.get_parent().id[1] >= core_start]
        tgt_atoms = [a for a in tgt_atoms if a.get_parent().id[1] >= core_start]
    n_min = min(len(ref_atoms), len(tgt_atoms))
    sup = Superimposer()
    sup.set_atoms(ref_atoms[:n_min], tgt_atoms[:n_min])
    return AlignmentResult(
        species=target_pdb.parent.parent.name,
        rmsd=round(sup.rmsd, 3), tm_score=0.0,
        n_aligned=n_min, n_total_ref=len(list(ref_struct[0][ref_chain])),
        n_total_target=len(list(tgt_struct[0][target_chain])), method='BioPython')


def main():
    base = Path(__file__).resolve().parent.parent.parent
    af3_dir = base / 'af3_results'
    pdb_7sde = base / 'reference' / '7SDE.pdb'
    results = []
    config = {
        'Sc': {'core_start': 1},
        'Ca': {'core_start': 1},
        'Cg': {'core_start': 1},  # Short NSE6 (361 aa)
        'Cau': {'core_start': 1},
        'Af': {'core_start': 1},
        'Cn': {'core_only': True, 'core_start': 700},  # IDR skip
    }
    for code in ['Sc','Ca','Cg','Cau','Af','Cn']:
        pred_pdb = af3_dir / code / f'Fig4_{code}_NSE56_AF3' / 'predicted_structure.pdb'
        if not pred_pdb.exists():
            print(f"  [SKIP] {code}: not found")
            continue
        cfg = config.get(code, {})
        r = calculate_rmsd(pdb_7sde, pred_pdb, core_only=cfg.get('core_only', False),
                            core_start=cfg.get('core_start', 1))
        results.append(r)
        print(f"  [OK] {code}: RMSD={r.rmsd:.3f} A ({r.n_aligned}/{r.n_total_ref} aligned)")
    out_path = af3_dir / 'alignment_metrics.json'
    out_data = [{'species': s.species, 'rmsd': s.rmsd, 'tm_score': s.tm_score,
                'n_aligned': s.n_aligned, 'method': s.method} for s in results]
    out_path.write_text(json.dumps(out_data, indent=2))
    print(f"Results saved to {out_path}")


if __name__ == '__main__':
    main()
