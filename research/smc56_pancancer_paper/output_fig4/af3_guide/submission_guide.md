# Figure 4 — AlphaFold3 Server Submission Guide

> Generated automatically by figure4_pipeline.py

> Date: 2026-06-06 19:16

---

## 1. AF3 Server Access

- **URL**: https://alphafoldserver.com

- **Account**: Google account required

- **Rate limit**: Check server for current limits

- **Job type**: Complex (heterodimer)


## 2. Submission Checklist

| # | Species | File | NSE5 (aa) | NSE6 (aa) | Notes |
|---|---------|------|-----------|-----------|-------|
| 1 | Saccharomyces_cerevisiae | `Sc_NSE5_NSE6.fasta` | 556 | 464 | **Reference** — compare vs PDB 7SDE |
| 2 | Candida_albicans | `Ca_NSE5_NSE6.fasta` | 686 | 527 |  |
| 3 | Candida_glabrata | `Cg_NSE5_NSE6.fasta` | 554 | 361 | NSE6 truncated (361 aa vs Sc 464 aa) |
| 4 | Candidozyma_auris | `Cau_NSE5_NSE6.fasta` | 647 | 530 |  |
| 5 | Aspergillus_fumigatus | `Af_NSE5_NSE6.fasta` | 556 | 689 | NSE6 uses UniParc ID |
| 6 | Cryptococcus_neoformans | `Cn_NSE5_NSE6.fasta` | 719 | 1421 | Large IDR in NSE6 (~aa 1-700); core from ~aa700 |

## 3. Job Naming Convention

```

Fig4_{SpeciesCode}_NSE56_AF3

# Examples:

Fig4_Sc_NSE56_AF3

Fig4_Ca_NSE56_AF3

Fig4_Cg_NSE56_AF3

Fig4_Cau_NSE56_AF3

Fig4_Af_NSE56_AF3

Fig4_Cn_NSE56_AF3

```


## 4. Expected Output Files

For each job, download ALL of the following:

| File | Format | Purpose |
|------|--------|---------|
| `predicted_structure.pdb` | PDB | 3D coordinates |
| `confidence_scores.json` | JSON | pLDDT per residue |
| `predicted_aligned_error.json` | JSON | PAE matrix |
| `summary_metrics.json` | JSON | pTM, ipTM, ranking |
| `prediction_log.txt` | TXT | Job metadata |

## 5. Directory Organization After Download

```

af3_results/

  Sc/

    Fig4_Sc_NSE56_AF3/

      predicted_structure.pdb

      confidence_scores.json

      predicted_aligned_error.json

      summary_metrics.json

  Ca/

    Fig4_Ca_NSE56_AF3/

      predicted_structure.pdb

      confidence_scores.json

      predicted_aligned_error.json

      summary_metrics.json

  Cg/

    Fig4_Cg_NSE56_AF3/

      predicted_structure.pdb

      confidence_scores.json

      predicted_aligned_error.json

      summary_metrics.json

  Cau/

    Fig4_Cau_NSE56_AF3/

      predicted_structure.pdb

      confidence_scores.json

      predicted_aligned_error.json

      summary_metrics.json

  Af/

    Fig4_Af_NSE56_AF3/

      predicted_structure.pdb

      confidence_scores.json

      predicted_aligned_error.json

      summary_metrics.json

  Cn/

    Fig4_Cn_NSE56_AF3/

      predicted_structure.pdb

      confidence_scores.json

      predicted_aligned_error.json

      summary_metrics.json

```


## 6. Quality Thresholds (Post-Submission Validation)

| Metric | Good | Acceptable | Poor |
|--------|------|------------|------|
| ipTM | >0.75 | 0.55-0.75 | <0.55 |
| pTM | >0.7 | 0.50-0.70 | <0.50 |
| mean pLDDT | >80 | 60-80 | <60 |
| pLDDT (per-residue) | >90 very high | 70-90 confident | <50 low confidence |

## 7. Special Considerations


### 7.1 Cryptococcus neoformans NSE6 (1421 aa)

- Contains a large intrinsically disordered region (IDR) at N-terminus (~aa 1-700)

- Core domain starts approximately at residue 700+

- AF3 may predict IDR as flexible/low-confidence — this is expected

- For structural comparison, focus on the core domain alignment


### 7.2 Candida glabrata NSE6 (361 aa)

- Significantly shorter than Sc NSE6 (464 aa), missing ~100 residues

- May represent a naturally truncated or divergent ortholog

- Structural comparison should use core domain only


### 7.3 Reference Structure: PDB 7SDE

- **PDB ID**: 7SDE

- **Resolution**: 3.2 A

- **Method**: cryo-EM

- **Chain A**: Nse5 (Q03718)

- **Chain B**: Nse6 (P40026)

- Use as ground truth for validating Sc AF3 prediction
