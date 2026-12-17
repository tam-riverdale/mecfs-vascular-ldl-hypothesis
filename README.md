# ME/CFS & PEM Neurovascular Hypothesis and Multi-Omics Alignment (v2.8)

This repository contains the **v2.8** scientific hypothesis paper, companion multi-omics alignment dossier, high-resolution figures, and reproducible secondary audit script for **Hoel et al. (2026)** (*Cell Reports Medicine*, DOI: `10.1016/j.xcrm.2026.102647`; PRIDE accession: `PAD000026`) and **Hoel et al. (2021)**.

## Repository Contents

- **Hypothesis Paper (v2.8):** Two-phase neurovascular and perivascular hypothesis linking exertional/orthostatic metabolic stress and electronegative LDL (`LDL(−)` / `agLDL(−)`) to Phase 1 neurovascular strain and Phase 2 delayed diapedesis-driven inflammation and PEM.
- **Empirical Data & Multi-Omics Alignment Dossier (v2.8):** Secondary audit and alignment against Bergen proteomics (`HC n = 29`, `ME-M1 n = 18`, `ME-M2 n = 16`, `ME-M3 n = 6`, plus `10` unassigned ME cases = `50` ME / `79` total samples) and paired metabolomics, reporting exact group sizes, `log₂FC`, linear fold-changes (`2^log₂FC`), and BH-FDR `q`-values across `7,326` aptamers.
- **`analyze_bergen_2026.py`:** Standalone Python script to reproduce clinical severity comparisons, anchor proteome summaries, subtype contrasts/OLS/ROC-AUC, clinical correlations, `sLOX-1` deconvolution, and compartment skew ratios.
- **`figures/`:** Full-resolution PNG charts (`figure1_ldl_subtype_split_v2_8.png` through `figure5_subtype_scorecard_heatmap_v2_8.png`).

> **Viewing Charts & PDFs on GitHub:** GitHub's embedded PDF preview does not support zooming into dense figures. Click **Download raw** on the PDF view to zoom in locally, or open the individual PNGs in [`figures/`](figures/) directly in GitHub's image viewer.

## Running `analyze_bergen_2026.py`

1. Download the open-access supplementary workbooks from Hoel et al. (2026) / PRIDE `PAD000026` (`mmc2.xlsx` or `mmc2 (1).xlsx` and `mmc4.xlsx`) into the repository directory.
2. Run:

```bash
python analyze_bergen_2026.py --mmc2 "mmc2 (1).xlsx" --mmc4 mmc4.xlsx
```

## Disclaimer

This repository presents a research hypothesis and secondary data-alignment audit for scientific discussion and reproducibility; it is not medical advice.
