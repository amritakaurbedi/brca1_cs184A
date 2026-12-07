# Can splicing predictions help detect BRCA1 variants that protein models miss?

**CS 184A final project — Amrita Kaur Bedi**

ESM-1b scores amino-acid substitutions, while SpliceAI predicts splicing disruption from DNA sequences. This project asks whether SpliceAI recovers loss-of-function BRCA1 variants that a protein language model cannot see, using 1,917 missense variants measured by saturation genome editing (Findlay et al. 2018).

**Headline result.** At a pre-specified target 5% false-positive rate (observed 5.35–5.83% across models), no combination of the two predictors showed a statistically detectable improvement over ESM-1b alone (recall 0.590 vs 0.580 for the best combination; every paired exon-clustered bootstrap interval includes zero). Among the RNA-depleted subset of loss-of-function variants, SpliceAI reaches 0.64 recall against ESM-1b's 0.25 (+0.39, CI +0.11 to +0.53). SpliceAI's precision across the full dataset is 0.40 at the target FPR, which limits what it adds to overall recall.
## Running it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
jupyter notebook project.ipynb        # Kernel -> Change Kernel -> this venv
```

project.ipynb computes the primary model evaluation and case studies, and loads the previously generated bootstrap results, sensitivity analyses, and figures. project.html contains the executed notebook.

To regenerate everything from the raw inputs instead:

```bash
python src/prepare_findlay.py     # needs the chr17 FASTA, see data/README.md
python src/match_esm.py
python src/build_dataset.py
python src/evaluate.py
python src/case_studies.py
python src/robustness.py          # ~90 s, bootstrap resampling
python src/figures.py
pytest tests/                     # 9 tests
```

`src/run_spliceai.py` is **not** part of this chain. SpliceAI 1.3.1 needs its own Python 3.11 environment and takes ~25 minutes; its output is committed as `data/interim/spliceai.csv`. See `data/README.md`.

## What each file is

### Top level

| File | What it is |
|---|---|
| `project.ipynb` | The analysis narrative: 9 sections and a conclusion. Run this. |
| `project.html` | Pre-executed copy of the notebook, no environment needed. |
| `requirements.txt` | Minimum package versions for the main environment (Python 3.12). |
| `README.md` | This file. |
| `data/README.md` | Every data source, its URL, and the four software compatibility requirements for the SpliceAI environment. |

### `src/` — the pipeline, in dependency order

| File | What it does |
|---|---|
| `config.py` | Every path and constant. All other modules import from here. |
| `prepare_findlay.py` | Reads the Findlay supplement, keeps missense SNVs, parses the exon out of the `experiment` column, validates the reference base at every position against the chr17 FASTA. |
| `run_spliceai.py` | Writes a VCF, runs SpliceAI, parses the delta scores back out. Separate environment; output committed. |
| `match_esm.py` | Joins ESM-1b scores on the substitution string. Two DNA variants sharing a substitution get the same score, which is the premise of section 4. |
| `build_dataset.py` | Joins everything, defines the binary label (`FUNC`=0, `LOF`=1, `INT` dropped), merges the Starita cDNA assay. |
| `evaluate.py` | Leave-one-exon-out cross-validation of five predictors, with a residue-level leakage guard and thresholds calibrated on training folds only. |
| `case_studies.py` | The two mechanism case studies: substitutions reached by more than one DNA change, and the cross-assay comparison against Starita. |
| `robustness.py` | Exon-clustered bootstrap, false-positive-budget sweep, RNA-cutoff sensitivity. |
| `figures.py` | All six figures. Colorblind-validated palette. |

### `tests/`

`test_evaluate.py` — 9 tests covering the two things in `evaluate.py` that fail silently when wrong: threshold calibration hitting its target false-positive rate, and the leakage guard actually holding out both the test exon and every residue it shares with the training folds.

### `data/`

The chr17 reference FASTA is **not** included (79 MB). `data/README.md` has the download command and the citation for every source.

| File | What it is |
|---|---|
| `README.md` | Source, URL and download date for each input; the four version constraints for the SpliceAI environment. |
| `raw/findlay_2018.xlsx` | Findlay et al. 2018 Supplementary Table 1, as downloaded. 2,086 missense SNVs with function scores and RNA replicates. |
| `raw/esm1b_brca1.csv` | Precomputed ESM-1b LLR scores for BRCA1 isoform P38398. |
| `raw/starita_2018_tableS7.tsv` | Starita et al. 2018 Table S7: cDNA-expressed HDR assay, `countDepleted` 0–4. |
| `interim/variants.vcf` | The 1,917 variants as a minimal VCF, SpliceAI's input. |
| `interim/variants.spliceai.vcf` | SpliceAI's raw annotated output. |
| `interim/spliceai.csv` | The four delta scores parsed out of that VCF, one row per variant. |
| `interim/esm_matched.csv` | Findlay rows with ESM-1b scores joined on the substitution string. |
| `processed/findlay.csv` | Cleaned Findlay table: missense only, exon parsed, reference base validated. |
| `processed/analysis_table.csv` | **The one table the notebook reads.** 1,917 variants, both predictions, label, RNA flags, Starita overlap. |

### `results/tables/`

| File | What it is |
|---|---|
| `loeo_predictions.csv` | 9,585 rows, one per (model, held-out variant): fold threshold, probability, prediction. Everything else derives from this. |
| `model_summary.csv` | Pooled confusion counts and recall/observed FPR/precision per model at the target 5% FPR. |
| `per_exon_summary.csv` | The same, broken out by held-out exon — shows the 0.05 to 0.89 spread. |
| `recall_by_rna.csv` | Recall among LOF variants, split by RNA depletion. |
| `model_cis.csv` | Bootstrap confidence intervals on recall, overall and within the RNA-depleted subgroup. |
| `paired_diffs.csv` | Each model minus ESM-1b with intervals, overall and RNA-depleted. The headline result. |
| `paired_diffs_by_budget.csv` | The same paired differences recomputed at each of the seven FPR budgets. |
| `fpr_sweep.csv` | Recall, observed FPR and precision for all five models at seven targets from 1% to 30%. |
| `rna_cutoff_sensitivity.csv` | SpliceAI-vs-ESM-1b difference at RNA cutoffs −0.5, −1.0, −1.5 and −2.0. |
| `conflicting_substitutions.csv` | The 11 DNA variants across 5 substitutions where ESM-1b is uninformative by construction. |
| `cross_assay_lof.csv` | The 30 LOF variants overlapping Starita, with the cDNA-functional flag. |
| `recovered_by_combined.csv` | The 13 LOF variants the combined model catches that ESM-1b alone misses. |

### `results/figures/`

| File | What it shows |
|---|---|
| `fig1_score_scatter.png` | The two scores against each other, by label. Spearman −0.05; only 6% of flagged LOF caught by both. |
| `fig2_paired_differences.png` | Paired differences vs ESM-1b with intervals, overall and RNA-depleted. |
| `fig3_recall_by_rna.png` | Recall by model within each RNA group — where the two models trade places. |
| `fig4_conflicting.png` | The 11 conflicting variants: ESM-1b constant within each pair, SpliceAI separating all of them. |
| `fig5_fpr_sweep.png` | Recall against false-positive budget for all five models. |
| `fig6_rna_cutoff.png` | The SpliceAI advantage as the RNA cutoff tightens. |

## Method notes

- **Leave-one-exon-out, not random k-fold.** Variants in an exon share splice sites and local sequence context. Random splits may introduce information leakage through shared sequence context. Bootstrap resampling is performed at the exon level to account for within-exon dependence. Having only 13 exon clusters limits the precision of the confidence intervals.
- **Residue-level leakage guard.** ESM-1b scores a residue, so any training variant sharing a residue position with the held-out exon is also dropped.
- **Thresholds calibrated on training folds only**, to a target 5% false-positive rate fixed before any model was fit. Observed rates on held-out exons differ slightly by model.
- **Intervals from 2,000 exon-clustered bootstrap resamples**, resampling exons rather than variants, with paired differences against ESM-1b.

Full citations for both datasets are in `data/README.md`.
