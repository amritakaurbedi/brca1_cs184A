# Data sources

All four inputs are committed except the reference genome, which is excluded by
`.gitignore` at 79 MB. Download it before running `src/prepare_findlay.py`.

| File | Source | URL | Downloaded |
|---|---|---|---|
| `raw/findlay_2018.xlsx` | Findlay et al. 2018, Nature, Supplementary Table 1 | https://www.nature.com/articles/s41586-018-0461-z | 2026-12-05 |
| `raw/esm1b_brca1.csv` | Precomputed ESM-1b scores, isoform **P38398** (canonical, 1863 aa) | https://huggingface.co/spaces/ntranoslab/esm_variants | 2026-12-05 |
| `raw/starita_2018_tableS7.tsv` | Starita et al. 2018, AJHG, Table S7 (`mmc3.zip`) | https://doi.org/10.1016/j.ajhg.2018.07.016 | 2026-12-05 |
| `raw/genome/` | GRCh37 chromosome 17 FASTA | Ensembl (see below) | 2026-12-05 |

## Reference genome (not committed)

```bash
mkdir -p data/raw/genome && cd data/raw/genome
curl -O https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.17.fa.gz
gunzip Homo_sapiens.GRCh37.dna.chromosome.17.fa.gz
```

Chromosome 17 only (22 MB gzipped), not the whole genome: every variant in this
study is on chr17. No `samtools` needed — `pyfaidx` builds the `.fai` index on
first use. The FASTA header must read `>17`, matching the integer `chromosome`
column in the Findlay table.

## Notes on each source

**Findlay.** Header is on row 3 (`header=2`); two banner rows sit above it.
Missing values are the literal string `NA`. There is **no exon column** — the
grouping variable is `experiment` (X2–X5, X15–X23), whose number is the exon.
2,086 missense SNVs: 1,476 FUNC, 441 LOF, 169 INT.

**ESM-1b.** Isoform choice matters. P38398 with no suffix is the 1,863-residue
canonical sequence matching transcript NM_007294.3; the suffixed isoforms have
different residue numbering and would silently misalign every score. Verified
against the Findlay reference residues at positions 70, 87, 1668, 1685 and 1713.

**Starita.** Not a continuous HDR score — the measurement is `countDepleted`,
an integer 0–4, where **high means loss of function**. Join on `variantID`
(e.g. `K70S`). Covers residues 2–192 only, so it overlaps the RING-domain exons
(2–5) and none of the BRCT exons: 110 of 1,917 variants.

## Assembly

Findlay coordinates are hg19/GRCh37. `prepare_findlay.py` asserts the reference
base at every position matches the FASTA and fails loudly if not — a mismatch
means the assembly is wrong, not the data.

## SpliceAI environment (separate, Python 3.11)

SpliceAI 1.3.1 predates Keras 3 and cannot run in the main environment.
`data/interim/spliceai.csv` is committed, so **this is only needed to regenerate
scores from scratch** (~25 minutes for 2,086 variants).

```bash
conda create -n spliceai python=3.11 -y
conda activate spliceai
pip install spliceai pyfaidx pysam "pandas<3" "setuptools<81"
pip install "tensorflow-macos==2.15.0"   # or tensorflow==2.15.0 on Linux
python src/run_spliceai.py
```

Four constraints, each one load-bearing: Python **3.11** (TensorFlow 2.15 has no
3.12 build), TensorFlow **2.15.0** exactly (2.15.1 is an empty 2 KB placeholder
and installs nothing), `pandas<3` (TF 2.15 pins numpy below 2.0), and
`setuptools<81` (SpliceAI imports `pkg_resources`, dropped in setuptools 84).