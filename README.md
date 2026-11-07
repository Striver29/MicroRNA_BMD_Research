# MicroRNA footprints in Becker and Duchenne muscle (GSE109178)

This repository holds every script, input and result behind our analysis of microRNA target
footprints in 6 control, 11 Becker (BMD) and 17 Duchenne (DMD) vastus lateralis biopsies
(GEO **GSE109178**, Affymetrix HG-U133 Plus 2.0). The recorded results are already in
`results/`. This README explains how to regenerate them yourself and confirm you get the same
numbers.

- What the analysis found, step by step: `docs/FULL_RESEARCH_DOCUMENT.md`
- What goes in the paper, with every number: `docs/WRITEUP_PLAN.md`
- Where each number comes from: `docs/results_log.md` and `docs/methods_log.md`

---

## Where the inputs come from

You do not need to download or prepare any input by hand.

| Input | How you get it |
|---|---|
| Input tables in `inputs/auto/`: microRNA families, predicted targets, 3'UTR lengths, fibrosis gene sets, fibroblast markers, sample sheet | Included in the repository; `git clone` gives you them (about 14 MB) |
| `data/processed/gene_matrix.rds`, the gene-by-sample expression matrix | Included in the repository (5 MB) |
| The raw microarray files (34 CEL files from GSE109178, 217 MB) | Downloaded automatically from GEO by step 1 of the pipeline. Needs an internet connection, no account |
| TargetScan 8.0, miRNA Tissue Atlas 2025 and MSigDB source files | Only needed if you want to rebuild the input tables yourself; see the optional section near the end |

**Leave the `inputs/` folder itself empty.** Every script reads `inputs/<file>` if it exists and
falls back to `inputs/auto/<file>` otherwise, so a file you place directly in `inputs/` replaces
ours and changes the results.

---

## Reproducing our results

Run every command from the top folder of the repository.

### Step 1. Get the code

```bash
git clone https://github.com/Striver29/MicroRNA_BMD_Research.git
cd MicroRNA_BMD_Research
```

### Step 2. Install R and the packages

Our results were produced with **R 4.6.2 and Bioconductor 3.23** and these package versions
(the full list is in `results/sessionInfo.txt`):

| Package | Version | | Package | Version |
|---|---|---|---|---|
| limma | 3.68.5 | | data.table | 1.18.6.1 |
| fgsea | 1.38.0 | | ggplot2 | 4.0.3 |
| oligo | 1.76.0 | | msigdbr | 26.1.1 |
| BiocParallel | 1.46.0 | | GEOquery | 2.80.1 |
| AnnotationDbi | 1.74.0 | | pd.hg.u133.plus.2 | 3.12.0 |
| affxparser | 1.84.0 | | hgu133plus2.db | 3.13.0 |

**On Ubuntu 24.04** (fastest: ready-built packages, nothing to compile):

```bash
sudo apt-get update && sudo apt-get install -y --no-install-recommends ca-certificates curl
curl -fsSL https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc \
  | sudo tee /etc/apt/trusted.gpg.d/cran_ubuntu_key.asc > /dev/null
echo "deb [arch=amd64] https://cloud.r-project.org/bin/linux/ubuntu noble-cran40/" \
  | sudo tee /etc/apt/sources.list.d/cran_r.list
curl -fsSL https://eddelbuettel.github.io/r2u/assets/dirk_eddelbuettel_key.asc \
  | sudo tee /etc/apt/trusted.gpg.d/cranapt_key.asc > /dev/null
echo "deb [arch=amd64] https://r2u.stat.illinois.edu/ubuntu noble main" \
  | sudo tee /etc/apt/sources.list.d/cranapt.list
printf 'Package: *\nPin: release o=CRAN-Apt Project\nPin: release l=CRAN-Apt Packages\nPin-Priority: 700\n' \
  | sudo tee /etc/apt/preferences.d/99cranapt
sudo apt-get update
sudo apt-get install -y --no-install-recommends r-base-core \
  r-cran-data.table r-cran-ggplot2 r-cran-biocmanager r-cran-msigdbr r-cran-r.utils r-cran-scales \
  r-bioc-limma r-bioc-fgsea r-bioc-oligo r-bioc-oligoclasses r-bioc-preprocesscore \
  r-bioc-biocparallel r-bioc-annotationdbi r-bioc-affxparser r-bioc-geoquery
sudo Rscript -e 'BiocManager::install(c("pd.hg.u133.plus.2", "hgu133plus2.db"), update = FALSE, ask = FALSE)'
```

**On macOS or any other system:** install R 4.6.2 (from CRAN, or `brew install r`), then run
`Rscript scripts/00_setup.R`. It installs every missing package through Bioconductor.

Either way, compare the versions R reports with the table above. Newer versions may give
slightly different numbers.

You also need **Python 3 with pandas and numpy** for the final check: `pip install pandas numpy`.

### Step 3. Set the locale

```bash
export LC_ALL=C.UTF-8
```

Step 3 of the pipeline sorts gene names, and the sort order depends on this setting. Our run
used `C.UTF-8`. Without it the gene matrix comes out in a different row order. The results are
the same either way, but the file will not match ours exactly.

### Step 4. Run the pipeline, in this order, with these settings

```bash
Rscript scripts/00_setup.R               # checks packages, records versions
Rscript scripts/01_download_labels.R     # downloads GSE109178 from GEO (34 CEL files, ~217 MB)
Rscript scripts/02_rma_qc.R              # normalisation + quality control
Rscript scripts/03_annotate_collapse.R   # probes -> genes
Rscript scripts/04_limma.R               # differential expression
Rscript scripts/05_mirna_inputs.R        # microRNA families and their targets
Rscript scripts/06_smoke_test.R          # miR-29 positive control
Rscript scripts/07_fgsea_all.R           # all families, three comparisons

N_SHUFFLE=500 NPERM_NULL=10000 N_CORE=4 Rscript scripts/08_shuffle_baseline.R   # patient-label shuffles
N_SHUFFLE=500 NPERM_NULL=10000 N_CORE=4 Rscript scripts/09_bmd_vs_dmd.R         # BMD vs DMD shuffles
Rscript scripts/09b_classify.R                                                  # family classification
N_CORE=4 Rscript scripts/09b_mir29_null_figure.R                                # miR-29 shuffle figure

Rscript scripts/10a_ecm_removed.R                                     # scar genes removed
N_REP=100 NPERM=10000 N_CORE=4 Rscript scripts/10b_detection_limit.R  # detection-limit simulation
Rscript scripts/10b2_calibrated_catch.R                               # calibrated detection curve
N_CORE=4 Rscript scripts/11_utr_matched.R     # 3'UTR-length-matched null
Rscript scripts/12_fibroblast_cov.R           # fibroblast adjustment
N_CORE=4 Rscript scripts/13_leave_one_out.R   # leave-one-out
N_CORE=4 Rscript scripts/14_subsample_dmd.R   # DMD subsampled to 11
```

**The settings in front of steps 8, 9 and 10b are required.** Without them the scripts use
their own defaults (for example 1,000 shuffles instead of 500), which are *not* the settings
behind our results. `N_CORE` is only the number of processor cores to use; set it to your
machine's core count. It does not change any result.

**Approximate run times on a 4-core computer:**

| Steps | Time |
|---|---|
| 0–7, 10a, 10b2, 11, 12 | under 3 minutes each |
| 13 | about 10 minutes |
| 09b miR-29 figure | about 10 minutes |
| 14 | about 30 minutes |
| 9 | 3–5 hours |
| 8 | 3.5–10 hours |
| 10b | 5–9 hours (76 minutes on 16 cores) |

Do not run two of the long steps (8, 9, 10b) at the same time on a small machine. Step 15
(pig comparison) was dropped and has no script to run.

**Short on time?** `data/processed/gene_matrix.rds` is included in the repository, so you can
skip steps 1–3 (and the download) and start at step 4.

### Step 5. Check you got our results

Running the scripts overwrites the files in `results/` with your new versions. Git still holds
ours, so you can compare:

```bash
python3 scripts/check_writeup_numbers.py
```

This re-reads the result tables and checks the 95 numbers the paper reports. If your run
reproduced ours, the last line reads:

```
TOTAL 95 | PASS 95 | FAIL 0
```

To see which files changed, and by how much:

```bash
git status --short results/
git diff --stat results/tables/
```

Expect most `.rds` and `.png` files to show as changed every time, and numbers in the tables to
differ in their last few decimal places on a different computer (around the 10th decimal place
or beyond). Neither affects any reported number.

To put our recorded results back:

```bash
git checkout -- results/ data/processed/ inputs/auto/
```

---

## Optional: rebuild the input tables from their sources

The microRNA, target, 3'UTR, fibrosis and fibroblast tables in `inputs/auto/` are included in
the repository, and the steps above use them as they are. To rebuild them from the original
downloads (TargetScan 8.0, the miRNA Tissue Atlas 2025 and MSigDB 2026.1.Hs):

```bash
mkdir -p data/raw/targetscan80 data/raw/mirna_atlas

# TargetScan 8.0 (the UTR file is 795 MB zipped, 7.3 GB unzipped)
cd data/raw/targetscan80
for f in miR_Family_Info.txt Predicted_Targets_Info.default_predictions.txt UTR_Sequences.txt; do
  curl -LO "https://www.targetscan.org/vert_80/vert_80_data_download/$f.zip" && unzip -o "$f.zip"
done
awk -F'\t' 'NR==1 || $4=="9606"' UTR_Sequences.txt > UTR_Sequences_human9606.txt   # human rows only
cd ../../..

# miRNA Tissue Atlas 2025: the "miRNA avg std human" download
curl -L -o data/raw/mirna_atlas/all_human_miRNA_rpmm_harmonized_meta_data.parquet \
  "https://web.ccb.uni-saarland.de/mirnatissueatlas_2025/download_file/mirna_avg_std_human/"

pip install pandas pyarrow
python3 scripts/build_inputs_muscle.py   # expect: wrote 2656 miRNAs; >=10 RPMM: 353
Rscript scripts/build_inputs.R           # rewrites inputs/auto/; MSigDB downloads on first use
```

Then `git diff --stat inputs/auto/` should show no changes, apart from last-decimal
differences in `mirna_families.tsv`.

## Before adding any other GEO dataset

GEO sometimes holds the same physical arrays under two accession numbers. GSE38417, for
example, contains an array that is bit-for-bit identical to one in GSE109178, and its other
arrays carry the same lab identifiers. Merging the two would count the same patients twice.
Before merging any new CEL file, run step 1 of the pipeline (so `data/raw/CEL/` holds our
arrays), then:

```bash
Rscript scripts/check_duplicate_arrays.R path/to/new_array.CEL
```

A duplicate is reported as `*** DUPLICATE - DO NOT MERGE ***`. For GSM941830 from GSE38417 the
script reports `best match GSM2934813 ... r=1.000000 differing=0`.

---

## Repository layout

| Folder | Contents |
|---|---|
| `scripts/` | One script per analysis step (`00` to `14`), plus the input builders and checks |
| `inputs/auto/` | Input tables the scripts read (microRNA families, targets, 3'UTR lengths, gene sets) |
| `data/processed/` | `gene_matrix.rds`, the gene-by-sample expression matrix |
| `results/tables/`, `results/figures/`, `results/rds/` | Our recorded results |
| `docs/` | Write-up, methods and results logs, fact-checks |
