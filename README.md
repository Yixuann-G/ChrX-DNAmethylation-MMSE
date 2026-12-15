# X-Chromosome DNA Methylation and Cognitive Variation in Centenarians

## 1. Project overview

This study includes centenarians from the Dutch 100-plus Study.
It uses whole-blood PacBio DNA methylation data.
It examines the association between chrX CpG methylation and MMSE scores.

This repository contains three steps and seven Python scripts for sample preparation, quality control (QC), and association analysis. Functional annotation and sensitivity-analysis scripts are outside the scope of this repository.

## 2. Repository structure

| Directory | File | Purpose |
|---|---|---|
| Root directory | `README.md` | Project description and execution order |
| Root directory | `environment.yml` | Records the actual `xci_0` environment |
| Root directory | `.gitignore` | Excludes local data and output files |
| `step1/` | `make_centenarian_sample_list.py` | Build sample list |
| `step1/` | `make_chrX_methylation_matrix_centenarian.py` | Build methylation matrix |
| `step1/` | `make_chrX_coverage_matrix_centenarian.py` | Build coverage matrix |
| `step2/` | `Coverage_and_CpG_completeness_exploration.py` | Compare QC thresholds |
| `step2/` | `make_chrX_usable_matrix.py` | Apply QC and export the usable matrix |
| `step3/` | `run_primary_association.py` | Run primary analysis |
| `step3/` | `sex_stratified_chrX.py` | Run female-only and male-only analyses |

`Input/` and `Output/` are local directories used during execution.

### Data access and confidentiality

The repository is intended to contain analysis code, documentation, and software environment settings only.

The original participant-level datasets are not distributed with the code. Access to these data requires authorization from the data custodians.

Do not commit actual participant identifiers (GWAS, PacBio, or 100-plus Study IDs), participant-level phenotype data, genetic data, or epigenetic data. The column names and input schemas below describe the required file formats; they do not contain participant-level values.

Keep the workflow directory, input data, generated outputs, and local configurations outside the source repository. Do not share participant-level logs or generated results without authorization. The scripts report progress and aggregate counts without intentionally printing real participant identifiers. Unexpected errors from local file operations can still contain private paths or values; keep all logs private.

The repository uses `.gitignore` to exclude common data, output, local configuration, and log files. This is an additional safeguard, not a guarantee of confidentiality. Before each commit, check the exact files being staged. Do not stage private files, even if they are not covered by an ignore rule.

The directory names `step1/`, `step2/`, and `step3/` refer to the source code in this repository. The directory names `Step_1/`, `Step_2/`, and `Step_3/` refer to the local workflow input and output directories.

## 3. Software environment

Use the `xci_0` Conda environment.

Main dependencies:

| Dependency | Purpose |
|---|---|
| Python | Run scripts |
| pandas | Read, join, and export tables |
| NumPy | Perform matrix operations |
| SciPy | Perform regression and statistical tests |
| Matplotlib | Generate QC plots |

The dependency versions are recorded in `environment.yml`.

### 3.1 Environment setup

Run these commands from the source repository root in a Bash shell on Linux:

```bash
# Create the environment only if xci_0 does not exist.
conda env create -f environment.yml
conda activate xci_0
```

If `xci_0` already exists, skip the creation command and activate it directly.

### 3.2 Local runtime configuration

All seven scripts read `WORKFLOW_ROOT` from the process environment. The sample-selection script also reads `MMSE_FILE` and `BED_ROOT`. Both QC scripts read the same `EXCLUDED_SAMPLE_ID` at runtime.

| Environment variable | Used by | Required value |
|---|---|---|
| `WORKFLOW_ROOT` | All seven scripts | Local workflow directory for input and output files |
| `MMSE_FILE` | `make_centenarian_sample_list.py` | Local path to the MMSE CSV |
| `BED_ROOT` | `make_centenarian_sample_list.py` | Local directory containing per-sample BED subdirectories |
| `EXCLUDED_SAMPLE_ID` | Both Step 2 scripts | Authentic ID of the predefined low-coverage sample, supplied privately at runtime |

Set the path variables as follows. Replace only the placeholders with authorized local paths. Do not edit the source scripts to add confidential paths or IDs.

```bash
export WORKFLOW_ROOT="/path/to/local/workflow"
export MMSE_FILE="/path/to/local/phenotypes/100plus_mmse.csv"
export BED_ROOT="/path/to/local/methylation"

mkdir -p "$WORKFLOW_ROOT/Step_1/Input" "$WORKFLOW_ROOT/Step_1/Output"
mkdir -p "$WORKFLOW_ROOT/Step_2/Output"
mkdir -p "$WORKFLOW_ROOT/Step_3/Input" "$WORKFLOW_ROOT/Step_3/Output"
```

Use a `WORKFLOW_ROOT` outside the source repository. Place the authorized input files in the local locations described in Section 4. Supply `EXCLUDED_SAMPLE_ID` only when running Step 2, using the instructions in Section 6.3.

During execution, all seven Python commands are run from the source repository root. The lowercase source directories (`step1/`, `step2/`, `step3/`) are distinct from the uppercase local workflow directories.

## 4. Input data

### 4.1 Raw inputs

| Input | Required Columns / Content |
|---|---|
| `Step_1/Input/pb_samples_phenotypes_20240425.txt` | TSV; `pacbio_id`, `ID_GWAS`, `ID_100plus`, `PHENOTYPE`, `SEX` |
| File specified by `MMSE_FILE` | `studysubjectid`, `harmonized_contact_nr`, `mmse_score_imputed` |
| Per-sample BED files under `BED_ROOT` | Columns 1, 2, 4, and 6: chromosome, start, methylation, coverage |
| `Step_3/Input/final_model_samples_correct_age_cellprops.tsv` | `pacbio_id`, `SEX`, `mmse_score_imputed`, `PC1`–`PC10`, education, age, and six blood cell proportions |

All `Step_1/` and `Step_3/` input locations in the table are relative to `WORKFLOW_ROOT`.

The sample-selection script constructs BED paths using the following structure, where `{pacbio_id}` is a placeholder for an authorized local identifier:

```text
BED_ROOT/{pacbio_id}/{pacbio_id}.cpg.combined.bed
```

Actual participant identifiers and measurements are handled only in authorized local inputs, runtime configuration, and outputs. They must not be included in the published source files.

### 4.2 ID Mapping and Format Requirements

1. Use `pacbio_id` to align samples with matrices.
2. Join MMSE data using `ID_100plus ↔ studysubjectid`.
3. Standardize `SEX` values as `F` and `M`.
4. Ensure that `pacbio_id` is unique in each sample table.
5. Ensure that chrX `start` positions are unique within each sample. The methylation script averages duplicate starts, but the coverage script rejects duplicate chrX starts.
6. Ensure that `studysubjectid` is unique among MMSE records with contact 0.

### 4.3 Step_3 covariates

| Model Variable | Input Column / Rule |
|---|---|
| MMSE | `mmse_score_imputed` |
| Education | Prefer `education`; use `verhage_education_level_numeric` if the `education` column is absent |
| Age | Prefer `age`; use `age_entrance_interview` if the `age` column is absent |
| Cell proportions | `CD8T`, `CD4T`, `NK`, `Bcell`, `Mono`, `Neu` |
| B-cell alias | Use `Bcel` if the `Bcell` column is absent |

If the input contains an `age` column, its values must be derived from `age_entrance_interview`.

The seven scripts do not build the Step_3 covariate table.

This file must be prepared in advance.

### 4.4 Matrix Format

Both raw matrices use the **sample × CpG** format.

The first three columns are:

```text
pacbio_id    ID_GWAS    ID_100plus
```

The remaining columns follow the format:

```text
chrX:{start}
```

CpG coordinates are taken directly from the BED `start` column.

The scripts do not apply a `+1` coordinate conversion.

**Methylation units must be consistent.**

Step_1 reads column 4 of the BED files without conversion.

Step_3 divides the methylation values by 100.

Therefore, the input must contain methylation percentages on a scale of 0–100.

## 5. Step_1 — Sample Selection and Matrix Construction

Run the scripts in the following order.

All outputs in this section are saved in `Step_1/Output/`.

### 5.1 `make_centenarian_sample_list.py`

**Purpose:** Build the centenarian sample list.

**Input:** Phenotype TSV, MMSE CSV, and BED file paths.

Processing steps:

1. Retain samples with `PHENOTYPE == "Centenarian"`.
2. Exclude samples whose `pacbio_id` contains `brain`.
3. Exclude samples with missing BED files.
4. Join MMSE records with `harmonized_contact_nr == "0"`.
5. Export the sample list.

**Output:** `centenarian_sample_list.tsv`.

Output columns:

```text
pacbio_id
ID_GWAS
ID_100plus
SEX
mmse_score_imputed
bed_path
```

This step retains samples with missing MMSE values.

### 5.2 `make_chrX_methylation_matrix_centenarian.py`

**Purpose:** Build the raw chrX methylation matrix.

**Input:** Sample list and the BED files specified by `bed_path`.

Processing steps:

1. Collect the union of chrX CpG sites across all samples.
2. Sort CpG sites by genomic coordinate.
3. Build the matrix using column 4 of the BED files.
4. Average methylation values for duplicate starts within a sample, if present.
5. Retain unobserved values as NaN.
6. Export the methylation matrix.

**Output:** `chrX_methylation_matrix.tsv`.

### 5.3 `make_chrX_coverage_matrix_centenarian.py`

**Purpose:** Build a coverage matrix aligned with the methylation matrix.

**Input:** Sample list, methylation matrix, and BED files.

Processing steps:

1. Preserve the sample and CpG order of the methylation matrix.
2. Build the coverage matrix using column 6 of the BED files.
3. Validate that coverage values are non-negative, finite integers.
4. Export the coverage matrix.

**Output:** `chrX_coverage_matrix.tsv`.

The rows and columns of the two matrices correspond exactly.

### 5.4 Execution Order

```bash
python step1/make_centenarian_sample_list.py
python step1/make_chrX_methylation_matrix_centenarian.py
python step1/make_chrX_coverage_matrix_centenarian.py
```

## 6. Step_2 — Coverage Quality Control

Both scripts first exclude the predefined low-coverage sample.

Both QC scripts read the excluded sample ID from `EXCLUDED_SAMPLE_ID`. Each requires exactly one matching sample. Use the same ID for both scripts. Do not include an actual participant ID in the source code, README, configuration committed to Git, or shell history.

All outputs in this section are saved in `Step_2/Output/`.

### 6.1 `Coverage_and_CpG_completeness_exploration.py`

**Purpose:** Compare coverage and completeness thresholds.

**Input:** Coverage matrix and sample list.

Processing steps:

1. Exclude the predefined low-coverage sample.
2. Verify that 247 samples remain.
3. Compare two sets of coverage thresholds.
4. Compare completeness thresholds of 50%, 80%, and 90%.
5. Export QC plots and summary statistics.

Coverage settings:

| Mode | Female | Male |
|---|---|---|
| Same absolute threshold | 5, 10, 15, 20× | 5, 10, 15, 20× |
| Sex-adjusted threshold | 5, 10, 15, 20× | 2.5, 5, 7.5, 10× |

Completeness is calculated as the number of samples meeting the coverage threshold divided by the total of 247 samples.

NaN coverage values are treated as failing the threshold.

**Output:**

| File | Content |
|---|---|
| `QC_coverage_thresholds_247samples.png` | Number of CpGs meeting the coverage threshold per sample |
| `QC_completeness_thresholds_247samples.png` | Number of retained CpGs for each threshold combination |
| `QC_threshold_summary_247samples.tsv` | Summary statistics for 24 threshold combinations |

### 6.2 `make_chrX_usable_matrix.py`

**Purpose:** Apply the final QC criteria and export the matrix for association analysis.

**Input:** Methylation matrix, coverage matrix, and sample list.

Processing steps:

1. Exclude the predefined low-coverage sample.
2. Apply coverage thresholds of Female ≥10× and Male ≥5×.
3. Retain CpGs with coverage completeness ≥80%.
4. Mask methylation values as NaN where coverage is below the required threshold.
5. Mask methylation values as NaN where coverage is NaN.
6. Preserve existing NaN methylation values.
7. Export the final NaN matrix before any imputation.
8. Generate and export an additional column-mean-imputed matrix.

**Outputs:**

| File | Content |
|---|---|
| `chrX_usable_matrix_10X_80pct_NaN.tsv` | QC-filtered methylation matrix with missing values retained; used by both Step 3 association scripts |
| `chrX_usable_matrix_10X_80pct_imputed.tsv` | Additional matrix with column-mean imputation; **not used in the association analyses reported here** |

Both matrices contain participant-level information and must remain in private local storage.

With 247 samples, at least 198 samples must meet the coverage threshold.

Completeness is calculated based on coverage.

It is not equivalent to the proportion of non-missing methylation values.

### 6.3 Execution Order

In the same Bash session, privately enter the authorized excluded sample ID. The input is not echoed or placed directly in the command history.

```bash
read -rs -p "Excluded sample ID: " EXCLUDED_SAMPLE_ID
printf '\n'
export EXCLUDED_SAMPLE_ID

python step2/Coverage_and_CpG_completeness_exploration.py &&
python step2/make_chrX_usable_matrix.py

unset EXCLUDED_SAMPLE_ID
```

If either QC script fails, resolve the error locally before starting Step 3. Do not include the actual ID in command examples or share the runtime environment.

## 7. Step_3 — Association analysis

Both scripts directly read:

```text
Step_2/Output/chrX_usable_matrix_10X_80pct_NaN.tsv
Step_3/Input/final_model_samples_correct_age_cellprops.tsv
```

Common processing steps:

1. Align the two inputs using `pacbio_id`.
2. Exclude samples with missing MMSE values or covariates.
3. Divide methylation percentages by 100.
4. Use CpG-specific complete cases for each CpG.
5. Use residualization to fit the covariate-adjusted linear regression model for each CpG.
6. Compute the standard error and two-sided t-test P-value using residual degrees of freedom from the full model.
7. Export the full association results and candidate results.

Neither association script uses imputed methylation values. Both read the NaN matrix, not the additional imputed matrix generated by Step 2.

All outputs in this section are saved in `Step_3/Output/`.

### 7.1 `run_primary_association.py`

Fit the primary model using female and male participants together:

```text
MMSE ~ CpG methylation + sex + age + education
       + PC1–PC10
       + CD8T + CD4T + NK + Bcell + Mono + Neu
```

The model includes an intercept.

Sex is encoded as Female = 0 and Male = 1.

The code requires 235 samples with complete MMSE and covariate data.

**Output:**

| File | Content |
|---|---|
| `primary_all_CpGs.tsv` | All successfully estimated CpGs |
| `Table_1_primary_suggestive_CpGs.tsv` | Candidate CpGs with `P < 1e-5`, sorted by P-value |

### 7.2 `sex_stratified_chrX.py`

Fit separate models for female and male participants:

```text
MMSE ~ CpG methylation + age + education
       + PC1–PC10
       + CD8T + CD4T + NK + Bcell + Mono + Neu
```

The model includes an intercept but excludes sex.

The code requires the input to contain 1,159,396 CpG columns.

**Output:**

| File | Content |
|---|---|
| `female_all_CpGs.tsv` | All CpGs in the female analysis |
| `male_all_CpGs.tsv` | All CpGs in the male analysis |
| `Table_female_suggestive_CpGs.tsv` | Female candidate CpGs with `P < 1e-5` |
| `Table_male_suggestive_CpGs.tsv` | Male candidate CpGs with `P < 1e-5` |

The full stratified result tables retain CpGs for which model estimates could not be obtained.

The statistical values for these CpGs are recorded as NaN.

The full primary result table excludes CpGs for which model estimates could not be obtained.

### 7.3 Result columns

| Column | Description |
|---|---|
| `CpG position` | CpG identifier |
| `beta` | Methylation regression coefficient adjusted for covariates; uses the 0–1 fraction scale |
| `SE` | Standard error of beta |
| `P-value` | Unadjusted P-value from a two-sided t-test |
| `N` | Actual number of complete-case samples for the CpG |

N varies across CpGs and is not equal to a fixed cohort size.

The primary script validates the cohort size of 235. The stratified script validates the 1,159,396 CpG columns in the input matrix. These are aggregate validation values, not participant-level data. A retained input CpG does not necessarily yield a valid regression estimate.

### 7.4 Execution Order

```bash
python step3/run_primary_association.py
python step3/sex_stratified_chrX.py
```

## 8. Analysis Settings

| Item | Final Analysis Setting |
|---|---|
| Sample QC | Exclude the predefined low-coverage sample |
| Coverage | Female ≥10×; Male ≥5× |
| Completeness | ≥80%; denominator of 247 samples |
| Methylation missing values | Use the NaN matrix for association analysis; the separate imputed matrix is not used |
| Association | Use CpG-specific complete cases |
| Age | `age_entrance_interview` |
| Primary covariates | Sex, age, education, PC1–PC10, and six blood cell proportions |
| Stratified covariates | Same as the primary model, excluding sex |
| Candidate threshold | Unadjusted `P < 1 × 10⁻⁵` |
| Execution method | Load all CpGs at once and fit each CpG separately; no chunking |

The regression skips CpGs with insufficient samples or for which model estimates cannot be obtained.

This is not equivalent to predefined variance filtering.
