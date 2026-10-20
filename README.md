<div align="center">

# m6APrediction

**A compact R interface for sequence-aware m6A site prediction**

[![Repository checks](https://github.com/Ci-yo/BIO215_P3_m6APrediction/actions/workflows/repository-check.yml/badge.svg)](https://github.com/Ci-yo/BIO215_P3_m6APrediction/actions/workflows/repository-check.yml)
![R package](https://img.shields.io/badge/R-package-276DC3?logo=r&logoColor=white)
![Model](https://img.shields.io/badge/model-Random%20Forest-2E8B57)
![License](https://img.shields.io/badge/license-MIT-555555)
![Course](https://img.shields.io/badge/BIO215-Practical%203-4C566A)

<img src="man/figures/AU.png" width="760" alt="ROC and precision-recall performance summary">

<sub>A small prediction API built around interpretable sequence and transcript-context features.</sub>

</div>

## Step-by-step guide

### 1. Install the package

Install [R](https://cran.r-project.org/) (R 4.4+ recommended), then run the
following in the **R console**, not a shell:

```r
install.packages(c("randomForest", "remotes"),
                 repos = "https://cloud.r-project.org")
remotes::install_github("Ci-yo/BIO215_P3_m6APrediction", upgrade = "never")
library(m6APrediction)
packageVersion("m6APrediction")
```

The package is called `m6APrediction`; the longer GitHub repository name is
not the name to pass to `library()`. Version 1.0.1 fixes single/batch threshold
consistency and rejects malformed rows.

### 2. Load the bundled model and example

```r
model_path <- system.file("extdata", "rf_fit.rds",
                          package = "m6APrediction", mustWork = TRUE)
example_path <- system.file("extdata", "m6A_input_example.csv",
                            package = "m6APrediction", mustWork = TRUE)
model <- readRDS(model_path)
sites <- read.csv(example_path, stringsAsFactors = FALSE)
head(sites)
```

No model training, genome download or working-directory change is needed for
these installed-package examples.

### 3. Predict the batch and save it

```r
predictions <- prediction_multiple(model, sites, threshold = 0.5)
head(predictions[c("DNA_5mer", "predicted_m6A_prob", "predicted_m6A_status")])
stopifnot(nrow(predictions) == nrow(sites),
          all(predictions$predicted_m6A_prob >= 0),
          all(predictions$predicted_m6A_prob <= 1))
write.csv(predictions, "m6a_predictions.csv", row.names = FALSE)
getwd()
```

The output keeps the input rows and adds a probability and `Positive`/`Negative`
status. `m6a_predictions.csv` is saved in the directory printed by `getwd()`.

### 4. Predict one row and check it against batch mode

```r
x <- sites[1, ]
single <- prediction_single(
  model, five_mer = x$DNA_5mer, threshold = 0.5,
  gc_content = x$gc_content, RNA_type = x$RNA_type,
  RNA_region = x$RNA_region, exon_length = x$exon_length,
  distance_to_junction = x$distance_to_junction,
  evolutionary_conservation = x$evolutionary_conservation
)
single
stopifnot(single$label ==
            as.integer(predictions$predicted_m6A_status[1] == "Positive"))
```

`single` contains `prob_1` and a binary `label`. Both interfaces now classify
using **unrounded probability > threshold**; equality is negative. Probabilities
are displayed to three decimals, so do not reconstruct labels from the rounded
display at a boundary.

### 5. Prepare your own input

Use the included CSV as the schema:

| Column | Required values |
|---|---|
| `DNA_5mer` | Exactly five A/T/C/G letters per row; no missing entries or ambiguous bases. |
| `RNA_type` | `mRNA`, `lincRNA`, `lncRNA`, `pseudogene`. |
| `RNA_region` | `CDS`, `intron`, `3'UTR`, `5'UTR`. |
| `gc_content`, `exon_length`, `distance_to_junction`, `evolutionary_conservation` | Finite numeric values, no missing cells, on the same feature scale as the training/example data. |

The package consumes prepared features. It does not extract annotations from
genomic coordinates or define a new raw-base-pair preprocessing workflow.
Change the batch input to `read.csv("your_sites.csv")` only after matching this
contract. A threshold must be one number in `[0, 1]`.

### 6. Troubleshooting and source checks

| Symptom | Action |
|---|---|
| `there is no package called 'm6APrediction'` | Finish the GitHub installation before calling `library()`. |
| A bundled file cannot be found | Reinstall the package; a copied `R/main.R` file is not an installed package. |
| Unsupported category / invalid 5-mer | Correct the input using the table above; rows are not silently repaired. |
| `randomForest` cannot install from source | Prefer a CRAN binary; if a compiler is requested on Windows, install matching Rtools. |

To work on source, clone
`https://github.com/Ci-yo/BIO215_P3_m6APrediction.git` and enter that folder.
After installing its R dependency, use these **terminal** commands:

```bash
R CMD INSTALL .
Rscript tests/prediction-contract.R
python scripts/validate_repository.py
```

The R test checks threshold ties, display rounding, malformed rows and the
real bundled model. The Python check requires Python 3.10+ and audits the
package archive.

## Why this package

`m6APrediction` packages the model behind the m6A coursework workflow into three focused functions. It validates 5-mer sequences, aligns categorical feature levels with the training data and returns consistent probabilities for single or batch inference.

| Function | Role | Returns |
|---|---|---|
| `dna_encoding()` | encode one or more DNA 5-mers | five factor columns |
| `prediction_single()` | score one site and its context | probability + binary label |
| `prediction_multiple()` | score a data frame of sites | input rows + predictions |

## Feature contract

```mermaid
flowchart LR
    A[DNA 5-mer] --> B[Position-wise encoding]
    C[GC content] --> F[Feature frame]
    D[RNA type + region] --> F
    E[Length + junction distance + conservation] --> F
    B --> F
    F --> G[Random Forest]
    G --> H[m6A probability]
    H --> I[Thresholded label]
```

Batch input requires:

```text
gc_content, RNA_type, RNA_region, exon_length,
distance_to_junction, evolutionary_conservation, DNA_5mer
```

Accepted 5-mers contain only `A`, `T`, `C` and `G`. `RNA_type` and `RNA_region` are converted to the factor levels used during training before prediction.

## Model evidence

<table>
  <tr>
    <td width="50%" align="center"><img src="man/figures/ROC.png" alt="ROC curve"><br><strong>Ranking performance</strong><br>Receiver operating characteristic.</td>
    <td width="50%" align="center"><img src="man/figures/PRC.png" alt="Precision-recall curve"><br><strong>Positive-class performance</strong><br>Precision–recall view for an imbalanced task.</td>
  </tr>
</table>

## Repository guide

```text
BIO215_P3_m6APrediction/
├── R/                 exported prediction functions
├── man/               generated API documentation and figures
├── inst/extdata/      example input and bundled model
├── scripts/           dependency-free package archive check
└── DESCRIPTION        package metadata and dependencies
```

Run the repository-level check used in GitHub Actions:

```bash
python scripts/validate_repository.py
```

The package is licensed under MIT. Predictions are provided for education and method demonstration, not for clinical use.

> **Academic-use note**  
> This is a completed coursework portfolio project. Follow your institution's academic-integrity rules when reusing it.
