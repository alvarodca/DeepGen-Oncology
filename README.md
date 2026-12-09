# Deep Generative Models for Single-Cell Oncology

This repository explores single-cell transcriptomics for personalised oncology. Single-cell RNA-seq measures gene expression across tens of thousands of cells. Data is high-dimensional, sparse and affected by technical and patient effects. We implement different methods such as PCA or variational autoencoders with count likelihoods (scVI) along with some others such as MrVI to obtain a low-dimensional latent space where cells can be clustered. 

The goal of this project is to assess how effectively deep generative latent spaces capture underlying transcriptional profiles and cell-type heterogeneity across breast cancer single cells while controlling for patient-level technical variation.

# Abstract

Breast cancer is treated according to its subtype (ER+, HER2+ or TNBC), but single-cell RNA-seq data mix biological signal with patient-specific and technical variation. We assess how well low-dimensional latent spaces preserve cell-type structure while mixing cells across patients. Using the Wu et al. (2021) breast cancer atlas (100,064 cells from 26 primary tumours), we built a leak-free protocol: 5 patient-level folds stratified by subtype, 2,500 highly variable genes selected on training cells only (plus ESR1, PGR and ERBB2), and 10 latent dimensions for every model. We compared a PCA baseline with scVI (with and without patient as batch), LDVAE, MrVI and scANVI. Each model was scored on the test patients' cells with the scib-metrics benchmark for biological conservation (ARI, NMI, cell-type silhouette) and patient mixing (iLISI, BRAS, k-NN patient entropy). MrVI's cell-state latent *u* gave the best biological conservation (ARI 0.658 ± 0.116, NMI 0.797 ± 0.036, silhouette 0.715 ± 0.014), followed by scANVI, which is trained with the cell-type labels. PCA had the lowest ARI (0.558 ± 0.057). scVI with patient as batch mixed patients best (entropy 0.286 ± 0.054, highest iLISI and BRAS). In that scVI latent, immune and stromal cells mix across patients, while cancer epithelial cells stay patient-specific. Fold-to-fold variance is large, so with only 26 patients the differences between models must be read with caution.

# Data

Obtained from [here](https://cellxgene.cziscience.com/collections/65db5560-7aeb-4c66-b150-5bd914480eb8).  We have 100.064 cells on h5ad files on CELLXGENE data which comes from 26 different patients. Each of this cells have 28523 genes. 

We performed a 5 fold train/test stratified split on their tumor type. We also considered applying a Leave One Patient Out (LOPO) Cross Validation and a split based on the patients batch run. However, with each fold this required updating the number of HVGs and changing the chosen cells, therefore, we would be dealing with a different model per fold. Due to our limited computational resources we used the 5 fold train/test. As we have 26 patients, eventually we are losing a big part of the training set, in exchange for a more robust validation, something from where the LOPO validation would have suffered. Finally, methods such as scVI took care of this and were able to correct for batch run, therefore this data splits seemed like the appropriate steps considering our circunstances.

# Models

We used different dimensionality reduction and deep generative models, evaluated how well they conserved biological factors and how they were able to correct batch errors.

## PCA

Used as a baseline model due to its simplicity (it performs a linear decomposition). It is not specialized in modeling cell or gene data, however, it obtained reasonable results, which is actually surprising.
Also as it was the simplest model to deploy (from a computational point of view) it was also used to select the number of highly variable genes used and the latent dimensions used across the models.

## scVI

## MrVI

Splits each latent into two different latents, one is focused on preserving cell type identity whereas the other incorporates patient ID to the latent. For this reason, the first latent obtains much better cell preservation values while also having a high entropy when taking into account elements such as patient ID or batch run.

![MrVI Latents](poster/figures/mrvi_umap.png)


## LDVAE

It is scVI with a linear decoder. Each latent dimension can then be read directly from the genes it uses, so every dimension becomes a gene program. We lose some flexibility when reconstructing the counts, but the latent space becomes interpretable. Positive weights are used (softplus) for interpretability and L1 sparsity for lower genes per program.

Without seeing any subtype label, two dimensions of the cancer cells separate the breast cancer subtypes: the proliferation dimension is high in TNBC patients and the ER/luminal dimension is high in ER+ patients. This also holds for the test patients (red dots), which the model never saw. However, the names of the gene programs were obtained with the help of AI, so these results should be checked by domain experts.

![LDVAE Subtypes](poster/figures/ldvae_latent_subtype.png)

# Comparison

All models were scored with the scib-metrics `Benchmarker` in `Comparison.ipynb`, on the test patients' cells of each of the 5 folds . The table gives the mean ± std over the 5 folds. Higher is better for every metric.

| Model | Isolated labels | KMeans NMI | KMeans ARI | Silhouette label | cLISI | BRAS | iLISI | KBET | Graph connectivity | PCR comparison | Batch correction | Bio conservation | Total |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PCA | 0.625 ± 0.102 | 0.728 ± 0.050 | 0.558 ± 0.057 | 0.614 ± 0.011 | 1.000 ± 0.000 | 0.613 ± 0.037 | 0.005 ± 0.009 | 0.057 ± 0.062 | 0.872 ± 0.031 | 0.000 ± 0.000 | 0.309 ± 0.018 | 0.705 ± 0.018 | 0.547 ± 0.013 |
| scVI (no batch) | 0.644 ± 0.072 | 0.747 ± 0.041 | 0.588 ± 0.094 | 0.639 ± 0.013 | 1.000 ± 0.000 | 0.543 ± 0.003 | 0.008 ± 0.009 | 0.066 ± 0.052 | 0.946 ± 0.034 | 0.000 ± 0.000 | 0.313 ± 0.016 | 0.724 ± 0.025 | 0.559 ± 0.016 |
| scVI (batch = patient) | 0.622 ± 0.080 | 0.753 ± 0.048 | 0.590 ± 0.124 | 0.636 ± 0.020 | 1.000 ± 0.000 | **0.648 ± 0.051** | **0.040 ± 0.021** | **0.109 ± 0.060** | 0.952 ± 0.031 | 0.000 ± 0.000 | **0.350 ± 0.021** | 0.720 ± 0.028 | 0.572 ± 0.009 |
| LDVAE (pos + sparse) | 0.616 ± 0.063 | 0.718 ± 0.084 | 0.581 ± 0.091 | 0.631 ± 0.020 | 1.000 ± 0.000 | 0.544 ± 0.081 | 0.034 ± 0.041 | 0.078 ± 0.070 | 0.939 ± 0.025 | 0.000 ± 0.000 | 0.319 ± 0.037 | 0.709 ± 0.030 | 0.553 ± 0.021 |
| MrVI (*u*) | 0.639 ± 0.073 | **0.797 ± 0.036** | **0.658 ± 0.116** | **0.715 ± 0.014** | 1.000 ± 0.000 | 0.520 ± 0.038 | 0.028 ± 0.021 | 0.107 ± 0.078 | 0.925 ± 0.026 | 0.000 ± 0.000 | 0.316 ± 0.025 | **0.762 ± 0.034** | **0.583 ± 0.020** |
| scANVI (no batch) | **0.659 ± 0.072** | 0.781 ± 0.038 | 0.621 ± 0.084 | 0.669 ± 0.010 | 1.000 ± 0.000 | 0.536 ± 0.024 | 0.009 ± 0.010 | 0.063 ± 0.051 | **0.953 ± 0.031** | 0.000 ± 0.000 | 0.312 ± 0.017 | 0.746 ± 0.026 | 0.573 ± 0.021 |

Bold marks the best mean in each column. MrVI gives the best biological conservation and the best total score; scVI with patient as batch gives the best batch (patient) correction; scANVI, which sees the cell-type labels during training, comes second on bio conservation. PCR comparison is 0 for every model because scib-metrics sets negative values to 0.

![Benchmark on one fold](poster/figures/comparison_fold1.png)

# Repository Strucutre

- Data/ :
    Has the splits parquet; when downloaded it also contains the h5ad data file.

- Exploratory Notebooks/ :
    Contains initial EDA of the data

- poster/ :
    Develops the poster containing the main insights obtained

- src/: 
    Python files containing main logic behind obtaining the same metrics, data preprocessing, hvgs and data splits.

`LDVAE.ipynb`: LDVAE model implementation, 5 fold evaluation, additional interpretation explanation

`MrVI.ipynb`: MrVI model implementation, 5 fold evaluation, additional comparison between its two generated latents

`PCA.ipynb`: Baseline model implementation, 5 fold evaluation, contains HVG and N_LATENT selection as well

`scVI.ipynb`: scVI model implementation, 5 fold evaluation, additional generation checks.

`SCANVI.ipynb`: scanVI model implementation, 5 fold evaluation

`Comparison.ipynb`: Compares among the different models

# How to reproduce the results

Follow these steps, in order, to reproduce every figure and table of the poster.

## Environment

Python 3.12 was used for every notebook except `LDVAE.ipynb`, which was run with Python 3.11.

```bash
git clone https://github.com/alvarodca/DeepGen-Oncology.git
cd DeepGen-Oncology
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Versions used:
- `scVI.ipynb`: scvi-tools 1.5.2.
- `LDVAE.ipynb`: scvi-tools 1.4.2.

A GPU is recommended for scVI, LDVAE and MrVI. `scVI.ipynb` can run in Google Colab: its first cell installs the packages, clones the repo and downloads the data. On Apple silicon, use the CPU rather than the MPS backend.

## Data

The dataset is the Wu et al. (2021) breast cancer atlas from CELLxGENE: 100,064 cells, 26 patients, raw counts. The `.h5ad` file (about 850 MB) is gitignored. Download it to `data/wu_2021_breast_cancer.h5ad` with:

```bash
python -c "from src.data import download_from_cellxgene; download_from_cellxgene()"
```

Run it from the repo root. This step is optional: `D.load_adata()` in `src/data.py` downloads the file the first time it does not find it. It also finds the file at `../wu2021_brca.h5ad` or `./wu2021_brca.h5ad`.

##  Patient-level splits

`data/splits.parquet` is already in the repo, so this step is optional. It assigns every patient to a fold: 5 folds, stratified by subtype, with no patient in both train and test. Every model notebook reads this file through `src/data.py`, so all models use the same folds.

To regenerate it, run `01_splits_and_eval_protocol.ipynb` (seed 42, in `src/splits.py`).

## Run the notebooks

Run each notebook from the repo root, top to bottom. Every model notebook does the same steps for each of the 5 folds:
1. Select HVGs on the train cells (`src/hvg.py`).
2. Fit the model.
3. Embed the test patients.
4. Score them with `src/metrics.py`.

| Order | Notebook | What it produces |
|---|---|---|
| 1 | `Exploratory Notebooks/EDA.ipynb` | Data overview; cells per patient and cell-type composition (poster figure `celltype-EDA.png`) |
| 2 | `PCA.ipynb` | Choice of the number of HVGs (poster figure `hvg_choice.png`) and of 10 latent dimensions; PCA 5-fold metrics |
| 3 | `scVI.ipynb` | PCA, scVI without batch and scVI with batch = patient over the 5 folds. Writes to `results/` (to `MyDrive/results_scvi` in Colab): `scvi_5fold_metrics.csv`, `scvi_5fold_summary.csv`, `scvi_fold0_umap.png`, `scvi_fold0_ppc.png`, `scvi_fold0_entropy_per_celltype.png` |
| 4 | `LDVAE.ipynb` | LDVAE and LDVAE with positive, sparse loadings over the 5 folds; writes `results/ldvae_5fold_metrics.csv`, `results/ldvae_5fold_summary.csv`, `results/ldvae_5fold_metrics.png` |
| 5 | `MrVI.ipynb` | MrVI over the 5 folds (latent *u* on test patients), *u* vs *z* comparison, UMAPs of both latents (poster figure `mrvi_umap.png`) |
| 6 | `SCANVI.ipynb` | scANVI (no batch) over the 5 folds, trained with the cell-type labels; test cells embedded without labels |
| 7 | `Comparison.ipynb` | Loads every model, runs the scib-metrics benchmark per fold and writes `results/metrics_mean_5folds.csv` and `results/metrics_std_5folds.csv` (poster figure `comparison_fold1.png`) |

Expected runtime: PCA takes minutes on a CPU. Each deep model trains 5 times, once per fold.

## Poster table: where each row comes from

Each row is the mean ± std over the 5 folds, computed on the test patients' cells. The ARI, NMI and ASW columns come from `results/metrics_mean_5folds.csv` and `results/metrics_std_5folds.csv`, written by `Comparison.ipynb`. The patient entropy column comes from each model's own notebook:

| Row | Source of the patient entropy |
|---|---|
| PCA, scVI (no batch), scVI (batch = patient) | `results/scvi_5fold_summary.csv`, from `scVI.ipynb` |
| LDVAE | `results/ldvae_5fold_summary.csv`, from `LDVAE.ipynb` |
| MrVI | Printed output of the cross-validation cell in `MrVI.ipynb` ("u on TEST patients") |
| scANVI | Not computed |

## Build the poster

Building the poster needs a TeX installation with LuaLaTeX and `latexmk`, plus the Raleway and Lato fonts.

```bash
cd poster
make
```

The output is `poster/poster.pdf`. The figures it uses are in `poster/figures/`.
