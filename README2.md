# How to reproduce the results

Follow these steps, in order, to reproduce every figure and table of the poster.

## 1. Environment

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

## 2. Data

The dataset is the Wu et al. (2021) breast cancer atlas from CELLxGENE: 100,064 cells, 26 patients, raw counts. The `.h5ad` file (about 850 MB) is gitignored. Download it to `data/wu_2021_breast_cancer.h5ad` with:

```bash
python -c "import sys; sys.path.insert(0, 'data'); from load_data import download_from_cellxgene; download_from_cellxgene()"
```

`src/data.py` also finds the file at `../wu2021_brca.h5ad` or `./wu2021_brca.h5ad`.

## 3. Patient-level splits

`data/splits.parquet` is already in the repo, so this step is optional. It assigns every patient to a fold: 5 folds, stratified by subtype, with no patient in both train and test. Every model notebook reads this file through `src/data.py`, so all models use the same folds.

To regenerate it, run `01_splits_and_eval_protocol.ipynb` (seed 42, in `src/splits.py`).

## 4. Run the notebooks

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

Expected runtime: PCA takes minutes on a CPU. Each deep model trains 5 times, once per fold.

## 5. Poster table: where each row comes from

Each row is the mean ± std over the 5 folds, computed on the test patients' cells.

| Row | Source |
|---|---|
| PCA, scVI (no batch), scVI (batch = patient) | `results/scvi_5fold_summary.csv`, from `scVI.ipynb` |
| LDVAE | `results/ldvae_5fold_summary.csv`, from `LDVAE.ipynb` |
| MrVI | Printed output of the cross-validation cell in `MrVI.ipynb` ("u on TEST patients") |

## 6. Build the poster

Building the poster needs a TeX installation with LuaLaTeX and `latexmk`, plus the Raleway and Lato fonts.

```bash
cd poster
make
```

The output is `poster/poster.pdf`. The figures it uses are in `poster/figures/`.
