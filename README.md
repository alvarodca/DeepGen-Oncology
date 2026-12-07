# Deep Generative Models for Single-Cell Oncology

This repository explores single-cell transcriptomics for personalised oncology. Single-cell RNA-seq measures gene expression across tens of thousands of cells. Data is high-dimensional, sparse and affected by technical and patient effects. We implement different methods such as PCA or variational autoencoders with count likelihoods (scVI) along with some others such as MrVI to obtain a low-dimensional latent space where cells can be clustered. 

The goal of this project is to assess how effectively deep generative latent spaces capture underlying transcriptional profiles and cell-type heterogeneity across breast cancer single cells while controlling for patient-level technical variation.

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

![MrVI Latents](images/mrvi_umap.png)


## LDVAE

It is scVI with a linear decoder. Each latent dimension can then be read directly from the genes it uses, so every dimension becomes a gene program. We lose some flexibility when reconstructing the counts, but the latent space becomes interpretable. Positive weights are used (softplus) for interpretability and L1 sparsity for lower genes per program.

Without seeing any subtype label, two dimensions of the cancer cells separate the breast cancer subtypes: the proliferation dimension is high in TNBC patients and the ER/luminal dimension is high in ER+ patients. This also holds for the test patients (red dots), which the model never saw. However, the names of the gene programs were obtained with the help of AI, so these results should be checked by domain experts.

![LDVAE Subtypes](images/ldvae_latent_subtype.png)

# Comparison

# Repository Strucutre

- Data/ :
    Has the load_data.py file and the splits parquet, when downloaded it also contains the h5ad data file.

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

