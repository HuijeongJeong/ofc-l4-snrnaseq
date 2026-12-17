# Layer-4-like neurons in the orbitofrontal cortex: snRNA-seq and Allen atlas analyses

Analysis code for a study of the mouse orbitofrontal cortex (OFC), manuscript in revision.

The OFC is usually described as agranular, meaning it has no layer 4. In mouse OFC single-nucleus
RNA-seq, we found an excitatory cluster (**L4 IT**) that separates from the neighbouring layers and
expresses layer-4 markers of other cortical areas. This repository holds the analyses that test
that claim and its context:

1. **Region divergence.** How different are medial (MO) and ventrolateral (VLO) OFC in each cell
   type, once the statistics are made robust?
2. **L4 IT identity.** Which genes set L4 IT apart from L2/3 IT and L5 IT?
3. **Cross-species.** Does human OFC contain a matching population, and does it look like layer 4
   when compared with layer-resolved human reference data?
4. **Anatomy.** Where are the layer-marker genes expressed in OFC (Allen ISH), and how does that
   relate to thalamic (MD / AM) input (Allen connectivity)?

Only code is included. No data, intermediate files or results are committed.

---

## Repository layout

```
config/
  settings.R               shared settings: Seurat objects, DEG rule, display rule, Allen options
  paths.example.yaml       copy to paths.yaml (git-ignored) and set the data paths for your machine
  repo_paths.py            reads paths.yaml for the Python scripts
snrnaseq/                  R (Seurat, edgeR / limma) + two Python data-preparation scripts
  R/helpers.R              shared functions: pseudobulk, limma-voom, the DEG rule, data loading
  01_preprocessing/        ambient-RNA removal and the likely-ambient gene list
  02_region_divergence/    MO vs VLO DE, cluster-size controls, null models
  03_L4IT_identity/        L4 IT marker genes and GO enrichment
  04_cross_species/        mouse vs human OFC, and mapping to Allen human layer profiles
  figures/                 figure scripts that only read saved results
  run_all.R                every R step in dependency order
histology/                 Python: Allen ISH and connectivity data in CCF space
  src/                     shared helpers (Allen API, CCF annotation, ABBA transforms)
  01_ish_data/ ... 05_ish_x_projection/   pipeline steps, numbered in run order
```

Inside each folder, the number prefix gives the run order. Every script starts with a header that
lists its purpose, inputs, outputs and run time. Settings that matter for only one script sit in a
short `EDIT THIS BLOCK` section at the top of that script.

---

## snRNA-seq analysis

### Data
* **Mouse OFC snRNA-seq.** Excitatory and inhibitory neuron Seurat objects plus a whole-OFC
  object. The design has 4 mice × 2 regions (MO, VLO), and each region of each mouse is its own
  10x library.
* **Human OFC (BA11).** Frohlich et al. 2024, GEO
  [GSE254569](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254569). Only neurotypical
  control donors are used.
* **Allen Human Multiple Cortical Areas (SMART-seq).** Each cortical layer was dissected before
  sequencing, so every nucleus has a known layer.

### Main methodological choices
| Problem | What the code does | Where |
|---|---|---|
| Nuclei from one mouse are not independent samples | **Pseudobulk.** Counts are summed per mouse × region, then a paired limma-voom model (`~ mouse + region`) is fit with BH correction | `R/helpers.R`, `02_region_divergence/01_pseudobulk_DE.R` |
| Glial transcripts appear as DEGs inside neurons | **DecontX** is run per library on the whole-OFC object. Genes made mainly by non-neuronal cells are flagged as likely ambient and never counted as DEGs | `01_preprocessing/` |
| Larger clusters have more power and so more DEGs | **Two size controls.** (1) Residuals from a regression of DEG count on cluster size. (2) A bootstrap with the same number of nuclei per sample in every cluster | `02_region_divergence/03_*`, `04_*` |
| Is the DEG count a pipeline artefact? | **Null models.** MO/VLO labels are swapped in half the mice (strict null) or shuffled across nuclei within each mouse (lenient null), and the same pipeline is re-run | `02_region_divergence/05_null_models.R` |
| One DEG definition for every figure | **The DEG rule** in `config/settings.R`: FDR < 0.05, \|log2FC\| > 1, detected in ≥ 25 % of nuclei in one group, and not likely ambient | `config/settings.R`, `annotate_degs()` |
| Matching mouse and human clusters | 1:1 orthologs, layer markers in both directions, and Seurat CCA label transfer in both directions | `04_cross_species/03_mouse_vs_human.R` |
| Avoiding circular evidence in the layer mapping | Human nuclei are **selected** with markers (RORB-high / ETV1-negative, or the mouse L4 IT signature). The selection genes are then **excluded** before the nuclei are compared with Allen layer profiles | `04_cross_species/04_human_L4_layer_mapping.R` |
| Is the layer mapping trustworthy at all? | **Positive control.** Every human cluster is mapped to the same layer profiles (human vs human, no gene selection) | `04_cross_species/05_human_clusters_to_layers.R` |

### Run
```bash
conda env create -f environment.yml && conda activate ofc-l4
cp config/paths.example.yaml config/paths.yaml      # then edit the paths
Rscript install_packages.R
python snrnaseq/04_cross_species/01_prepare_human_OFC.py      # once
python snrnaseq/04_cross_species/02_prepare_allen_layers.py   # once (reads a 5 GB matrix in chunks)
Rscript snrnaseq/run_all.R
```
R scripts find the repository root with `here` (through the `.here` file). You can run them from
any working directory, or open and source them one at a time in RStudio. Outputs go to
`results/snrnaseq/<analysis>/`.

---

## Histology analysis (Allen Mouse Brain Atlas)

Two questions:
1. Where are the layer-marker genes expressed across OFC? The genes are Rorb (L4), Etv1 (L5/6),
   and Otof and Stard8 (L2/3).
2. Do MD / AM thalamic axons project more densely into OFC territory that expresses these genes?

### Pipeline
| Step | Scripts | What it does |
|---|---|---|
| 1. ISH data | `01_ish_data/` | Downloads Allen ISH expression masks and builds a pool of candidate coronal sections for each gene |
| (manual) | — | Registers sections to the Allen CCFv3 in **ABBA** (Fiji/QuPath), with manual correction in BigWarp |
| 2. QC | `02_ish_qc/` | Computes cortical depth (Allen Laplacian) and checks tissue quality per section |
| 3. ISH density | `03_ish_density/` | Classifies each pixel as expressing / tissue / background, then computes ISH density per voxel (expressing ÷ tissue pixels) at 5 AP levels (CCF 2600–3400 µm) and maps expression classes |
| 4. Projection | `04_projection/` | Selects MD / AM experiments (≥ 50 % of the injection in MD + AM, nothing outside the thalamus, signal in mOFC + vlOFC). Plots per-experiment and mean normalized projection maps |
| 5. ISH × projection | `05_ish_x_projection/` | Splits right mOFC + vlOFC into ISH-defined pixel categories (Otof+, Rorb+ Etv1−, Etv1+) at 50 µm. For each experiment, compares mean projection density inside vs. outside each category |

ISH sections are cut on slightly tilted planes. All ISH values are therefore sampled on each
section's own ABBA plane, and projection density is read from the matching Allen 50 µm voxels.

### Run
Set `histology_data_dir` in `config/paths.yaml`. This folder holds the Allen API cache, the section
pool and the ABBA/QuPath project. Then run the scripts folder by folder:
```bash
python histology/01_ish_data/01_download_ish_expression.py
```
Outputs go to `results/histology/<analysis>/`.

---

## Author
Huijeong Jeong. Analyses performed for the manuscript revision.
