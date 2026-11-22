# Post-fire Soil Microbiome Functional Core

Reproducible workflows for analyzing post-fire soil microbiomes using 16S rRNA amplicon sequencing. This repository integrates taxonomic composition, functional prediction, environmental drivers, microbial association networks, functional module inference, and core microbiome identification to investigate ecological reorganization after wildfire in pine-oak forest soils from northeastern Mexico. 【1-01c1ba\|8】【2-1e1dc9】【3-9a29f9】【4-e84a5b】【5-7aada9】【6-d714e3】

## Associated manuscript

**Integrating predicted functional contributions with microbial network topology reveals ecological reorganization of post-fire soil microbiomes**. 【1-01c1ba\|1】

## Study overview

Wildfire can alter microbial community composition without necessarily changing ecosystem functional potential. This project combines taxonomic analyses, enzyme prediction, combinatorial optimization, and ecological network inference to identify microbial taxa contributing to nutrient cycling and occupying central positions within post-fire microbial communities. 【1-01c1ba\|8】【1-01c1ba\|39】

The workflow integrates:

- DADA2-based ASV inference
- Taxonomic diversity analyses
- PICRUSt2 functional prediction
- Enzyme and functional category profiling
- Environmental driver identification using RDA
- Functional module inference using mEQO
- Network reconstruction using SPIEC-EASI
- Functional core microbiome identification following Toju et al. (2020) 【6-d714e3】【2-1e1dc9】【4-e84a5b】【3-9a29f9】【5-7aada9】【1-01c1ba\|48】

---

## Workflow

```text
Raw FASTQ
    │
    ▼
00_dada2_processing.R
    │
    ├── ASV_tableDADA.csv
    ├── tax_ID.tsv
    ├── repseq.fasta
    └── fire.biom
    │
    ▼
01_taxonomic_composition.Rmd
    │
    ├── Figure 1
    ├── Figure 2
    ├── Supplementary Figure 1
    ├── ASV_long.csv
    ├── taxID.SOIL.csv
    ├── taxNoSingle.csv
    └── taxDifAna.csv
    │
    ▼
02_functional_profiles.Rmd
    │
    ├── Figure 3
    ├── Figure 4
    ├── Supplementary Tables 2–3
    ├── Supplementary Figures 6–7
    ├── ModulePredictionData.csv
    ├── FunCat.csv
    └── ECxSamRDA.csv
    │
    ▼
03_environmental_drivers.Rmd
    │
    └── Figure 5
    │
    ▼
04_functional_modules.Rmd
    │
    ├── Figure 7
    └── mEQO_result.csv
    │
    ▼
05_network_inference.Rmd
    │
    ├── Figure 6
    ├── BR.binMBmat.csv
    └── UNB.binMBmat.csv
    │
    ▼
06_core_microbiome.Rmd
        ├── Figure 8
        ├── Supplementary Tables 5–6
        └── Core microbiome candidates
```

This structure follows the analytical sequence described in the manuscript. 【1-01c1ba\|17】【2-1e1dc9】【3-9a29f9】【4-e84a5b】【5-7aada9】【6-d714e3】

---

## Repository structure

```text
.
├── data/
│   ├── raw/
│   ├── metadata/
│   └── processed/
│
├── scripts/
│   ├── 00_dada2_processing.R
│   ├── 01_taxonomic_composition.Rmd
│   ├── 02_functional_profiles.Rmd
│   ├── 03_environmental_drivers.Rmd
│   ├── 04_functional_modules.Rmd
│   ├── 05_network_inference.Rmd
│   └── 06_core_microbiome.Rmd
│
├── results/
│   ├── figures/
│   ├── tables/
│   └── supplementary/
│
├── manuscript/
│
└── README.md
```

---

## Main software

| Software | Purpose |
|-----------|----------|
| DADA2 | ASV inference |
| phyloseq | Microbiome data integration |
| PICRUSt2 | Functional prediction |
| vegan | Diversity analyses, PERMANOVA, RDA |
| ALDEx2 | Differential abundance |
| SPIEC-EASI | Network inference |
| mEQO | Functional module prediction |
| igraph | Network analysis and visualization |

【6-d714e3】【2-1e1dc9】【3-9a29f9】【4-e84a5b】【5-7aada9】

---

## Data availability

Input datasets include:

- ASV abundance table
- Taxonomic assignments
- Sample metadata
- PICRUSt2 enzyme predictions
- Functional category annotations

Processed datasets generated during the workflow are deposited in the `results/` directory. 【2-1e1dc9】【4-e84a5b】【5-7aada9】【6-d714e3】

---

## Citation

If you use this repository, please cite:

Rivas-Morales SE et al.

*Integrating predicted functional contributions with microbial network topology reveals ecological reorganization of post-fire soil microbiomes*. 【1-01c1ba\|1】

---

## Contact

Sandra Elena Rivas-Morales  
Universidad Autónoma de Nuevo León (UANL)  
Faculty of Biological Sciences  
Mexico

Corresponding author of the associated manuscript:

Mayra A. Gomez-Govea  
mayra.gomezgv@uanl.edu.mx 【1-01c1ba\|2】
