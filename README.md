# HDAC3 and GXYLT2 in human T-cell lineage commitment

Code to reproduce the figures in:

> **_[Manuscript title]_**
> _[Author list]_
> _[Journal, Year]._ DOI: _[to be added]_

This repository contains the analysis scripts used to generate the figures in
the manuscript. Raw and processed sequencing data are deposited at GEO under the
accessions listed below; this repository holds **code only**.

---

## Data availability

All sequencing data generated in this study are available at the NCBI Gene
Expression Omnibus (GEO). Datasets reused from other studies are listed with
their original accessions and citations.

| Dataset | Source | Accession |
|---|---|---|
| Lineage-tracing scRNA-seq | This paper | [GSE355327](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355327) |
| HDAC chemical-modulation multiome | This paper | [GSE355346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355346) |
| HDAC3 CUT&Tag | This paper | [GSE355345](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355345) |
| Longitudinal multiome of human T-cell differentiation | This paper | [GSE355347](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355347) |
| Heptad factor binding | Subramanian et al.¹ | [GSE231486](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231486) |
| Human thymocyte ATAC | Roels et al.² | [GSE151075](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151075) |
| Mouse DN ATAC | Ganapathi Sankaran et al.³ | [GSE267918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267918) |
| Mouse DN2 Hi-C | Isoda et al.⁴ | [GSE90958](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90958) |
| Human thymus HiChIP | Gambi et al.⁵ | [GSE243913](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243913) |

Processed objects (Seurat/Signac `.rds`, metacell objects, `.h5mu`/`.h5ad`) are
part of the **GEO deposit** as supplementary processed-data files under the
accessions above — they are **not** stored in this repository (they exceed
GitHub's file-size limit). Download them from GEO alongside the raw data.

---

## Repository structure

Scripts are organised by the manuscript figure they produce. Each figure folder
contains only the scripts used for its final panels; `FIGURES.md` gives the
panel-by-panel mapping from figure → script → input dataset.

```
.
├── README.md              # this file
├── FIGURES.md             # panel → script → input data (GEO) map
├── LICENSE                # MIT (code)
├── environment/           # R session info / renv.lock + conda environment.yml
├── data/README.md         # accessions + pointers to processed data (no data in repo)
└── figures/
    ├── Figure1/           # HSC fate is clonally heritable            (CoSpar — pending)
    ├── Figure2/           # lymphoid-biased clones / Notch            (CoSpar — pending)
    ├── Figure3/           # TF dosage determines T fate               (CoSpar — pending)
    ├── Figure4/           # HDAC3 brake on mast fate      A–D CoSpar (pending) · E–G experimental
    ├── Figure5/           # HDAC inhibition multiome                  GSE355346
    ├── Figure6/           # HDAC3 + NOTCH1/RBPJ (CUT&Tag)             GSE355345
    ├── Figure7/           # HDAC3 redistribution / SPI1–GXYLT2        GSE355347 + GSE355345
    ├── Figure8/           # GXYLT2 KO/OE/xenograft                    experimental — no code
    └── Figure9/           # interspecies regulatory regions           GSE355347 + GSE267918
```

> **Status.** Figures 5, 6, 7 and 9A are populated. Figures 1–3 (and Figure 4
> panels A–D) share the lineage-tracing / CoSpar pipeline in `LT_cospar/` and are
> pending the notebook → panel mapping. Figure 8 is entirely experimental.
> Script assignments still marked `?` in `FIGURES.md` are best guesses awaiting
> confirmation.

---

## Software environment

Analyses were run in a mixed **R** and **Python** environment.

- **R** (Seurat, Signac, Pando, MOFA2, psupertime, mcRigor, NMF/RcppML, UCell, …)
- **Python** (SEACells, CellRank, scanpy/anndata, CellTypist, MOFA+)

Exact package versions are recorded in [`environment/`](environment/):

- `environment/sessionInfo_R.txt` — `sessionInfo()` from the analysis R session
- `environment/environment.yml` — conda specification for the Python steps

See [`environment/README.md`](environment/README.md) for setup instructions.

---

## How to reproduce a figure

1. Download the relevant dataset(s) from GEO (accessions above).
2. Recreate the software environment from [`environment/`](environment/).
3. Run the script(s) listed for that figure in [`FIGURES.md`](FIGURES.md).

Scripts expect the processed objects referenced in
[`data/README.md`](data/README.md); paths at the top of each script may need to
be adjusted to your local layout.

---

## Citation

If you use this code, please cite the manuscript above.

---

## References

1. Subramanian _et al._ _[full citation — heptad factor binding]_ (GSE231486).
2. Roels _et al._ _[full citation — human thymocyte ATAC]_ (GSE151075).
3. Ganapathi Sankaran _et al._ _[full citation — mouse DN ATAC]_ (GSE267918).
4. Isoda _et al._ _[full citation — mouse DN2 Hi-C]_ (GSE90958).
5. Gambi _et al._ _[full citation — human thymus HiChIP]_ (GSE243913).

---

## License

Code is released under the MIT License (see [`LICENSE`](LICENSE)).
