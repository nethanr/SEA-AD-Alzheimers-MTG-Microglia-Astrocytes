# Data

None of the SEA-AD data is committed to this repository. The two expression matrices total roughly 12 GB, well past GitHub's limits, and the data is already openly hosted by the Allen Institute. Download it here before running the notebooks.

## Source

Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD), Multiregion single-nucleus RNA-seq dataset, 84 donors spanning the full range of Alzheimer's pathology across 10 brain regions.

Portal: https://portal.brain-map.org/explore/seattle-alzheimers-disease

The files are available from the SEA-AD AWS Open Data bucket. Reads are already mapped to the human genome and formatted as gene × nucleus count matrices.

## Files needed

| File | Shape | Size | Placed at |
|---|---|---|---|
| Microglia / immune cells, all regions | 240,651 × 36,601 | 3 GB | `data/raw/<FILL>.h5ad` |
| Astrocytes, all regions | 511,124 × 36,601 | 9 GB | `data/raw/<FILL>.h5ad` |
| Donor metadata | 84 × 66 | small | `data/raw/<FILL>.csv` |
| CPS scores | 84 donors | small | `data/raw/<FILL>.csv` |

Exact object paths are listed on the portal page above. `<FILL>` entries should be replaced with the filenames as downloaded.

## Risk gene set

The 75 Alzheimer's risk loci come from **Supplementary Table 5 of Bellenguez et al. (2022)**, available from the paper:

https://doi.org/10.1038/s41588-022-01024-z

The table lists 84 lead variants. Preprocessing into the 88-gene candidate set — nearest-gene assignment, inclusion of established locus gene names, and removal of non-single-gene labels (IGH cluster, HLA, MS4A) — is handled in `notebooks/01_subset_mtg.ipynb`.

## Directory layout

```
data/
├── README.md        # this file (committed)
├── raw/             # downloaded source files (gitignored)
└── processed/       # pseudobulk matrices, filtered sets (gitignored)
```

Both `raw/` and `processed/` are excluded by `.gitignore`. Create them before the first run:

```bash
mkdir -p data/raw data/processed
```

## Disk space

Budget about 15 GB: ~12 GB of raw matrices plus intermediates. The MTG subsets are much smaller (~65k astrocyte and ~36k microglia nuclei), so once `01_subset_mtg.ipynb` has run and written its output, the full multiregion files can be deleted if space is tight.
