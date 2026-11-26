# battlefield_companion

Scripts used to produce the analyses and figures of the article presenting
[Battlefield](https://bioconductor.org/packages/Battlefield), an R/Bioconductor
package to define and extract spatial spots from specific regions of spatial
transcriptomics data (cluster interfaces, intra-cluster layers and trajectories).

> Work in progress: scripts and data links will be added before publication.

## Contents

- `scripts/`: analysis scripts.
- `data/`: input data, to download from Zenodo (not versioned).

## Data

The processed samples (`.rds` SpatialExperiment objects) are available on Zenodo:
DOI to be added.

Download them into `data/` before running the scripts.

## Requirements

- R (>= 4.6)
- Battlefield (>= 1.3.1), from Bioconductor:

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("Battlefield")
```

## Links

- Package: https://bioconductor.org/packages/Battlefield
- Source: https://github.com/ZheFrench/Battlefield
- Documentation: https://zhefrench.github.io/Battlefield/

## License

CeCILL 2.1, as Battlefield (see `LICENSE.md`).
