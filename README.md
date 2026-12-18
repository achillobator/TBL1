# TBL1X NCoR/SMRT-independent repression (Figure 3 code & data)

Minimal, self-contained source data and plotting script to reproduce **Figure 3a–c** from:

> Solano Sanchez J, Korenblat AR, Leydon AR, Nemhauser JL. *An NCoR/SMRT-independent mode of TBL1X-mediated repression.* 

## Structure

```
data/
  fig3a_yeast_venus.csv      # S. cerevisiae AtARCSc reporter (variant, rep, venus)
  fig3b_tobacco_venus.csv    # N. benthamiana transient reporter (variant, leaf, pct_change)
  fig3c_hek293_gfp.csv       # HEK293 dCas9-TBL1XN reporter (line, n_events, gfp_median, rel_to_GFP)
scripts/
  make_figure3.R             # Reproduces fig3a, fig3b, fig3c, and combined panel (PDF/PNG/SVG)
```

## Usage

From the repository root:

```bash
Rscript scripts/make_figure3.R
```

Outputs are written to `output/` (PDF, 600 dpi PNG, and SVG if `svglite` is installed).

### R package requirements
`dplyr`, `tidyr`, `readr`, `ggplot2`, `patchwork`, `scales` (optional: `svglite`).
