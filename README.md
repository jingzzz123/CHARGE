# CHARGE

Code for **The Blessing of Heteroscedasticity for Causal Discovery** by Jing Zou, Wei Li and Wei Lin.

Both analyses use the [CHARGE estimator](R/charge.R) in R. Entry `[i, j]` denotes the edge from node `i` to node `j`. Python is used only to plot the simulation results.

## Quick start

Run the synthetic example from the repository root with a standard R installation.

```sh
Rscript --vanilla application/demo.R
```

The demo writes six CSV files and two network PDFs to `generated/demo/`. Use a new output directory for repeat runs.

## Reproducibility

- [Simulation (Section 5, Figures 2 and 3)](simulation/README.md) generates new samples and saves the random number streams so you can replay each run.
- [Mouse liver networks (Section 6, Figure 4)](application/README.md) use preprocessed mouse obesity data. The authors can provide these data upon reasonable request.

Please cite the [accompanying manuscript](CITATION.cff) when using this code.
