# Mouse liver networks (Figure 4)

## Data availability

The authors of the CHARGE paper can provide the preprocessed mouse obesity data upon reasonable request.

The mouse liver analysis uses preprocessed data from [Lin, Feng and Li (2015)](https://doi.org/10.1080/01621459.2014.908125), based on the study by Wang et al. (2006), *PLoS Genetics* 2, e15. The workflow starts after preprocessing.

## Run with synthetic inputs

From the repository root, run the following with R (reference version 4.4.1). The application uses only packages supplied with R.

```sh
Rscript --vanilla application/demo.R
```

[demo.R](demo.R) generates artificial measurements with a fixed seed, independent of the study data. It uses temporary input files and ignores `CHARGE_MOUSE_DATA`. The demo uses the same fitting and plotting code as the study. Its tables and plots in `generated/demo/` are for testing only.

## Run with the study data

Keep both files together in a local directory outside this repository. For the study analysis, keep the original row and column order.

| File | Required format |
| --- | --- |
| `mice_processed_liver.rda` | R objects `x` (numeric expression matrix with probe IDs as column names), `y` (numeric vector of sex-adjusted body weights) and `z` (numeric genotype matrix with marker IDs as column names). Each row represents one mouse. The row names of `x` and `z` must match, and `y` must follow the same order. |
| `gene_map.txt` | Tab-delimited file with a header and columns `ID` and `Gene.Symbol`. Probe IDs must correspond to columns of `x`. |

Run from the repository root. Replace the example input path with your local directory. The first argument gives a new or empty output directory. The second gives the input directory.

```sh
Rscript --vanilla application/run.R generated/application "/path/to/mouse-inputs"
```

Alternatively, set the environment variable in your shell. For example, in PowerShell use

```powershell
$env:CHARGE_MOUSE_DATA = 'D:\data\mouse-inputs'
Rscript --vanilla application/run.R
```

An explicit second argument takes precedence. Without an input path, the script stops before fitting. Keep the local inputs and all derived files out of commits.

## Analysis

1. Use the 15 genes listed in `gene_layout` in [plot.R](plot.R), in the order shown (Section 6, Modules 23 and 221). For each gene, use the first mapped probe present in `x`.
2. Split mice by the supplied sex-adjusted weight. The lean group has `y < median(y)`. The remaining mice form the obese group.
3. Remove duplicate genotype columns across all mice, keeping the first occurrence. Within each group, retain the first marker for each distinct genotype pattern. Intersect the two marker lists.
4. In gene order, select the two remaining SNPs with the largest absolute Pearson correlations with each gene across all mice. Remove each selected pair before continuing. Both groups use the same 30 SNPs.
5. [Fit each group](fit.R) separately with [CHARGE](../R/charge.R), using unrestricted order search, order-constrained least squares initial values and identity-weighted joint GMM. Compute standard errors from the centered individual moments using a pivoted QR decomposition of the Jacobian. Retain an edge when `abs(estimate / se) >= sqrt(2.01 * log(n))`, using the group sample size.

## Local output

| Files | Contents |
| --- | --- |
| `selected_snps.csv` | Selected markers, probe IDs and pooled correlations |
| `heights.csv`, `diagnostics.csv` | Gene heights, group sizes, weight cutoff and fit diagnostics |
| `coefficients.csv` | Estimable coefficients and standard errors before selection |
| `edges_lean.csv`, `edges_obese.csv` | Retained edges, estimates, standard errors and signed z statistics |
| `dag_lean_mice.pdf`, `dag_obese_mice.pdf` | Separate network plots for lean and obese mice |
