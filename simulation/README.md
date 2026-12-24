# Simulation study (Figures 2 and 3)

The simulation generates all inputs in R and runs independently of the mouse application. Each of 15 conditions has 100 accepted replications. All four methods use the same sample within each replication. The reported values are arithmetic means of the replication-level scores.

## Setup

Run commands from the repository root. For plotting, use Python (reference version 3.12.5) with the packages in [requirements.txt](../requirements.txt).

```sh
python -m pip install -r requirements.txt
```

The additional R packages below are needed only for model fitting. The reference environment used R 4.4.1 on Windows, Bioconductor packages `graph` 1.84.1 and `RBGL` 1.82.0, and the package versions in the following commands. Install the build tools for your platform if installing from source.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("graph", "RBGL"), ask = FALSE, update = FALSE)
versions <- c(processx = "3.8.6", mvtnorm = "1.3-3", igraph = "2.2.1",
              bnlearn = "5.1", pcalg = "2.7-12", cvTools = "0.3.3")
for (pkg in names(versions)) {
  remotes::install_version(pkg, version = versions[[pkg]], upgrade = "never")
}
remotes::install_github(
  "benjaminfrot/lrpsadmm@33086f4c8421933babedcaee2d2998d093a586a7",
  upgrade = "never"
)
```

## Run the simulation

Choose a new output directory. The following commands fit all four methods on 1,500 new samples, summarize the scores and generate the plots.

```sh
Rscript --vanilla simulation/run.R --fresh 4 generated/simulation
python simulation/plot.py
```

The second argument to `run.R` specifies the number of parallel workers (default 1, maximum 15). If you omit the third argument, the script prints a unique output directory under `generated/`. Pass that path to both `--input` and `--output` when calling `plot.py`.

A fresh run draws random samples without a fixed seed. The study's original random streams and saved results are excluded from this code release. The figures therefore illustrate the same design with new numerical results.

## Replay a completed local run

Each fresh run saves the accepted L'Ecuyer-CMRG states in `streams.csv`. To refit the models using those same draws, use a new output directory and supply the local stream file as argument 4.

```sh
Rscript --vanilla simulation/run.R --replay 4 generated/replay generated/simulation/streams.csv
python simulation/plot.py --input generated/replay --output generated/replay
```

Each method has a 300-second wall-clock limit per fit. During a fresh run, a timeout discards the entire sample and reruns all methods on a new draw. During replay a timeout stops the run. Other errors stop either mode. Numerical libraries, package versions and hardware can affect the results.

## Reuse local results

To recompute summary tables from the saved scores and redraw the plots without refitting, run

```sh
Rscript --vanilla simulation/summarize.R
python simulation/plot.py
```

## Data generation

[model.R](model.R) implements the following model with observations in rows, $p=10$ primary variables, $q=20$ secondary variables and $r=3$ latent variables.

$$
Y=(XW+U\Gamma+\xi)(I_p-V)^{-1},\qquad
\xi_i=\varsigma_i[1+(X_i-1)(X_{i+p}-1)],\quad
\varsigma_i\sim\mathcal{N}(0,2).
$$

The normal variance is 2. Entries of $U$ are standard normal. Each entry of $X$ takes values 1, 2 and 3 with probabilities 0.6, 0.2 and 0.2. The exogenous draws are independent. All entries of $W$ equal 3. Nonzero entries of $V$ and entries of $\Gamma$ have independent equiprobable signs with uniform magnitudes on $[0.8,1.2]$ and $[0.5,1]$, respectively.

| Graph | Edges |
| --- | --- |
| Random | Each pair $i<j$ has an edge $i\to j$ independently with probability $2/(3p)$. |
| Hub | Node 1 points to nodes 2 through 10. |
| Chain | One path $1\to 2\to\cdots\to 10$ with nine edges. |

Sample sizes are 1,000, 2,000, 3,000, 4,000 and 5,000. The [shared CHARGE code](../R/charge.R) uses the same order estimation procedure for all three graph types. Sequential estimates initialize identity-weighted joint GMM. Only the joint fit enters the comparisons.

## Comparisons and scoring

- **CHARGE** selects edges when the absolute coefficient divided by its standard error is at least $\sqrt{2.01\log n}$. Edge selection leaves the coefficient estimates used in Figure 3 unchanged.
- **LiNGAM** uses `pcalg::lingam` on the combined matrix `cbind(Y, X)`. The loss uses the transposed primary-variable block of `Bpruned`.
- **RFCI** uses `pcalg::rfci` on the same combined variables with Gaussian conditional independence tests, the stable skeleton algorithm and $\alpha=0.001$. The simulation saves the primary-variable PAG. Scoring considers each pair separately. Keeping fixed endpoint marks, `i -> j`, `i o-> j` and `i --o j` admit only i to j. Two circles admit both directions. Two tails or two arrowheads admit no directed prediction. An admissible pair counts once. A true direction is credited if allowed, the opposite direction alone counts as a reversal, and a prediction with no true adjacency counts as a false positive. A true edge with no prediction counts as missing.
- **LRpS-GES** uses standardized $Y$ alone. The covariance transformation and BIC search follow the [LRpS-ADMM examples](https://github.com/benjaminfrot/lrpsadmm-examples/tree/master/utils). Each undirected adjacency counts once and receives credit if either direction is true.

Figure 2 evaluates only primary-variable edges. With true positives $T$, false positives $F$ and missed edges $M$, the scores are FDR $= F/(T+F)$, TPR $= T/(T+M)$, SHD $= F+M$ and JI $= T/(T+F+M)$. A reversal contributes two to SHD. Empty denominators give FDR 0, TPR 1 and JI 1. Figure 3 averages the per-sample Frobenius norms $\|\widehat V-V\|_F$.

## Output files

The commands above use `generated/simulation/` for the main run. Figures 2 and 3 are saved as `line_plot` and `bar_plot`, respectively, each in PDF and PNG format.

| File | Contents |
| --- | --- |
| `streams.csv` | One row per `graph, n, rep` with the redraw count and seven integers (`state0` through `state6`) for the accepted draw. |
| `estimates.rds` | Named R list keyed by `graph/n/rep`. Each element contains the truth `V`, CHARGE coefficients, standard errors and heights, LiNGAM coefficients, the RFCI PAG, and the four adjacency matrices used in scoring. |
| `replicates.csv` | True edge counts, two coefficient losses and 16 graph scores per draw. |
| `structure.csv` | Four means for each method, graph and sample size, in 60 rows. |
| `floss.csv` | Two mean losses for each graph and sample size, in 15 rows. |

To inspect the first chain fit and recompute its scores in R, use

```r
source("simulation/model.R")
fits <- readRDS("generated/simulation/estimates.rds")
score_fit(fits[["chain/1000/1"]])
```
