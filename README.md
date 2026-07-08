# replication-CGJN_2027_ClusterManyCovs

Replication files for the simulation results in Cattaneo, Gong, Jansson, and Newey, "Cluster Robust Inference in Linear Regression Models with Many Covariates".

## Scripts

- `CGJN_2026_ManyCovsCluster--simuls.R`: runs the Monte Carlo simulations and writes compressed raw replication-level chunks to `output/raw/` and a manifest to `output/raw_manifest.csv`.
- `CGJN_2026_ManyCovsCluster--simuls--tables.R`: reads `output/raw_manifest.csv`, aggregates the raw chunks into `output/simulation_summary.csv`, and creates paper-ready LaTeX tabular files in `tables/`.
- `CGJN_2026_ManyCovsCluster--simuls--figures.R`: reads `output/simulation_summary.csv` and creates standalone PDF figures in `figures/`.

The local `output/`, `tables/`, and `figures/` folders are intentionally ignored by Git. Raw simulation output is split by design as `output/raw/DGPxx_Kyyy.csv.gz`, which makes long runs easier to resume and avoids one very large CSV file.

## Final Simulation Configuration

The default simulation driver uses the paper configuration: `S = 5000`, `n = 600`, cluster size `6`, nuisance-regressor grid `K_n = 0, 20, ..., 240`, Gaussian errors, and both HC and CR estimator families, including the Hadamard estimators.

A typical run is:

```r
Rscript CGJN_2026_ManyCovsCluster--simuls.R --cores=12
Rscript CGJN_2026_ManyCovsCluster--simuls--tables.R
Rscript CGJN_2026_ManyCovsCluster--simuls--figures.R
```

For a small test run, use a smaller replication count and turn off the Hadamard estimators:

```r
Rscript CGJN_2026_ManyCovsCluster--simuls.R --S=10 --K=0,20 --include-hadamard=false
```
