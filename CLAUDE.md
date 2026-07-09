# DML1 vs DML2 Simulation Study

## Project Overview

This project implements a comprehensive simulation study comparing DML1 and DML2 estimators using the **Partial Linear IV Model (PLM-IV)** based on:
- Chernozhukov et al. (2018) Section 4.1: IV with many instruments
- Velez (2026): DML1 vs DML2 asymptotic properties, K=n (leave-one-out) optimality

---

## Simulation Summary

| Simulation | Description | n | p | Non-zero π | K values | ML Method | Replications |
|------------|-------------|------|-----|------------|----------|-----------|--------------|
| **1a** | Chernozhukov replication | 1000 | 200 | 6 | 5 | Boosted Trees | 500 |
| **1b** | Chernozhukov with LASSO | 1000 | 200 | 6 | 1, 5, 10 | LASSO | 500 |
| **2** | DML1, small n | 500 | 5 | 3 | 1, 5, 10, n | LASSO | 500 |
| **3** | DML2, small n | 500 | 5 | 3 | 1, 5, 10, n | LASSO | 500 |
| **4** | DML1, large n | 1000 | 5 | 3 | 1, 5, 10, n | LASSO | 500 |
| **5** | DML2, large n | 1000 | 5 | 3 | 1, 5, 10, n | LASSO | 500 |

---

## Common Parameters

- **Model**: PLM-IV: Y = θ₀D + ε, D = g₀(Z) + ν
- **True parameter**: θ₀ = 0
- **Error correlation**: ρ = 0.6 (Cov(ε,ν) = 0.6)
- **Instrument covariance**: Σ_Z = 0.4·I_p + 0.6·ι_p·ι_p'

---

## Data Generating Process

### Simulation 1a & 1b (Chernozhukov Replication)
```
n = 1000, p = 200
π₀ = (0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0, ..., 0)'  # 6 non-zero out of 200
Z ~ N(0_p, 0.4·I_p + 0.6·ι_p·ι_p')
(ε, ν)' ~ N(0₂, Σ), Σ₁₁ = Σ₂₂ = 1, Σ₁₂ = 0.6
```

### Simulations 2 & 3 (n=500, p=5)
```
n = 500, p = 5
π₀ = (0.1, 0.1, 0.1, 0, 0)'  # 3 non-zero out of 5
```

### Simulations 4 & 5 (n=1000, p=5)
```
n = 1000, p = 5
π₀ = (0.1, 0.1, 0.1, 0, 0)'  # 3 non-zero out of 5
```

---

## Metrics

All metrics computed over R replications:

| Metric | Formula | Description |
|--------|---------|-------------|
| **Bias** | **(1/R) Σᵣ \|θ̂ᵣ - θ₀\|** | **Mean Absolute Bias** |
| **Std. Dev.** | √[(1/R) Σᵣ (θ̂ᵣ - θ̄)²] | Standard deviation of estimates |
| **MSE** | (1/R) Σᵣ (θ̂ᵣ - θ₀)² | Mean Squared Error |
| **Coverage** | (1/R) Σᵣ 𝟙(θ₀ ∈ CIᵣ) | 95% CI coverage rate |
| **Median Bias** | median(\|θ̂ᵣ - θ₀\|) | Median Absolute Bias |
| **MAD** | median(\|θ̂ᵣ - median(θ̂)\|) | Median Absolute Deviation |

**IMPORTANT**: Bias is computed as the **mean of the ABSOLUTE bias** from each replication:
```
Bias = (1/R) Σᵣ |θ̂ᵣ - θ₀|
```
This ensures we measure the magnitude of deviations, not signed averages that could cancel out.

---

## Estimators

### DML1 (Average of fold-specific estimates)
```
θ̂⁽¹⁾ = K⁻¹ Σₖ θ̃ₖ

where θ̃ₖ is the IV estimate using fold k's predictions
```

### DML2 (Pooled moment conditions)
```
θ̂⁽²⁾ = [Σₖ Σᵢ∈Iₖ D̂ᵢ(Dᵢ - D̂ᵢ)]⁻¹ [Σₖ Σᵢ∈Iₖ D̂ᵢYᵢ]
```

### Oracle IV
```
Uses true g₀(Z) = Z'π₀ instead of estimated ĝ(Z)
```

---

## Project Structure

```
analysis_replication_JMP/
├── CLAUDE.md                           # This file - project documentation
├── code/
│   └── R/
│       ├── utils/
│       │   ├── dgp_iv.R               # Data generating processes
│       │   ├── dml_estimators.R       # DML1, DML2, Oracle, 2SLS
│       │   └── metrics.R              # Bias (MAB), MSE, Coverage
│       ├── simulation_1_replication.R  # Sim 1a: Chernozhukov (Boosted Trees)
│       ├── simulation_1b_lasso.R       # Sim 1b: Chernozhukov with LASSO, K=1,5,10
│       ├── simulation_2_dml1.R         # Sim 2: DML1, n=500, p=5
│       ├── simulation_3_dml2.R         # Sim 3: DML2, n=500, p=5
│       ├── simulation_4_dml1_n1000.R   # Sim 4: DML1, n=1000, p=5
│       ├── simulation_5_dml2_n1000.R   # Sim 5: DML2, n=1000, p=5
│       ├── generate_additional_plots.R # Plot generation
│       └── run_all_simulations.R       # Master script
└── reports/
    ├── simulation_report.tex           # LaTeX report
    ├── simulation_report.pdf           # Compiled PDF
    └── figures/                        # Generated figures
```

---

## Key Changes from Previous Version

1. **Bias calculation**: Changed from signed mean to **Mean Absolute Bias**
2. **DGP for Simulations 2-5**: π₀ = (0.1, 0.1, 0.1, 0, 0)' — 3 non-zero out of 5
3. **Replications**: Increased from 50 to **500**
4. **New Simulation 1b**: LASSO with K=1, 5, 10 (instead of Boosted Trees)
5. **New Simulations 4 & 5**: n=1000 versions of simulations 2 & 3
6. **Removed**: Figure 5 (DML1 MSE plot - redundant)

---

## Key Theoretical Predictions (Velez 2026)

1. **DML1 bias grows with K**: When Λ ≠ 0, DML1 becomes unstable as K increases
2. **DML2 is stable**: DML2 bias decreases or stays constant with K
3. **K=n optimal for DML2**: Leave-one-out eliminates random-split variability
4. **Efficiency loss from suboptimal K**:
   - K=5: up to 11.8% MSE loss
   - K=10: up to 5.4% MSE loss
   - K=n: 0% loss (optimal)

---

## Expected Results

### Simulation 1a & 1b
- Cross-fitting eliminates overfitting bias
- Methods without cross-fitting (2SLS, no-CF ML) show substantial bias
- LASSO and Boosted Trees should perform similarly with cross-fitting

### Simulations 2 & 4 (DML1)
- Bias grows with K
- K=n leads to instability (large bias, poor coverage)
- Performance improves with larger n (n=1000 vs n=500)

### Simulations 3 & 5 (DML2)
- Bias stable across all K
- K=n works well
- Performance improves with larger n

---

## R Dependencies

```r
library(MASS)       # mvrnorm for DGP
library(glmnet)     # LASSO
library(xgboost)    # Boosted Trees (Simulation 1a only)
```

---

## Running the Simulations

```bash
# Run all simulations with 500 replications
cd /path/to/analysis_replication_JMP
Rscript code/R/run_all_simulations.R 500

# Or run individual simulations
Rscript code/R/simulation_1_replication.R 500
Rscript code/R/simulation_1b_lasso.R 500
Rscript code/R/simulation_2_dml1.R 500
Rscript code/R/simulation_3_dml2.R 500
Rscript code/R/simulation_4_dml1_n1000.R 500
Rscript code/R/simulation_5_dml2_n1000.R 500

# Compile report
cd reports && pdflatex simulation_report.tex && pdflatex simulation_report.tex
```

---

## References

1. Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., & Robins, J. (2018). Double/debiased machine learning for treatment and structural parameters. *The Econometrics Journal*, 21(1), C1-C68.

2. Velez, A. (2026). On the Asymptotic Properties of Debiased Machine Learning Estimators. *Working Paper*, Cornell University.

---

## Session Log

### 2026-02-26 - Initial Implementation
- Created complete DML simulation framework
- Implemented simulations 1, 2, 3
- Generated PDF report with MSE and coverage plots

### 2026-02-26 - Updates
- Changed bias calculation to Mean Absolute Bias
- Modified DGP: 3 non-zero coefficients out of 5
- Increased replications to 500
- Added simulation 1b (LASSO with K=1,5,10)
- Added simulations 4 & 5 (n=1000 versions)
- Removed redundant Figure 5
