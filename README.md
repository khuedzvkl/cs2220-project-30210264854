# CS 2220 PRJ-06 — Quantitative Finance Numerical Methods

## Repository
[https://github.com/khuedzvkl/cs2220-project-30210264854](https://github.com/khuedzvkl/cs2220-project-30210264854)

---

## Project Overview

This reproducible CS 2220 project implements the complete quantitative-finance workflow for PRJ-06, covering six major numerical methods:

| Component | Description |
|-----------|-------------|
| **Markowitz Optimization** | Mean-variance portfolio optimization with 8-asset universe |
| **Bond YTM** | Yield-to-maturity computation via Newton-Raphson bisection |
| **Black-Scholes Implied Volatility** | Inverse option pricing using three root-finding methods |
| **Yield-Curve Interpolation** | Lagrange, Newton divided-difference, and natural cubic spline interpolation |
| **Finite-Difference Greeks** | Delta, Gamma, duration, and convexity via U-curve analysis |
| **Taylor Risk Approximations** | Bond price re-pricing using first- and second-order Taylor expansions |

All numerical algorithms are custom implementations in `src/`; NumPy is used only as an independent check for verification.

---

## Reproduce

```bash
python -m pip install -r requirements.txt
python main.py
python dashboard.py
```

### Full Pipeline

1. **`python main.py`** — Regenerates all CSV result tables in `data/` and six 300-DPI figures in `figures/`. Also writes `data/verification_checks.csv` which confirms:
   - YTM at P=$1,000 is 5.50000000% (within 1e-12 tolerance)
   - Markowitz weights sum to one and produce the 9.5% target return
   - KKT system solves correctly with weight sum = 1.0 and target return = 9.5%
   - Best central-difference Delta error is below 1e-9

2. **`python dashboard.py`** — Writes the standalone interactive Bokeh file `figures/interactive_option_dashboard.html`.

3. **Notebook** — In Jupyter, use **Restart Kernel and Run All** on `notebooks/main_analysis.ipynb` for an executable entry point.

4. **Report** — The reproducible outputs are used to generate `report/06_30210264854_Nguyen_Tien_Khue_Final_Report.docx`.

### Output Summary

| File | Contents |
|------|----------|
| `data/treasury_yields.csv` | 10 Treasury maturities with zero-yield rates |
| `data/linear_solver_summary.csv` | 5 solver comparisons for regularized covariance (Gaussian elim, LU, Jacobi, Gauss-Seidel, SOR) |
| `data/kkt_solver_summary.csv` | KKT system solutions with weight sums and target returns |
| `data/root_finding_summary.csv` | YTM and implied volatility results for 5 market prices × 4 methods |
| `data/interpolation_summary.csv` | Interpolation error comparisons (Lagrange vs. Newton, 5/8/10 nodes) |
| `data/differentiation_summary.csv` | Greeks, Taylor approximations, and duration/convexity results |
| `data/verification_checks.csv` | Pass/fail validation of all key computations |
| `figures/fig1_efficient_frontier.png` | Markowitz efficient frontier |
| `figures/fig2_conditioning.png` | Condition number vs. regularization α; SOR iterations |
| `figures/fig3_implied_volatility.png` | Implied-volatility curve across methods |
| `figures/fig4_yield_curve_interpolation.png` | Interpolant comparison with natural cubic reference |
| `figures/fig5_finite_difference_ucurve.png` | U-curves for Delta O(h) and Gamma O(h²) convergence |
| `figures/fig6_bond_taylor.png` | Bond price-yield Taylor approximations (±200 bp shocks) |
| `figures/interactive_option_dashboard.html` | Bokeh spot/volatility slider dashboard |

---

## Input Assumptions

- **Eight-asset universe** with synthetic expected returns (`mu`) and covariance matrix (`Sigma`)
- **Ten Treasury maturities** (0.25y to 30y) with observed zero-yield rates
- Model parameters in `src/model.py` are clearly labelled and reproducible
- Replace synthetic inputs with instructor-provided data if supplied; no solver logic needs to change

> **Note:** The assignment describes a regularized covariance equation as 12×12 while defining an 8×8 covariance matrix. This repository follows the stated equation `(Sigma + alpha I)x = mu`, which is 8×8 for the assigned eight assets, instead of inventing unassigned assets.

---

## Project Structure

```
cs2220-project-30210264854/
├── data/                    # Generated CSV result tables
├── figures/                 # Generated plots and dashboard
├── notebooks/               # Jupyter notebook entry point
├── report/                  # Final documentation
├── requirements.txt         # Dependencies: numpy, pandas, matplotlib, bokeh, jupyter
├── main.py                  # End-to-end analysis pipeline
├── dashboard.py             # Bokeh interactive dashboard
├── src/
│   ├── model.py             # FinanceModel with bond pricing, Black-Scholes Greeks
│   ├── linear_solvers.py    # Gaussian elim, LU, Jacobi, Gauss-Seidel, SOR
│   ├── root_finders.py      # Bisection, Secant, Newton-Raphson
│   ├── interpolation.py     # Lagrange, Newton divided-diff, Chebyshev, cubic spline
│   └── differentiation.py   # Forward/central differences, Taylor approximations
└── README.md                # This file
```

---

## Requirements

```bash
python -m pip install -r requirements.txt
```

Packages: `numpy==2.0.2`, `pandas`, `matplotlib`, `bokeh`, `jupyter`

---

## Custom Implementations

All core algorithms are from scratch in `src/`:
- **Linear solvers**: Gaussian elimination with partial pivoting, LU factorization, Jacobi/Gauss-Seidel/SOR iteration
- **Root finding**: Bisection, Secant, Newton-Raphson with optional iteration histories
- **Interpolation**: Lagrange polynomials, Newton divided-differences, Chebyshev nodes, natural cubic splines (Thomas algorithm)
- **Differentiation**: Forward, central, and second-order finite differences
- **Finance**: Bond YTM, Black-Scholes call pricing, Delta/Gamma/Vega analytical formulas

NumPy is used only as an independent verification check, not as the primary solver.
