# CS 2220 PRJ-06 — Quantitative Finance Numerical Methods

Repository: https://github.com/khuedzvkl/cs2220-project-30210264854

This reproducible CS 2220 project implements the assigned quantitative-finance workflow: Markowitz optimization, bond yield-to-maturity, Black-Scholes implied volatility, Treasury-curve interpolation, finite-difference Greeks, and Taylor risk approximations. All required numerical algorithms are custom implementations in `src/`; NumPy is used only as an independent check.

## Reproduce

```bash
python3 -m pip install -r requirements.txt
python3 main.py
python3 dashboard.py
```

- `main.py` regenerates the CSV result tables in `data/` and six 300-DPI figures in `figures/`. Also writes `data/verification_checks.csv` which confirms key computations.
- `dashboard.py` writes the standalone interactive Bokeh file `figures/interactive_option_dashboard.html`.
- The report `report/06_30210264854_Nguyen_Tien_Khue_Final_Report.docx` is already built from reproducible outputs.
- In Jupyter, use **Restart Kernel and Run All** on `notebooks/main_analysis.ipynb`.

## Verification

The generated `data/verification_checks.csv` confirms:

- At market price $1,000, YTM is 5.50000000% (within the stated tolerance).
- Markowitz weights sum to one and produce the 9.5% target return.
- The best central-difference Delta error is below `1e-9`.

## Input assumption

The assignment specifies an eight-asset universe and ten Treasury maturities, but does not provide a numerical covariance matrix or yield observations. `src/model.py` declares clearly labelled synthetic inputs so the project is reproducible. Replace these arrays with instructor-provided data if supplied; no solver logic needs to change.

The brief describes the regularized covariance equation as 12×12 while defining an 8×8 covariance matrix. This repository follows the stated equation `(Sigma + alpha I)x = mu`, which is 8×8 for the assigned eight assets, instead of inventing unassigned assets.

---

## Project Structure

```
/cs2220-project-30210264854/
├── main.py                  # Entry point: runs full pipeline
├── dashboard.py             # Generates interactive Bokeh dashboard
├── requirements.txt         # Python dependencies
├── README.md               # This file
├── .git/                   # Git repository
├── .gitignore              # Git ignore rules
├── .DS_Store              # macOS metadata
│
├── data/                   # Generated CSV result tables
│   ├── verification_checks.csv
│   ├── linear_solver_summary.csv
│   ├── kkt_solver_summary.csv
│   ├── root_finding_summary.csv
│   ├── interpolation_summary.csv
│   ├── differentiation_summary.csv
│   └── treasury_yields.csv
│
├── figures/                # Generated 300-DPI plots (6 figures)
│   ├── fig1_efficient_frontier.png
│   ├── fig2_conditioning.png
│   ├── fig3_implied_volatility.png
│   ├── fig4_yield_curve_interpolation.png
│   ├── fig5_finite_difference_ucurve.png
│   └── fig6_bond_taylor.png
│
├── interactive_option_dashboard.html  # Bokeh interactive dashboard
├── report/
│   └── 06_30210264854_Nguyen_Tien_Khue_Final_Report.docx  # Final report
│
├── src/                    # Custom numerical implementations
│   ├── model.py          # FinanceModel + synthetic_inputs()
│   ├── linear_solvers.py # Gaussian elimination, LU, Jacobi, Gauss-Seidel, SOR
│   ├── root_finders.py   # Bisection, Secant, Newton-Raphson
│   ├── interpolation.py  # Lagrange, Newton divided diff, Chebyshev, natural cubic spline
│   └── differentiation.py # Forward/central/second-order differences
│
└── notebooks/
    └── main_analysis.ipynb  # Jupyter notebook for interactive exploration

## Core Components

### 1. Markowitz Portfolio Optimization
- Constructs an 8×8 KKT system: `[[2Σ, -μ, -1], [μᵀ, 0, 0], [1ᵀ, 0, 0]]`
- Solves using Gaussian elimination, LU factorization, Jacobi, Gauss-Seidel, and SOR (ω=1.1)
- Outputs solver comparison table with residuals, condition numbers, and runtimes
- Generates efficient frontier plot and asset weight breakdown

### 2. Bond YTM Calculation
- Semi-annual coupon bond with F=$1000, coupon=5.5%, 20 periods
- YTM found via Newton-Raphson on bond price function
- Also computes bond duration and convexity for Taylor approximations

### 3. Black-Scholes Option Pricing
- European call option: `S*N(d1) - K*e^(-rT)*N(d2)`
- Supports Delta, Gamma, Vega computation via analytical formulas
- Implied volatility found by inverting the call price function

### 4. Linear Solvers (`src/linear_solvers.py`)
- **Gaussian elimination** with partial pivoting - direct method, O(n³)
- **LU factorization** - decomposes A = LU, then solves via forward/backward substitution
- **Jacobi iteration** - stationary iterative method
- **Gauss-Seidel** - improved stationary iterative, with optional SOR ω parameter
- **SOR (Successive Over-Relaxation)** - accelerates Gauss-Seidel with ω=1.1

### 5. Root Finders (`src/root_finders.py`)
- **Bisection** - guaranteed convergence if bracket contains root, linear convergence
- **Secant** - superlinear convergence, no derivative needed
- **Newton-Raphson** - quadratic convergence, requires derivative

### 6. Interpolation (`src/interpolation.py`)
- **Lagrange interpolation** - polynomial through given nodes
- **Newton divided difference** - same polynomial, different computational form
- **Chebyshev nodes** - optimal node distribution for Runge phenomenon mitigation
- **Natural cubic spline** - piecewise cubic with continuous first/second derivatives, natural boundary conditions (M=0 at ends). Implemented via Thomas algorithm (tridiagonal solver)

### 7. Differentiation (`src/differentiation.py`)
- **Forward difference** O(h) approximation: `(f(x+h) - f(x))/h`
- **Central difference** O(h²) approximation: `(f(x+h) - f(x-h))/(2h)`
- **Second central difference** O(h²) approximation: `(f(x+h) - 2f(x) + f(x-h))/h²`
- **Taylor second-order**: `f + f'·shock + 0.5·f''·shock²`


## Output Files Explained

### Data CSV Files

| File | Contents |
|------|----------|
| `verification_checks.csv` | Key confirms: YTM, KKT weight sum, target return, Delta error |
| `linear_solver_summary.csv` | Solver comparison: residual, condition number, runtime for regularized covariance system |
| `kkt_solver_summary.csv` | KKT system solution quality: weight sum, target return achievement |
| `root_finding_summary.csv` | YTM and implied volatility results for 5 prices × 3 methods + empirical convergence order |
| `interpolation_summary.csv` | Max error, RMS error for 3 node types × 3 degrees × 2 methods |
| `differentiation_summary.csv` | Greeks estimates, optimal step sizes, convergence U-curves |
| `treasury_yields.csv` | Input synthetic yield data |

### Figures (6 plots, 300 DPI)

| Figure | Description |
|--------|-------------|
| `fig1_efficient_frontier.png` | Markowitz efficient frontier + asset weight breakdown |
| `fig2_conditioning.png` | Condition number vs. regularization α + SOR iterations |
| `fig3_implied_volatility.png` | Implied volatility curve across methods at 4 market prices |
| `fig4_yield_curve_interpolation.png` | Comparison of interpolation methods near market nodes + Runge error analysis |
| `fig5_finite_difference_ucurve.png` | Truncation vs round-off error trade-off for Delta and Gamma |
| `fig6_bond_taylor.png` | Bond price Taylor approximations (duration only + duration+convexity) |

### Interactive Dashboard

- `figures/interactive_option_dashboard.html` - Bokeh app showing implied volatility surface across methods and market prices

### Report

- `report/06_30210264854_Nguyen_Tien_Khue_Final_Report.docx` - Complete project report (already generated)

## Running in Jupyter

For interactive exploration, open the notebook:

```bash
jupyter notebook notebooks/main_analysis.ipynb
```

or

```bash
jupyter lab notebooks/main_analysis.ipynb
```

Use **Restart Kernel and Run All** to execute all cells.

## Troubleshooting

### Common Issues

1. **`python` vs `python3`**: This environment requires `python3`. The README uses `python3` consistently.
2. **Singular matrix errors**: If using custom inputs, ensure the covariance matrix `Sigma` is positive definite. The regularization `(Sigma + alpha I)` helps ensure this.
3. **Root-finding non-convergence**: Some problems may require adjusting tolerances or initial guesses. The root-finders include maximum iteration limits and bracket validation.
4. **Interpolation Runge phenomenon**: For high-degree polynomial interpolation (degree > 10), consider using Chebyshev nodes or cubic splines instead.
5. **Bokeh dashboard display**: Ensure Bokeh is installed (`pip install bokeh`) and running `python3 dashboard.py` generates the HTML file.

### Environment Verification

Run `python3 main.py` to verify all components work correctly in your environment. All verification checks should pass with the provided synthetic inputs.

## Project Notes

### Numerical Method Accuracy

- Root-finding methods achieve tolerances of 1e-14 for YTM and implied volatility
- Central difference achieves O(h²) error for Delta; optimal h balances truncation and round-off error
- Natural cubic splines provide smooth interpolation without Runge phenomenon
- Iterative solvers (Gauss-Seidel/SOR) converge in reasonable iterations for well-conditioned systems

### Code Organization

- All numerical algorithms are custom implementations in `src/` - no reliance on SciPy or other numerical libraries for core computations
- NumPy used only for matrix operations and as independent verification check
- Functional API preserved via thin wrappers in `linear_solvers.py` for compatibility with `main.py`

### Reproducibility

- Synthetic inputs are deterministic (fixed seed not set intentionally, but arrays are constant)
- All outputs (CSVs, figures) are generated deterministically from the same inputs
- Report is built from these reproducible outputs
```
```
