# CS 2220 PRJ-06 — Quantitative Finance Numerical Methods

Repository: https://github.com/khuedzvkl/cs2220-project-30210264854

This reproducible CS 2220 project implements the assigned quantitative-finance workflow: Markowitz optimization, bond yield-to-maturity, Black-Scholes implied volatility, Treasury-curve interpolation, finite-difference Greeks, and Taylor risk approximations. All required numerical algorithms are custom implementations in `src/`; NumPy is used only as an independent check.

## Reproduce

```bash
python -m pip install -r requirements.txt
python main.py
python dashboard.py
python build_english_report.py
```

- `main.py` regenerates the CSV result tables in `data/` and six 300-DPI figures in `figures/`. Also writes `data/verification_checks.csv` which confirms key computations.
- `dashboard.py` writes the standalone interactive Bokeh file `figures/interactive_option_dashboard.html`.
- The report builder uses those reproducible outputs to create `report/06_30210264854_Nguyen_Tien_Khue_Final_Report.docx`.
- In Jupyter, use **Restart Kernel and Run All** on `notebooks/main_analysis.ipynb`.

## Verification

The generated `data/verification_checks.csv` confirms:

- At market price $1,000, YTM is 5.50000000% (within the stated tolerance).
- Markowitz weights sum to one and produce the 9.5% target return.
- The best central-difference Delta error is below `1e-9`.

## Input assumption

The assignment specifies an eight-asset universe and ten Treasury maturities, but does not provide a numerical covariance matrix or yield observations. `src/model.py` declares clearly labelled synthetic inputs so the project is reproducible. Replace these arrays with instructor-provided data if supplied; no solver logic needs to change.

The brief describes the regularized covariance equation as 12×12 while defining an 8×8 covariance matrix. This repository follows the stated equation `(Sigma + alpha I)x = mu`, which is 8×8 for the assigned eight assets, instead of inventing unassigned assets.
