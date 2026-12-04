# CS 2220 Project 30210264854

Repository: https://github.com/khuedzvkl/cs2220-project-30210264854

Reproducible solution for PRJ-06: bond YTM, Black-Scholes implied volatility, Markowitz portfolio optimization, yield-curve interpolation, numerical Greeks, and Taylor repricing.

## Run

```bash
python -m pip install -r requirements.txt
python main.py
python dashboard.py
```

`main.py` regenerates all CSV results in `data/` and six 300-DPI images in `figures/`. `dashboard.py` produces `figures/interactive_option_dashboard.html`.

## Important input note

The brief specifies the numerical methods and mandatory financial parameters but does not provide a numerical 8x8 covariance matrix or the ten Treasury rates. The project therefore declares a reproducible synthetic covariance matrix and yield curve in `src/model.py`. Replace those inputs with the instructor's data if supplied.

## Verification

* At market price $1,000, YTM = 5.50000000%.
* Markowitz weights sum to 1 and produce target return 9.5%.
* The best central-difference Delta error is below 1e-9.

The repository name required by the brief is `cs2220-project-30210264854`. Replace the GitHub placeholder in the report before submission.
