# Quickstart

Commands assume a shell at the repository root. Python 3.10 is the reference version used by the [CI workflow](../.github/workflows/research-checks.yml).

## Reproduce the small-ball result

The first experiment uses only the Python standard library.

```sh
python3.10 experiments/curved_ball_entropy_filter.py
```

The control uses the nonuniform profile $f(z)=\cos(qz)-1$ at $q=0.8$. For each reference radius $r$, the area is varied while the ball's physical volume is held fixed. The script prints the first-order area response $\delta A/r^4$, the entropy mismatch $R_{\mathrm{UV}}/(\eta_0 r^4)$, and the ratio $R_{\mathrm{UV}}/(\eta_0\delta A)$. As $r$ decreases, the first two response columns approach $4\pi q^2/15$ and $-4\pi q^2/3$, respectively. The ratio approaches $-5$. These limits apply to the specified bond-entropy profile. [Conditional Einstein response](roadmap/01_theory_foundations.md)

## Install experiment dependencies

```sh
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The experiments run directly from the checkout. The [technical record](technical_readme.md#research-and-reproduction) lists commands for the ADM, collar, clock, and other benchmarks.

### Regenerate the figure

Plotting uses Matplotlib in the same virtual environment.

```sh
python -m pip install matplotlib==3.9.4
python experiments/curved_ball_entropy_filter.py --plot docs/assets/curved-ball-response.png
```

### Run regression checks

```sh
python -m pip install -r requirements-test.txt
python -m pytest tests/test_ball_windows.py tests/test_roadmap_links.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -m 'not slow'
```

For the multiprecision and other longer controls, run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -m slow`. CI runs the regular suite on pushes and pull requests, and also runs the slow suite on the schedule and on manual dispatch. [Workflow](../.github/workflows/research-checks.yml)
