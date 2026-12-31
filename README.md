# Quantum Information Emergent Gravity (QIEG)

Can one microscopic quantum model account for spacetime geometry, regional entropy, and gravitational dynamics? QIEG tests that question with analytic calculations and reproducible numerical experiments. The small-ball analysis recovers a linearized Einstein response under stated entropy assumptions. A bond model with an area law fails the response test, and a microscopic derivation remains open.

## Run the first experiment

Run this command from the repository root with Python 3.10.

```sh
python3.10 experiments/curved_ball_entropy_filter.py
```

The experiment computes the area variation at fixed physical volume for a series of smaller reference balls. The area response and normalized entropy mismatch both scale as the fourth power of the radius. Their ratio approaches −5. [Experiment](experiments/curved_ball_entropy_filter.py) · [Derivation](docs/roadmap/01_theory_foundations.md#small-ball-numerical-control)

![Fixed-volume ball benchmark. The scaled area response and the entropy-to-area response ratio approach their analytic small-ball limits.](docs/assets/curved-ball-response.png)

## Explore the project

The current vacuum benchmark reconstructs strongly conserved momentum on two grids. The reconstruction recovers the master displacement rate and isolates a later ADM displacement condition. [Latest benchmark](docs/roadmap/02c_adm_constraint_closure.md#strong-momentum-reconstruction-on-the-admitted-adm-charts)

- [Quickstart](docs/quickstart.md) for setup, the plot, and regression checks
- [Research overview](docs/roadmap/00_overview.md) and [current roadmap](roadmap.md)
- [Detailed results and open questions](docs/technical_readme.md) and [manuscript draft](docs/area_response_filter_draft.md)
- [Contribution guide](CONTRIBUTING.md) and [CI workflow](.github/workflows/research-checks.yml)
