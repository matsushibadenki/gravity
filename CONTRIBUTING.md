# Contributing

Start with the [quickstart](docs/quickstart.md) and pick a check from the [current research priorities](roadmap.md#current-research-decision). The [technical record](docs/technical_readme.md) gives the present evidence and open questions for each line of work.

## Propose a research change

Explain which assumption, observable, or numerical error the change tests. Give the expected result and describe what would count against it. For comparisons, state the physical data and regulator held fixed, including the order of limits when applicable.

Include the exact command, Python version, and observed output when reporting a failed reproduction. [Issue tracker](https://github.com/matsushibadenki/gravity/issues)

## Submit a reproducible result

- Include the experiment command, parameters, numerical precision, and the resolution used for each run.
- Report the uncertainty or refinement differences alongside the result. Preserve independent analytic or numerical controls when refactoring.
- Place the derivation and evidence in the relevant [roadmap chapter](roadmap.md#research-index). Update the roadmap status and distinguish the observed finite-resolution behavior from a continuum conclusion.
- Run the affected regression checks and the local-link test using [the documented commands](docs/quickstart.md#run-regression-checks).
