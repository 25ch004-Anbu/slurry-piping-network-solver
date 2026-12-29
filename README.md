# `H-02` — Non-Newtonian Fluid Pipe Flow, Pump-Curve Matching & Piping Network Solver

![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)
![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)
![Version](https://img.shields.io/badge/version-1.0.0-teal.svg)
![Cost](https://img.shields.io/badge/execution-₹0_open_source-brightgreen.svg)

> **Domain:** CFD & Transport Phenomena | **Tier:** Foundational | **Priority Score:** 8.00/10 (Rank #42)  
> **Contribution Class:** `Standard Implementation` | **Data Provenance:** `deterministic_physics`

## Engineering Problem
Industrial slurries, polymer melts, wastewater sludges, and food pastes are **non-Newtonian** (power-law, Bingham, Herschel-Bulkley); applying Newtonian Darcy-Weisbach/Moody mispredicts pump power and pipeline choking drastically.

## Scope & Implementation Summary
Newtonian Colebrook-White & non-Newtonian Power-Law/Metzner-Reed pipe hydraulics, pump-curve vs system-curve duty-point matcher, and Hardy Cross looped piping network solver.

## Mathematical Model & Governing Equations
- Colebrook-White: $\frac{1}{\sqrt{f_D}} = -2\log_{10}\!\left(\frac{\varepsilon/D}{3.7} + \frac{2.51}{Re\sqrt{f_D}}\right)$
- Metzner-Reed: $Re_{MR} = \frac{D^n v^{2-n} \rho}{K' 8^{n-1}}$
- Hardy Cross loop correction: $\Delta Q = -\frac{\sum h_f}{\sum 2 |h_f / Q|}$

## Verification Plot
![Verification Plot](results/overview.png)



## Quickstart (₹0 Local Reproduction)
```bash
git clone https://github.com/25ch004-Anbu/slurry-piping-network-solver.git
cd slurry-piping-network-solver
python -m pip install -e ".[dev]"
ruff check src tests
pytest -v
python -m slurry_pipe.cli --out-dir results
```

## Repository Layout
```text
slurry-piping-network-solver/
├── src/slurry_pipe/          # Pure typed engineering model & CLI
├── tests/                   # Unit tests, conservation & benchmark checks
├── docs/LIMITATIONS.md      # Honest scope, bounds & upgrade path
├── results/                 # Reproducible summary JSON, report & PNG figure
├── .github/workflows/ci.yml # Automated ruff + pytest CI
├── CITATION.cff
├── LICENSE
└── pyproject.toml
```

## Known Limitations & Honest Scope
See [docs/LIMITATIONS.md](docs/LIMITATIONS.md). All computational results are strictly separated from unperformed physical lab measurements; zero experimental/CFD/GPU data is fabricated.

## References
- Chhabra, R. P., & Richardson, J. F. (2008). *Non-Newtonian Flow and Applied Rheology* (2nd ed.). Butterworth-Heinemann.
- Cross, H. (1936). *Analysis of Flow in Networks of Conduits or Conductors*. Univ. of Illinois Bull. 286.

## Citation
Cite using [`CITATION.cff`](CITATION.cff) — `https://github.com/25ch004-Anbu/slurry-piping-network-solver`.
