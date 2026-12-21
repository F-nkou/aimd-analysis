# aimd-analysis

**Author:** Falonne Nkou
**Repository:** `aimd-analysis`
**Focus:** Modular Python tools for analyzing *ab initio* molecular dynamics (AIMD) simulations at electrochemical/catalytic interfaces, with support for non-orthogonal periodic boundary conditions (Au (111) and cobalt oxide surfaces with electrolyte and glycol oxidation).

## Overview

`aimd-analysis` organizes post-processing routines into reusable Python modules instead of one-off notebook scripts. It is built for reproducible workflows accross local development and HPC/SLURM environments, prioritizing clear geometry handling, consistent tabular exports, and incremental expansion.

## Repository Structure

```text
aimd-analysis/
|––– .gitignore
|––– LICENSE
|––– README.md
|––– src/
     |–––__init__.py # Package initialization
     |––– geometry.py # Non-orthogonal PBC distances and cell helpers
     |––– species.py # Frame-wise species classification
     |––– rdf.py # Radial distribution functions and cumulative coordination numbers
     |––– io.py #Standardized CSV export (pathlib + pandas)
     |––– xyz_pbc.py # XYZ trajectory and PBC utilities for visualization software like OVITO.
```
## Conventions & Notes

- **Box convention:** `[a, b, c, alpha, beta, gamma]` (lengths in Å, angles in degrees).
- **Large files:** Raw trajectories (`.xyz`, `.xtc`, `.dcd`), cache folders, and bulk CSV outputs are ignored via `.gitignore`.
- **Stack:** Python, MDAnalysis, Numpy, SciPy, pandas, and matplotlib.

## Roadmap

- Twin-axis RDF and coordination number plotting helpers (src/plotting.py)
- Angular distribution analysis modules
- Minimal usage examples and verification tests

## License

MIT — see `LICENSE`.
