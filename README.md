# MatCollect

[![Tests](https://github.com/ItsHaldun/MatCollect/actions/workflows/tests.yml/badge.svg)](https://github.com/ItsHaldun/MatCollect/actions/workflows/tests.yml)

MatCollect is a Streamlit-based application for collecting, analyzing, and visualizing materials science data. It interfaces with materials databases via the OPTIMADE API and the Materials Project, providing a full pipeline from database query to a deduplicated, stability-filtered dataset.

The app can be used online at [matcollect.streamlit.app](https://matcollect.streamlit.app/). If it is asleep, click the button to wake it up; this can take a minute.

## Features

- **Database Search** — query materials databases through OPTIMADE-compliant providers and the Materials Project API, with filtering by chemical system, element count, formation energy, and band gap
- **Duplicate Removal** — detect and remove duplicate entries within and across databases using pymatgen's `StructureMatcher` with configurable tolerances, visualised as a force-directed duplicate network
- **Cross-Database Energy Calibration** — fit per-element offsets from structurally matched compounds to place formation energies from different providers on a single reference scale, with standard errors, RMSE, rank, and condition number reported
- **Stability Analysis** — energy above the convex hull for thermodynamic stability, and Pourbaix decomposition energy for electrochemical stability at a specified pH and potential
- **Structure Visualization** — interactive 3D viewing of any retrieved material

### Pipeline order

Calibration must run **before** the convex hull is built. The hull is constructed from whatever formation energies are present at the time, so calibrating afterwards has no effect on the result.

```
Search → Deduplicate → Calibrate → Energy above hull → Pourbaix
```

## Project Structure

```
MatCollect/
├── app.py
├── Dockerfile
├── compose.yaml
├── pyproject.toml
├── requirements.txt
├── uv.lock
├── zensical.toml
├── LICENSE
├── README.md
├── .github/
│   └── workflows/
├── .streamlit/
│   └── config.toml
├── assets/
│   └── images/
├── docs/                       # built documentation site
├── docs_source/                # documentation source (Zensical markdown)
│   ├── assets/
│   ├── getting-started/
│   ├── guides/
│   └── reference/
├── pages/
│   ├── homepage.py
│   ├── database_search.py
│   ├── duplicate_removal.py
│   └── stability_analysis.py
├── tests/
└── src/
    └── matcollect/
        ├── components/
        │   ├── download.py
        │   ├── optimade_providers.py
        │   ├── session_state.py
        │   ├── sidebar.py
        │   └── value_sliders.py
        └── core/
            ├── database_search/
            │   └── optimade_extractor.py
            ├── duplicate_removal/
            │   ├── duplicate_remover.py
            │   └── workers.py
            ├── stability_analysis/
            │   ├── energy_calibrator.py
            │   ├── e_above_hull_analyzer.py
            │   ├── pourbaix_analyzer.py
            │   └── workers.py
            └── utils/
                ├── misc.py
                ├── modal_ase_viewer.py
                ├── pymatgen_helper.py
                └── summarizer.py
```

`docs/` holds the built documentation site and is generated output, so it is not edited directly. Rebuild it with `zensical build --clean` after editing files in `docs_source/`.

## Requirements

- Python 3.13+
- A **Materials Project API key** for Pourbaix analysis. Search, deduplication, calibration, and hull screening work without one, though the Materials Project is the default source of elemental reference energies for the hull.

## Installation

MatCollect uses [uv](https://docs.astral.sh/uv/) and a committed lockfile (`uv.lock`) that pins every dependency, including sub-dependencies, so all installations resolve to the same environment.

```bash
git clone https://github.com/ergroup/MatCollect.git
cd MatCollect
uv sync --locked
```

For the documentation and container tools, add the `dev` extra:
```bash
uv sync --locked --extra dev
```

A plain `pip install -e .` also works, but it only pins the direct dependencies and resolves the rest at install time.

## Usage

### Local

```bash
uv run matcollect
```

### Docker

```bash
docker compose up
```

### Podman (HPC / rootless environments)

```bash
podman compose up
```

Then open your browser at `http://localhost:8501`.

## Testing

The unit tests in `tests/` use small synthetic structures with analytically known answers and run offline in about 10 seconds. They cover duplicate detection and selection priority, recovery of known per-element calibration offsets, energy above hull, and OPTIMADE attribute parsing.

```bash
uv sync --group test
uv run pytest
```

## Documentation

Full documentation, including API reference for each core class and three worked case studies (solid-state battery cathodes, plasma-facing fusion materials, and low-iridium OER catalysts), is available at https://ergroup.github.io/MatCollect/.

Source files live in `docs_source/`. To rebuild after editing:

```bash
zensical build --clean
```

## Data and reproducibility

The retrieved datasets and the code used to generate the figures in the paper are archived on Zenodo: https://doi.org/10.5281/zenodo.22232954. Exact dependency versions are fixed in `uv.lock`.

## Citation

The paper reference will be added once it is final. Until then, please cite the Zenodo archive: https://doi.org/10.5281/zenodo.22232954.

## License

MIT
