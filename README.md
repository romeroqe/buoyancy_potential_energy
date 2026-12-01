# Buoyancy Potential Energy

<a href="https://github.com/moreles86/buoyancy_potential_energy"><img src="https://shields.io/github/v/release/moreles86/buoyancy_potential_energy" alt="Release"></a>
<a href="https://github.com/moreles86/buoyancy_potential_energy/blob/main/LICENSE"><img src="https://shields.io/github/license/moreles86/buoyancy_potential_energy" alt="License"></a>
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14911394.svg)](https://doi.org/10.5281/zenodo.14911394)

Script in Matlab and Python that quantifies the buoyancy potential energy required for a water parcel in hydrostatic equilibrium to be vertically displaced from a specific reference height. Input data and a demonstration for reproducing the figures in the manuscript are included.

## Python installation

```sh
python -m pip install buoyancy-potential-energy
```

```python
from buoyancy_potential_energy import barrier_layer_insulation
from buoyancy_potential_energy.plotting import plot_bli
```

In `barrier_layer_insulation`, use `reference_depth` to change the reference depth (default 10 m)
or `min_blt` to change the minimum barrier layer thickness (default 5 m).

## Demo
The demonstrations are Jupyter notebooks in the [`demo/`](demo/) folder. To run them:

1. Go to the `demo/` folder and open any of the notebooks listed below.
2. Run the cells in order with `demo/` as the working directory so the notebooks can find the input profiles in `data/`.

Notebooks:

- [`demo/demo1.ipynb`](demo/demo1.ipynb): profiles of barrier layers in the Pacific and Southern Oceans. Reproduces the figure of the manuscript and shows BPE and BLI per unit mass (`per_mass=True`).
- [`demo/demo2.ipynb`](demo/demo2.ipynb): accurate (TEOS-10) vs. approximate (σ₀-based, `approx=True`) BPE formulations for the same barrier layer profile.
- [`demo/demo3.ipynb`](demo/demo3.ipynb): processing several `.nc` files at once and customizing the figures with `plot_bli` (passing results directly, `nrows`/`ncols` layout and `figsize`).

The input profiles used by the notebooks are in [`demo/data/`](demo/data/).

## How to cite

> [!IMPORTANT]
> _If you use this repo, please include a reference to the following:_
> 
> Moreles, E., Romero, E., and Martínez-López, B: Beyond thickness: A global energy-based assessment of barrier layer
insulation, Journal of Geophysical Research: Oceans, 131, e2026JC024615. doi: [10.1029/2026JC024615](https://doi.org/10.1029/2026JC024615), 2026.
> 

## Data acknowledgment
- Argo data were collected and made freely available by the International Argo Program and the national programs that contribute to it. ([http://www.argo.ucsd.edu](http://www.argo.ucsd.edu), [http://argo.jcommops.org](http://argo.jcommops.org)). The Argo Program is part of the Global Ocean Observing System.

## License
  
<a rel="license" href="https://www.gnu.org/licenses/gpl-3.0.html">  <img alt="GNU General Public License v3.0" style="border-width:0" src="https://www.gnu.org/graphics/gplv3-88x31.png" /></a><br />This work is licensed under the <a rel="license" href="https://www.gnu.org/licenses/gpl-3.0.html">GNU General Public License v3.0</a>.
