# Buoyancy Potential Energy

<a href="https://github.com/moreles86/buoyancy_potential_energy"><img src="https://shields.io/github/v/release/moreles86/buoyancy_potential_energy" alt="Release"></a>
<a href="https://github.com/moreles86/buoyancy_potential_energy/blob/main/LICENSE"><img src="https://shields.io/github/license/moreles86/buoyancy_potential_energy" alt="License"></a>
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14911394.svg)](https://doi.org/10.5281/zenodo.14911394)

Script in Matlab and Python that quantifies the buoyancy potential energy required for a water parcel in hydrostatic equilibrium to be vertically displaced from a specific reference height. Input data and a demonstration for reproducing the figures in the manuscript are included.

## Demo
The demonstrations are Jupyter notebooks in the [`demo/`](demo/) folder. To run them:

1. Go to the `demo/` folder and open any of the notebooks listed below.
2. Run the cells in order. The notebooks use relative paths (`../scripts/python` for the functions and `data/` for the input profiles), so they must be run with `demo/` as the working directory.

Notebooks:

- [`demo/demo.ipynb`](demo/demo.ipynb): profiles of barrier layers in the Pacific and Southern Oceans. Reproduces the figure of the manuscript and shows BPE and BLI per unit mass (`per_mass=True`).
- [`demo/demo2.ipynb`](demo/demo2.ipynb): accurate (TEOS-10) vs. approximate (σ₀-based, `approx=True`) BPE formulations for the same barrier layer profile.
- [`demo/demo3.ipynb`](demo/demo3.ipynb): processing several `.nc` files at once and customizing the figures with `plot_bli` (passing results directly, `nrows`/`ncols` layout and `figsize`).

The input profiles used by the notebooks are in [`demo/data/`](demo/data/).

## How to cite

> [!IMPORTANT]
> _A scientific publication related to this repository is being reviewed by a journal, for now, you can use the Zenodo reference:_
> 
> moreles86. moreles86/buoyancy_potential_energy: buoyancy_potential_energy (v1.1). Zenodo. [https://doi.org/10.5281/zenodo.14911394](https://doi.org/10.5281/zenodo.14911394), 2025.
> 

## Data acknowledgment
- The Gulf of Mexico data used were obtained from the GOMEX-4 (GOM-04) oceanographic campaign, conducted from November 2 to November 20 aboard the Research Vessel Riviera Maya (NAVIYUC), as part of the CIGoM Project ([https://cigom.org/](https://cigom.org/)).
- Antarctica data were downloaded from [https://slocum-data.marine.rutgers.edu](http://slocum-data.marine.rutgers.edu/erddap/search/advanced.html?page=1&itemsPerPage=1000&searchFor=rutgers&protocol=%28ANY%29&cdm_data_type=%28ANY%29&institution=%28ANY%29&ioos_category=%28ANY%29&keywords=%28ANY%29&long_name=%28ANY%29&standard_name=%28ANY%29&variableName=%28ANY%29&maxLat=-58&minLon=-178&maxLon=359&minLat=-84&minTime=&maxTime=).
- Argo data were collected and made freely available by the International Argo Program and the national programs that contribute to it. ([http://www.argo.ucsd.edu](http://www.argo.ucsd.edu), [http://argo.jcommops.org](http://argo.jcommops.org)). The Argo Program is part of the Global Ocean Observing System.

## License
  
<a rel="license" href="https://www.gnu.org/licenses/gpl-3.0.html">  <img alt="GNU General Public License v3.0" style="border-width:0" src="https://www.gnu.org/graphics/gplv3-88x31.png" /></a><br />This work is licensed under the <a rel="license" href="https://www.gnu.org/licenses/gpl-3.0.html">GNU General Public License v3.0</a>.
