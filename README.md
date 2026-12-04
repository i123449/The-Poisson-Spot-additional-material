# The Poisson Spot – Additional Material

Supplementary material for the article

> **Predicting and Observing the Poisson Spot: A Simulation-Guided Experiment for the Physics Classroom**
> I. Menchero Recio, J. C. Vallejo, J. M. Seoane – Universidad Rey Juan Carlos

The repository contains the Python scripts used to simulate the Poisson spot and supporting documents for instructors and students.

## Contents

| Folder / file | Description |
|---|---|
| `simulations/poisson_spot_1d_profile.py` | Radial intensity profile obtained by numerical integration of the Huygens-Fresnel integral (Eq. 1 of the article). |
| `simulations/poisson_spot_2d_pattern.py` | Two-dimensional intensity pattern computed with FFT-based Fresnel propagation (LightPipes). |
| `docs/` | PDF documents: article, experimental guide and supplementary results. |
| `requirements.txt` | Python libraries needed to run the scripts. |

## Quick start

1. Install Python 3 (https://www.python.org/downloads/).
2. Download this repository (green **Code** button → **Download ZIP**) and unzip it.
3. Open a terminal in the unzipped folder and install the libraries:
   ```bash
   pip install -r requirements.txt
   ```
4. Run either simulation:
   ```bash
   python simulations/poisson_spot_1d_profile.py
   python simulations/poisson_spot_2d_pattern.py
   ```
   Each script shows the figure and saves it as a PNG in the current folder.

## Exploring the parameters

All the physical inputs are at the top of each script (1D) or in the `PARAMETERS` block (2D). Change one value at a time and predict the result before running it:

| Parameter | Variable | Reference value |
|---|---|---|
| Wavelength λ | `wavelength_nm` / `wavelength` | 635 nm |
| Object radius R | `R_mm` / `d/2` | 2 mm |
| Propagation distance z | `z_m` / `z` | 1 m |
| Beam width σ | `sigma_m` / `w0` | 1.5 cm |
| Grid points (2D only) | `N` | ≥ 500 |

The Fresnel number $N_F = R^2/(\lambda z)$ is printed by the 1D script; the spot is clearly visible for $N_F \approx 1$–$10$.

## Validity of the model

The simulations rely on the scalar, paraxial Fresnel approximation. Results are physically meaningful only when

- λ ≪ R ≪ z (physical limits), and
- N ≥ 500, L ≫ σ, L ≫ √(λz) (numerical limits of the 2D script, where L is `size`).

See Sec. VII of the article for examples of what happens when these conditions are broken.

## Contact

Juan C. Vallejo – juancarlos.vallejo@urjc.es
