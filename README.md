# Creases in the light of fracture mechanics: code and data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23941164.svg)](https://doi.org/10.5281/zenodo.23941164)

This repository holds the code and data behind the paper

> E. Barbieri, *Creases in the light of fracture mechanics*, Journal of the Mechanics and Physics of Solids 220 (2027) 106979. https://doi.org/10.1016/j.jmps.2026.106979

The paper treats a crease that ends inside a thin sheet with the tools of fracture mechanics. The crease is an elastic hinge with a rest angle, in a linear Kirchhoff plate. The code here computes the analytical solutions of the paper, compares them with a nonlinear meshfree code, and rebuilds every figure and table that contains computed results.

## What is in the repository

| Folder | Content |
|---|---|
| `creasefm/` | A small Python package with the analytical solutions: the Glauert solution for the crease (`glauert.py`) and the finite-sheet correction (`finite_sheet.py`). |
| `scripts/` | One script for each figure or table of the paper. Each script writes the data that the figure reads. |
| `data/curvami/` | The processed output of the meshfree code Curvami, used in Section 8 (see `data/curvami/README.md`). |
| `figures/` | The pgfplots and TikZ sources of the figures, their data (`figures/data/`), and the built PDFs (`figures/standalone/`). |

## From the paper to the scripts

| Paper | Script | Run time |
|---|---|---|
| Figure 6: moment near the tip | `scripts/tip_moment.py` | a few minutes |
| Figure 7 and Table 1: fold angle, fold energy release rate | `scripts/rest_angle.py` | under a minute |
| Table 2: path-independent integral, contour and domain forms | `scripts/checks.py 6 7` | 10–30 minutes |
| Figures 10 and 12: finite sheet, path to the edges and size effect | `scripts/finite_sheet_path.py` | 30–60 minutes |
| Section 7.6: the crossing G_f = 0, convergence with Ritz order and step | `scripts/crossing_convergence.py` | about 10 minutes |
| Figure 11: finite sheet, deflection at four stages | `scripts/finite_sheet_stages.py` | 10–20 minutes |
| Table 3: how the free edges change K_M, P and G_f (amplification factor); also the values at xi = 300 and 1000 quoted in Section 7.7 | `scripts/amplification.py` | about 5 minutes |
| Figures 13 and 14: deflection, theory against the code | `scripts/code_deflection.py` | under a minute |
| Figure 15 and Table 4: fold energy release rate, theory against the code | `scripts/code_release_rate.py` | about a minute |
| Section 7.6: the code's G_f past the crossing, domain integral and energy route | `scripts/code_crossings.py` | seconds |
| Section 8.3: membrane, bending and hinge parts of the code's domain integral | `scripts/gd_split_summary.py` | seconds |
| Table 5: range of the linear theory, with the 0.5° baseline | `scripts/linear_range.py` | under a minute |
| Appendix D, Table D.6: numerical checks | `scripts/checks.py` | 10–30 minutes |

Figures 1–5, 8 and 9 are diagrams. The sources of Figures 3 and 4 are in `figures/`; the others are drawn in the paper source.

## How to run

You need Python 3.10 or newer with NumPy, SciPy, SymPy and Matplotlib:

```
pip install -r requirements.txt
```

Run one script, or all of them:

```
cd scripts
python rest_angle.py
python run_all.py          # everything, about 1-2 hours
```

To rebuild the figure PDFs from `figures/data/` you need a LaTeX installation with pgfplots and the `txfonts` package:

```
./build_figures.sh               # all figures
./build_figures.sh pgf_fs_Gf     # one figure
```

The data in `figures/data/` and the PDFs in `figures/standalone/` are the ones used in the published paper. Running the scripts reproduces them exactly (the images of Figure 6 to within a few pixels).

Version 1.0.1 of this repository replaces the output of the meshfree code with runs of Curvami v1.0.1, which fixes how nodes on the crease are assigned to a side. This changes Figures 13–15 and Tables 3 and 4 of the submitted paper (Tables 4 and 5 of the published one; see `data/curvami/README.md`). Version 1.0.0 matches the submitted paper.

Version 1.1.1 computes K_M directly from the Glauert coefficients in `scripts/amplification.py` (Table 3) and adds check 10 to `scripts/checks.py` (K_M against Eq. 22 in the finite sheet). It also raises the default number of quadrature points in `FiniteSheet.solve` to max(400, 2N): with fewer, the high Glauert modes alias and the sum for K_M does not converge. The stored energy is not affected, and no published number changes.

## Conventions

These follow the paper.

- The crease lies on |x| < a, y = 0, in a plate of bending stiffness D and Poisson's ratio ν.
- The bending moments follow the Timoshenko sign convention: M_xx = −D(w,xx + ν w,yy), M_yy = −D(w,yy + ν w,xx), M_xy = −D(1 − ν) w,xy.
- The fold angle θ(x) is the jump in the slope w,y across the crease. The hinge law is M_yy = −k(θ − θ_r), with k the hinge stiffness per unit length and θ_r the rest angle.
- Λ = D(1 − ν)(3 + ν)/2 is the line stiffness, ℓ_k = Λ/k the origami length, and λ = a/ℓ_k the hinge number.
- U is the stored energy (plate plus hinge), and G_f = −½ dU/da is the fold energy release rate per tip.
- In the finite sheet, |x|, |y| ≤ W, and ξ = kW/D.

## The meshfree code

The nonlinear results of Section 8 come from Curvami, a meshfree code for Kirchhoff–Love plates and shells with creases. Curvami is a separate repository: https://github.com/Ettore-Barbieri/Curvami-Official. The results here come from version 1.0.1 (DOI: [10.5281/zenodo.24696864](https://doi.org/10.5281/zenodo.24696864)).

## How to cite

Please cite the paper:

> E. Barbieri, *Creases in the light of fracture mechanics*, Journal of the Mechanics and Physics of Solids 220 (2027) 106979. https://doi.org/10.1016/j.jmps.2026.106979

To cite this code and data, use the Zenodo DOI of this repository, [10.5281/zenodo.23941164](https://doi.org/10.5281/zenodo.23941164), which always points to the latest version, or the file `CITATION.cff`. Each version also has its own DOI on Zenodo: version 1.0.0 matches the submitted paper, version 1.1.1 ([10.5281/zenodo.24736002](https://doi.org/10.5281/zenodo.24736002)) the published paper.

## Licence

MIT. See `LICENSE`.
