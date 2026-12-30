# Output of the meshfree code (Section 8)

These files are the processed output of the meshfree code Curvami
(https://github.com/Ettore-Barbieri/Curvami-Official), build `d6ceb41`, released as Curvami v1.0.1
(DOI: [10.5281/zenodo.24696864](https://doi.org/10.5281/zenodo.24696864)). Each file starts with comment lines
(`#`) that give the run and its parameters.

## The runs

- Square sheet [−1, 1]², 80 × 80 cells, Young's modulus E = 9.6 × 10⁷, ν = 0.3.
- Thickness h = 0.005, so D = Eh³/(12(1 − ν²)) = 1.0989010989; two runs use h = 0.01 (files with `_h0.01`).
- Hinge stiffness k = ξD, with ξ = 1, 10 or 100.
- Three corner supports remove the rigid-body motion; they carry no load.
- The crease is centred and extended from a = 0.025 to 0.5 in steps of 0.025.
- Rest angle θ_r: 0.5° (`t0.5`), or 1°, 2°, 5°, 10°, 20° (`t1` … `t20`) for the range of the linear theory.

## The files

| File | Content |
|---|---|
| `CB_n80_t0.5_xi10_a{0.1,0.3,0.5}_field.csv` | Displacements `x, y, u, v, w` at the cell-centre Gauss points (Figures 13 and 14). |
| `CB_n80_t0.5_GD_table.csv` | Fold energy release rate per tip from the code: domain integral on rings ρ₁ < ρ < ρ₂ around each tip (`_s`: analytic weight q; `_r`: interpolated weight), and the energy route (`energy`). Figure 15 and Table 4 use `_s`. |
| `CB_n80_t*_xi*_energy.csv` | Energies at every step: stored energy `Pi` (= U in the paper), bending, membrane and hinge parts (Table 5). |
| `CB_n80_t*_xi*_a{0.1,0.3,0.5}_theta.csv` | Fold angle at the crease Gauss points (Table 5). |
| `CB_n80_t0.5_xi{1,10,100}_energy.csv`, `..._a0.3_theta.csv` | The 0.5° runs: small-angle baseline of Table 5. |
| `CB_n80_t0.5_xi{10,100}_ext_energy.csv`, `..._ext_GD_table.csv` | The crease extended to a = 0.65, past the crossing G_f = 0 (Section 7.6). |
| `CB_n120_t0.5_xi100_energy.csv`, `..._GD_table.csv` | xi = 100 on a 120 × 120 grid, a up to 0.4 (Section 8.3). |
| `CB_n80_t0.5_GD_split.csv` | Membrane, bending and hinge parts of the domain integral (form `_s`), per ring and tip (Section 8.3). |

## Changes in version 1.0.1 of this repository

Version 1.0.0 held the output of Curvami v1.0.0 (build `e573443`). In that build, mesh round-off of order
1e-12 decided on which side of the crease some nodes on the crease row and at the tips were placed, differently from
step to step. Curvami v1.0.1 places every such node on the same side. All runs were repeated with v1.0.1, using
the same inputs; the files here are the new output.

- Fold energy release rate from the domain integral at xi = 100 and a = 0.4 (Table 4 of the published paper): 1.13 times the
  finite-sheet value, previously 1.53.
- The domain integral now agrees with the energy route to a few per cent.
- At xi = 1 the results change by less than 1 %.

## Changes in version 1.1.0 of this repository

Version 1.1.0 holds the data of the published paper. It adds the runs and scripts behind the new results of the revision:
the 0.5° baseline of Table 5, the extended runs past the crossing, the 120 × 120 run at xi = 100, the split of
the domain integral, and the scripts `amplification.py` (Table 3), `crossing_convergence.py`, `code_crossings.py`
and `gd_split_summary.py`. The data of version 1.0.1 are unchanged. Table numbers here refer to the published paper.
