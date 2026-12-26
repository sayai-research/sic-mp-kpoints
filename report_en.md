# Could in-plane k-point sampling explain a 31 meV/atom offset in archived SiC GGA data (mp-624397)?

Are denser VASP results available for mp-624397 or mp-11713? Is an r2SCAN calculation planned for mp-624397? Is the team aware of other long-period polytypes where differences in effective in-plane k-point sampling may affect relative energies?

In database release v2026.09.28, Materials Project lists mp-624397 at 0.032 eV/atom above the hull and attributes its energy to GGA static task mp-1774589. This hull distance is a separate quantity from the stacking contrasts below.

I compared two SiC polytypes with 4H (mp-11714) and 6H (mp-7631). For each target, I subtracted a weighted average of the two reference energies within the same dataset. The weights match the first four stacking correlations. Values are in meV/atom.

| Target | Archived MP GGA | QE with MP meshes | QE 9×9 in plane | QE 12×12 in plane |
|---|---:|---:|---:|---:|
| mp-624397 (33R) | +31.557 | +31.429 | +0.187 | +0.189 |
| mp-11713 (15R) | +2.800 | +2.649 | +0.053 | +0.058 |

The archived GGA meshes are 9×9×3 for 4H, 9×9×2 for 6H, 6×6×6 for 15R and 4×4×4 for rhombohedral mp-624397. My concern is whether the in-plane sampling is consistent across these polytypes. In terms of the shortest real-space superlattice vector implied by the mesh (r_min in [Wisesa et al., 2016](https://doi.org/10.1103/PhysRevB.93.155109)), this is 12.39 Å for mp-624397, compared with 27.85 Å for 4H and 6H.

The 4H and 6H weights are 2/11 and 9/11 for 33R, and 2/5 and 3/5 for 15R. I used Quantum ESPRESSO (QE) with PBE and fixed MP geometries. Changing only the sampling of mp-624397 from 4×4×4 to 9×9×1 lowered its energy by 31.243 meV/atom. This change also shifted the grid to Γ centering. In a separate 15R test starting at 4×4×4, doubling the axial divisions changed the energy by less than 0.001 meV/atom, while doubling both in-plane divisions lowered it by 31.36 meV/atom.

The choice of reference affects apparent model errors. For mp-624397 relative to 4H and 3C, the archived MP values exceed the denser QE values by 31.41 and 31.07 meV/atom, respectively. Four MLIPs evaluated without relaxation were within 4.53 meV/atom of QE in both comparisons. MPtrj frame mp-624397-0-2 matches the energy and atomic coordinates of the archived 4×4×4 relaxation step for mp-624397. I did not assess its effect on model training.

I also tested ZnS mp-18377 (20-atom rhombohedral cell, MP mesh 3×3×3), selected in an exploratory screen. Relative to 12×12×2, the fixed-geometry QE energies were +51.65 meV/atom at 3×3×3 and +0.034 meV/atom at 9×9×1. Raising the wavefunction and charge density cutoffs from 45/360 to 60/480 Ry changed E(3×3×3) − E(12×12×2) by +0.004 meV/atom. At 45/360 Ry, E(12×12×2) − E(15×15×2) was −0.0011 meV/atom.

These tests quantify mesh sensitivity in QE. A VASP check would help establish how much of the archived offset has the same origin.

Inputs, output excerpts, verification scripts and limitations are available in [the repository](https://github.com/sayai-research/sic-mp-kpoints).

An AI assistant ran the initial calculations, checked records and drafted this post. On my Mac, I reproduced the main SiC results, including the predictions from all four MLIPs. I also reproduced the five ZnS mesh tests and ran four additional ZnS calculations.
