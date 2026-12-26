# SiC polytypes and in-plane k-point sampling

[English report](report_en.md) · [Results](results/summary.csv)

For **mp-624397** (22 atoms), the archived MP GGA stacking contrast is +31.557 meV/atom. In fixed-geometry Quantum ESPRESSO (QE) calculations it falls from +31.429 with the archived mesh to +0.189 with denser sampling. Changing the target mesh alone to 9×9×1 lowers its energy by 31.243 meV/atom. That change also switches from shifted to Γ-centered sampling. The 4³ entry in the independent Loew comparison is **mp-570804**, a different 26-atom polytype.

## Second example: ZnS

The same pattern appears in a second compound. For the ZnS polytype **mp-18377** (20-atom rhombohedral cell, MP mesh 3×3×3), a fixed-geometry QE test gives +51.650 meV/atom at 3×3×3 relative to 12×12×2, and +0.034 meV/atom at 9×9×1. Raising the wavefunction and charge density cutoffs from 45/360 to 60/480 Ry changes E(3×3×3) − E(12×12×2) by +0.004 meV/atom, and E(12×12×2) − E(15×15×2) is −0.0011 meV/atom at 45/360 Ry. Inputs, energies, the public-data comparison and the limits of this test are in [zns/](zns/README.md). Check with `python3 zns/check.py`.

## Verify from the repository root

Use Python 3.9 or later. No packages, downloads, model weights, or QE installation are required to check the stored results.

```bash
python3 verify.py
```

Expect the last line to read `PASS: all checks completed`. This reads the stored energies and checks the four result tables. It also compares the MP and Loew tables, checks the first five stacking correlations and checks a stored MPtrj frame against an archived task. It does not retrain models or run DFT. To regenerate the result tables deliberately, use `python3 verify.py --write`.

| Question | Files |
|---|---|
| Which MP tasks and meshes? | [27 archived entries](data/mp27.csv) |
| How does Loew PBE compare? | [19 common entries](data/SiC_Loew19.csv) |
| Which inputs and output excerpts? | [Inputs](qe/inputs), [Mac excerpts](qe/mac.txt), [Linux excerpts](qe/linux.txt), [energy table](results/qe_energies.csv) |
| How were the reported differences obtained? | [Stacking contrasts](results/qe_contrasts.csv), [MLIP values and errors](results/mlip_results.csv), [summary](results/summary.csv) |
| Which models and weights? | [Model sources](mlip/training.csv), [inputs to scoring and SHA256 hashes](data/model_inputs.csv) |

## Grid mapping and signs

E is energy per atom. Use D = E(target) − E(4H) − w [E(6H) − E(4H)], with w = 9/11 for mp-624397 and 3/5 for 15R. The last three integers on each input grid line specify half-grid shifts. The rhombohedral targets are represented in transformed bases, so original shifts 111 become 001. For mp-624397, with the MP primitive vectors a, b, c as stored in [three.json](data/three.json), the QE inputs use a1' = a − c, a2' = b − a and a3' = c. This integer change of basis has determinant 1, so an N×N×N mesh is the same k-point set in either basis. a1' and a2' are the hexagonal in-plane vectors (3.098 Å, 120° apart), so the first two mesh divisions sample the basal plane. The 15R inputs use a cell of the same form. Mesh divisions are comparable in plane, without implying identical k-point sets.

| Target | Archived mesh test | In-plane 9 | In-plane 12 |
|---|---|---|---|
| mp-624397 | coarse 4×4×4 | match 9×9×1 | fine 12×12×2 |
| 15R mp-11713 | mp06 6×6×6 | h5k9 9×9×2 | h5k12 12×12×5 |
| 4H mp-11714 | h4k9 | h4k9 9×9×3 | h4k12 12×12×6 |
| 6H mp-7631 | h6k9 | h6k9 9×9×2 | h6k12 12×12×4 |

The separate 15R test uses mp04 (4×4×4), ax08 (4×4×8) and ab08 (8×8×4). The 4³ starting point is intentionally coarse. The 3C reference mp-8062 uses c3hex, six atoms and 12×12×8. It is excluded from D. QE uses PBE, fixed occupations, 45/360 Ry and 1 Ry = 13605.693122994 meV. To rerun QE, obtain the PBE Efficiency 1.3.0 UPFs from the SSSP source below. Place the two files named in [the manifest](data/SSSP_Si_C.json) in qe/pseudo/ and check their MD5 values. For example, from qe/ run `mkdir -p work` then `mpirun -np 4 pw.x -nk 4 -in inputs/fine.in > my-fine.out` with a fresh output filename.

The two text files contain selected lines from all 14 QE outputs per platform (Linux 6.7MaX and Mac 7.6). They include final energies, convergence, completion, and any reported IEEE flags. The Linux runtime also printed UCX socket warnings. Timestamps, host details, intermediate steps and runtime diagnostics are omitted. For the 15R axial test the change is −0.000558 meV/atom on Linux and −0.000571 on Mac. Both runs include the 3C calculation.

## Effect of the reference on apparent MLIP errors

For each method, I subtracted the energy per atom of 4H or 3C from that of mp-624397. I used fixed geometries and four models (MACE-MPA-0 medium, CHGNet 0.3.0, SevenNet-0 from 11 July 2024 and SevenNet-omat). The table reports the Mac results at the standard inference precision used for each model. QE used 12×12 in-plane sampling. The energy columns are in meV/atom.

| Reference polytype | MP GGA | QE | Reference shift A | Prediction range B | Largest absolute deviation from QE | R = A/B |
|---|---:|---:|---:|---:|---:|---:|
| 4H (mp-11714) | +31.543 | +0.134 | 31.409 | 0.928 | 1.396 | 33.83 |
| 3C (mp-8062) | +30.653 | −0.420 | 31.073 | 3.097 | 4.526 | 10.03 |

A is the absolute difference between the MP and QE relative energies. B is the maximum model prediction minus the minimum. The reference shifts were about 34 and 10 times the prediction ranges of 0.93 and 3.10 meV/atom, respectively. Ratios were calculated before rounding. They depend on the reference polytype and the choice of models. Adding a model can only increase B or leave it unchanged, so R cannot increase for fixed A and positive B.

The reference shift includes differences between the DFT implementations and calculation settings. The comparison does not identify the effect of individual training records or establish a ranking of model accuracy.

Mac model inputs were transcribed from terminal outputs, Linux inputs from saved inference results. The fourth model is SevenNet-omat trained on OMat24 only. The largest deviation above is over the two relative-energy comparisons. D cancels contributions affine in the first four stacking correlations, so its much smaller prediction range should be interpreted separately.

In the ANNNI model with interactions up to third neighbours, the expressions in Table I of [Limpijumnong and Lambrecht](https://arxiv.org/abs/cond-mat/9709191) imply E(15R) = (2/5) E(4H) + (3/5) E(6H) for any values of the interaction parameters. For 33R (mp-624397), `verify.py` independently checks that the 4H and 6H weights of 2/11 and 9/11 reproduce C₁ through C₄, so the weighted average is exact for any energy model affine in those four correlations.

## Optional model inference

Use separate Python 3.12 environments for MACE and for the other models. The two lock files under mlip/ target Apple Silicon. In separate environments use `python -m pip install -r mlip/mace-mac.lock` or `python -m pip install -r mlip/models-mac.lock`. From the repository root, use the corresponding interpreter with the commands below. Weights are not included. Use only the official model files.

```bash
python mlip/predict.py mace
python mlip/predict.py chgnet
python mlip/predict.py sevenn
python mlip/predict.py omat /path/to/checkpoint_sevennet_omat.pth
```

[SevenNet-omat checkpoint](https://github.com/MDIL-SNU/SevenNet/releases/download/v0.11.0.cp/checkpoint_sevennet_omat.pth). MACE can take a local path as a second argument. Predictions use the MP structures in three.json and the six-atom representation in c3hex.json derived from entry.json. CPU numerical differences at default precision can affect the last digits.

## Code and data licenses

The [MIT License](LICENSE) applies only to the original code in `verify.py`, `mlip/predict.py`, `data/bench.py`, `zns/check.py` and `zns/structure.py`. It does not cover the reports or data.

The MP entries, task records and MPtrj frame were extracted from Janosh Riebesell's [Matbench Discovery data files](https://doi.org/10.6084/m9.figshare.22715158.v46), distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I selected SiC and ZnS records and fields, retained one extended XYZ frame (mp-624397-0-2), prepared model inputs and calculated relative energies. File links appear below.

The original [Materials Project Trajectory (MPtrj) dataset](https://figshare.com/articles/dataset/23713842) by Bowen Deng (2023) lists the [MIT License](https://opensource.org/license/mit). The MIT permission and warranty terms in [LICENSE](LICENSE) are also reproduced for this upstream notice. The project copyright line applies only to the scripts named above.

## Related reports

In a [2019 Materials Project discussion](https://matsci.org/t/how-to-exclude-poorly-converged-calculations/2523) about Cs and Eu, the MP team emphasized that relative energies depend on consistent sampling across the entries being compared. A similar issue arises even with multiple k-points in each direction. The archived static calculations examined here used 4×4×4 for SiC mp-624397 and 3×3×3 for ZnS mp-18377.

[Srour et al.](https://arxiv.org/abs/1609.06774) examined GaSe polytypes and found that integration errors cancelled less readily when comparing rhombohedral γ-GaSe with the hexagonal phases. Here I tested the sensitivity of specific SiC and ZnS entries to the mesh at fixed geometry in Quantum ESPRESSO. A direct VASP check would be needed to quantify the effect in the original calculations.

[Wisesa, McGill and Mueller](https://doi.org/10.1103/PhysRevB.93.155109) relate k-point sampling error to the shortest distance between points of the real-space superlattice, r_min. For the archived meshes, r_min is 12.39 Å for SiC mp-624397 and 11.58 Å for ZnS mp-18377, compared with 27.85 Å for 4H and 6H SiC. [Limpijumnong and Lambrecht](https://arxiv.org/abs/cond-mat/9709191) stressed that polytype energy differences require converged Brillouin-zone integration rather than reliance on error cancellation.

## Sources and attribution

[Materials Project](https://doi.org/10.1063/1.4812323) · [Computed structure entries](https://figshare.com/files/40344436) · [MP tasks](https://figshare.com/files/43350447) · [MPtrj frames](https://figshare.com/files/49034296) · [Loew et al. PBE](https://alexandria.icams.rub.de/data/phonon_benchmark/pbe.csv) · [Matbench Discovery](https://doi.org/10.1038/s42256-025-01055-1).

- B. Deng et al. [CHGNet as a pretrained universal neural network potential for charge-informed atomistic modelling](https://doi.org/10.1038/s42256-023-00716-3). *Nature Machine Intelligence* (2023). Recommended citation for MPtrj.
- Th. Cavignac et al. [AI-Driven expansion and application of the Alexandria database](https://doi.org/10.1088/2515-7639/ae6620). *J. Phys. Mater.* **9**, 025014 (2026).
- A. Loew et al. [Universal machine learning interatomic potentials are ready for phonons](https://doi.org/10.1038/s41524-025-01650-1). *npj Computational Materials* **11**, 178 (2025). [arXiv:2412.16551](https://arxiv.org/abs/2412.16551).

The WBM check uses the stored benchmark.json summary. To rebuild it with data/bench.py, pass the directory containing Figshare files 52080797, 64706751 and 71653870 named by ID with a .gz extension. The script overwrites benchmark.json. This test is limited to the archived data files listed here.

QE: P. Giannozzi et al., J. Phys. Condens. Matter 21, 395502 (2009) and 29, 465901 (2017). The SiC calculations used Si USPP and C PAW from A. Dal Corso, PSlibrary 1.0.0, distributed in [SSSP 1.3.0 PBE Efficiency](https://doi.org/10.24435/materialscloud:f3-ym), G. Prandini et al., Materials Cloud Archive 2023.65, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [SSSP paper](https://doi.org/10.1038/s41524-018-0127-2). Pseudopotential files are not included. Third-party materials retain their original terms.

The 19-row comparison uses selected energies from Loew et al. via [Alexandria](https://alexandria.icams.rub.de/) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). I joined MP IDs, subtracted the 4H energy within each dataset and calculated the difference between the relative energies. The original data were not modified upstream.

An AI assistant ran the initial calculations, checked records and drafted the reports. On my Mac, I reproduced the main SiC results, including the predictions from all four MLIPs. I also reproduced the five ZnS mesh tests and ran four additional ZnS calculations.
