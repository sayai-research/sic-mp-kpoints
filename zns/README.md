# Second example: ZnS mp-18377

The SiC pattern also appears in a ZnS polytype. **mp-18377** (task mp-1883602, R3m, 20 atoms, a 30-layer rhombohedral polytype) was calculated in MP with a Γ-centered 3×3×3 mesh. With the MP geometry held fixed, Quantum ESPRESSO (QE) gives an energy 51.65 meV/atom higher at 3×3×3 than at 12×12×2. At 9×9×1 the difference relative to 12×12×2 is +0.034 meV/atom.

## Check the stored results

Python 3.9 or later, standard library only.

```bash
python3 zns/check.py
python3 zns/structure.py
```

Expect `PASS: ZnS checks completed`. The first script checks that all nine inputs use the MP geometry, recomputes the QE differences from the stored total energies, checks the five Linux excerpts against the CSV, checks the hashes in `zns/files.sha256` after normalizing CRLF to LF, and summarizes the public data. The second compares the MP and Loew structures.

The broader screening counts, MDR settings and regression below are background information. The underlying files for these checks are not included.

## Fixed-geometry k-point test

Energies are relative to the 12×12×2 mesh, in meV/atom. PBE, fixed occupations, 45/360 Ry, PSLibrary 1.0.0 ultrasoft pseudopotentials. All meshes are Γ-centered and use the same transformed basis (B−A, C−B, A), in which the first two vectors lie in the basal plane. In that basis the uniform 3×3×3 mesh is the same set of k-points as in the original rhombohedral basis.

| Mesh | Linux (QE 6.7MaX) | Mac (QE 7.6) |
|---|---:|---:|
| 3×3×3 | +51.649708 | +51.649708 |
| 3×3×1 | +51.714355 | +51.714355 |
| 9×9×1 | +0.034232 | +0.034232 |
| 12×12×1 | +0.009748 | +0.009748 |

Changing only the number of axial divisions (3×3×1 against 3×3×3) changes the energy by 0.065 meV/atom. Holding the third mesh dimension at 1, E(3×3×1) − E(12×12×1) is +51.705 meV/atom. This is consistent with an effect dominated by in-plane sampling.

The Mac total energies are higher than the Linux ones by the same 1.99×10⁻⁶ Ry in all five runs, so the relative energies agree to the printed precision of the QE output (10⁻⁸ Ry, about 7×10⁻⁶ meV/atom). The two platforms run different QE versions. The origin of the uniform offset was not investigated.

Two predictions were written down before the first run: +40 to +60 meV/atom at 3×3×3, and less than 1 meV/atom in absolute value at 9×9×1. Both held.

A denser mesh was added later on the Mac. E(12×12×2) − E(15×15×2) is −0.001 meV/atom at 45/360 Ry, so the 12×12×2 reference is converged in k at this level. The threshold fixed before the run was 0.10 meV/atom in absolute value.

## Cutoff test

The difference E(3×3×3) − E(9×9×1) was recomputed on the Mac (QE 7.6) at 60/480 Ry. The prediction written down beforehand was a change of less than 0.5 meV/atom.

| Cutoff | E(3×3×3) − E(9×9×1) |
|---|---:|
| 45/360 Ry | 51.615476 |
| 60/480 Ry | 51.624510 |

The change is +0.009 meV/atom. For scale, the total energy of each mesh moves by about −34.4 meV/atom between the two cutoffs.

A second cutoff check uses the 12×12×2 reference directly. Its threshold, fixed before the run, was a change of less than 0.10 meV/atom.

| Cutoff | E(3×3×3) − E(12×12×2) |
|---|---:|
| 45/360 Ry | 51.649708 |
| 60/480 Ry | 51.653681 |

The change is +0.004 meV/atom.

## Public data

[data/ZnS65.csv](data/ZnS65.csv) lists the 65 ZnS entries common to MP and the Loew et al. PBE dataset, with uncorrected MP GGA energies. The MP sulfur correction is not applied. The column `delta` is MP minus Loew in meV/atom.

| MP mesh | Entries | MP − Loew |
|---|---:|---|
| 7×7×1, 7×7×2, 7×7×4 (hexagonal axes) | 51 | median −85.18, 47 entries within −85.25 to −85.10, lowest −86.80 |
| 8×8×8 (cubic) | 1 | −84.77 |
| 5×5×5 (rhombohedral) | 2 | −82.71, −82.66 |
| 4×4×4 (rhombohedral) | 8 | −74.65 to −74.34 |
| 3×3×3 (rhombohedral) | 3 | −34.85 to −34.36 |

Relative to the median of the 54 entries with a k-point spacing below 0.40 Å⁻¹, mp-18377 is +50.82 meV/atom. The QE test gives +51.65. The two numbers come from different comparisons and differ by 0.83 meV/atom.

After mapping both structures onto the MP primitive lattice and aligning the atoms by species, orientation and origin, the largest atomic displacement is 0.0031 Å. The in-plane lattice parameters are 3.8594 Å (MP) and 3.8466 Å (Loew).

[data/all_r_levels.csv](data/all_r_levels.csv) holds the same kind of comparison for all eight compositions that have rhombohedral entries with at least two different meshes.

## Limits

- **Selection after the fact.** ZnS was found in an exploratory look at those eight compositions. The indicator fixed in advance for the broader screen did not show the pattern: the median |MP − Loew| was larger in the coarse group in 30 of 86 compositions. Only the QE predictions above were fixed before the calculations.
- **The Loew energies are a comparison, not a converged reference.** That dataset recalculates the MDR phonon database with PBE and otherwise the MDR settings. For mp-18377 the MDR settings file shows a 60-atom hexagonal cell, a Γ-centered 6×6×1 mesh and a 359.74 eV cutoff. I did not check the Loew input files themselves. The mesh comparison uses differences within one composition.
- **The −85 meV/atom offset is unexplained.** A separate exploratory fit of composition medians to elemental atomic fractions, excluding ZnS, gave a coefficient of about −171 meV for Zn and predicted −88.19 meV/atom for ZnS. This regression is not part of the verification package. A constant composition term cancels in comparisons between ZnS polytypes. Its origin was not identified.
- **QE is not VASP.** The test shows that this structure has a 51.6 meV/atom mesh dependence of the right size and sign. It is not a rerun of the MP calculation, and the QE differences are not corrections to MP energies.
- **Floating-point notices.** QE printed IEEE exception notices at exit on both platforms (INVALID and DIVIDE_BY_ZERO on Linux, also OVERFLOW and UNDERFLOW on Mac). All five shared mesh tests at 45/360 Ry agree across platforms. Only Mac energies are supplied for the 15×15×2 mesh and for 60/480 Ry. I saw these notices in the Mac terminal output. They cannot be verified from the energy table. The source of the notices was not identified.
- One ZnS structure. I did not test other ZnS polytypes in QE.

## Files

| Path | Content |
|---|---|
| [inputs/](inputs) | Nine QE inputs: six meshes at 45/360 Ry and three at 60/480 Ry |
| [results/qe_energies.csv](results/qe_energies.csv) | Total energies in Ry per cell. Mac values were transcribed from terminal output |
| [qe_linux/](qe_linux) | Selected lines from the five Linux outputs, without host details or timestamps |
| [data/mp18377.json](data/mp18377.json), [data/loew18377.json](data/loew18377.json) | The two structures |
| [upf.sha256](upf.sha256) | SHA-256 of the two pseudopotential files, which are not included |

To rerun QE, change into the `zns/` directory, download `Zn.pbe-dnl-rrkjus_psl.1.0.0.UPF` and `S.pbe-n-rrkjus_psl.1.0.0.UPF` from the [QE pseudopotential library](https://pseudopotentials.quantum-espresso.org/), check them against upf.sha256, place them in `pseudo/` next to a `work/` directory, and run for example `mpirun -np 4 pw.x -nk 2 -in inputs/k9z1.in > my-k9z1.out`.

## Sources

MP structures, settings and energies were extracted from the [Matbench Discovery data files](https://doi.org/10.6084/m9.figshare.22715158.v46) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Loew et al. energies and the mp-18377 structure come from [Alexandria](https://alexandria.icams.rub.de/) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)): [pbe.csv](https://alexandria.icams.rub.de/data/phonon_benchmark/pbe.csv) and [mp-18377.yaml.bz2](https://alexandria.icams.rub.de/data/phonon_benchmark/pbe/mp-18377.yaml.bz2). I matched MP IDs, reduced the Loew cell to its primitive cell, and computed the differences shown. The MDR settings were read from the [MDR phonon calculation database](https://mdr.nims.go.jp/collections/8g84ms862?locale=en) (A. Togo, NIMS); no MDR file is included here. Full citations are in the [main README](../README.md). Within this directory, the MIT License covers `check.py` and `structure.py` only.

An AI assistant ran the Linux calculations and prepared the data tables. I reproduced the five shared 45/360 Ry calculations on my Mac. I also ran four additional calculations there, one at 45/360 Ry with a 15×15×2 mesh and three at 60/480 Ry with different meshes.
