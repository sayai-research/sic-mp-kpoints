"""Check the stored ZnS mp-18377 inputs and results. Standard library only.

Run from anywhere:  python3 zns/check.py
"""
import csv
import hashlib
import re
from decimal import Decimal
import json
import statistics
from pathlib import Path

BASE = Path(__file__).resolve().parent
RY_TO_MEV = 13605.693122994
NATOMS = 20


def require(condition, message):
    if not condition:
        raise SystemExit("FAIL: " + message)


def check_inputs():
    """Every input uses the MP geometry of task mp-1883602 in the basis (B-A, C-B, A)."""
    ref = json.loads((BASE / "data" / "mp18377.json").read_text())
    a, b, c = ref["cell"]
    cell = [[x - y for x, y in zip(b, a)], [x - y for x, y in zip(c, b)], a]
    require(ref["task"] == "mp-1883602", "MP task")
    require(len(ref["sites"]) == NATOMS, "reference structure size")
    jobs = {
        "k3z3": ("3 3 3", "45", "360"),
        "k3z1": ("3 3 1", "45", "360"),
        "k9z1": ("9 9 1", "45", "360"),
        "k12z1": ("12 12 1", "45", "360"),
        "k12z2": ("12 12 2", "45", "360"),
        "k3z3_e60": ("3 3 3", "60", "480"),
        "k9z1_e60": ("9 9 1", "60", "480"),
        "k15z2": ("15 15 2", "45", "360"),
        "k12z2_e60": ("12 12 2", "60", "480"),
    }
    for job, (mesh, ecutwfc, ecutrho) in jobs.items():
        lines = (BASE / "inputs" / f"{job}.in").read_text().splitlines()
        require(lines[-1] == mesh + " 0 0 0", f"{job}: mesh line")
        require(any(f"ecutwfc={ecutwfc}, ecutrho={ecutrho}," in s for s in lines), f"{job}: cutoff")
        start = lines.index("CELL_PARAMETERS angstrom") + 1
        for row, expected in zip(lines[start:start + 3], cell):
            require(max(abs(float(v) - x) for v, x in zip(row.split(), expected)) < 1e-10, f"{job}: cell")
        start = lines.index("ATOMIC_POSITIONS crystal") + 1
        for site, row in zip(ref["sites"], lines[start:start + NATOMS]):
            element, u, v, w = row.split()
            u, v, w = float(u), float(v), float(w)
            require(element == site["element"], f"{job}: element order")
            back = (w - u, u - v, v)  # back to the original rhombohedral basis
            require(max(abs((x - y + 0.5) % 1 - 0.5) for x, y in zip(back, site["frac"])) < 1e-10, f"{job}: position")
    print(f"inputs: {len(jobs)} files use the MP geometry and the stated meshes and cutoffs")


    return jobs


def check_qe(jobs):
    energy = {}
    with (BASE / "results" / "qe_energies.csv").open() as handle:
        for row in csv.DictReader(handle):
            key = row["platform"], row["job"]
            require(key not in energy and key[1] in jobs, f"unexpected or duplicate {key}")
            mesh, wfc, rho = jobs[key[1]]
            require((row["mesh"], row["ecutwfc_Ry"], row["ecutrho_Ry"]) ==
                    (mesh.replace(" ", "x"), wfc, rho), f"CSV conditions {key}")
            energy[key] = float(row["Ry_cell"])
            if key[0] == "linux":
                log = (BASE / "qe_linux" / (key[1] + ".out")).read_text()
                values = re.findall(r"(?m)^! +total energy += +([-0-9.]+) +Ry", log)
                require(len(values) == 1 and Decimal(values[0]) == Decimal(row["Ry_cell"]),
                        f"excerpt energy {key}")
                require("convergence has been achieved" in log and "JOB DONE." in log,
                        f"excerpt convergence {key}")
    linux_jobs = ("k3z3", "k3z1", "k9z1", "k12z1", "k12z2")
    expected = {("mac", j) for j in jobs} | {("linux", j) for j in linux_jobs}
    require(set(energy) == expected, "platform/job coverage")

    def diff(platform, job, reference):
        return (energy[(platform, job)] - energy[(platform, reference)]) * RY_TO_MEV / NATOMS

    print("QE, fixed MP geometry, energy relative to 12x12x2 (meV/atom)")
    for job in ("k3z3", "k3z1", "k9z1", "k12z1"):
        linux, mac = diff("linux", job, "k12z2"), diff("mac", job, "k12z2")
        print(f"  {job:6s} linux {linux:+.6f}  mac {mac:+.6f}")
        require(abs(linux - mac) < 1e-5, f"{job}: platforms disagree")
    coarse = diff("linux", "k3z3", "k12z2")
    require(40 <= coarse <= 60, "prediction 1 (3x3x3 between +40 and +60)")
    require(abs(diff("linux", "k9z1", "k12z2")) < 1, "prediction 2 (9x9x1 within 1)")
    require(abs(diff("linux", "k12z1", "k12z2")) < 1, "axial check")
    axial = diff("linux", "k3z1", "k3z3")
    print(f"  axial divisions only, 3x3x1 minus 3x3x3: {axial:+.6f}")

    d45 = diff("mac", "k3z3", "k9z1")
    d60 = diff("mac", "k3z3_e60", "k9z1_e60")
    shift = (energy[("mac", "k3z3_e60")] - energy[("mac", "k3z3")]) * RY_TO_MEV / NATOMS
    print("cutoff test on Mac, E(3x3x3) - E(9x9x1) (meV/atom)")
    print(f"  45/360 Ry {d45:.6f}  60/480 Ry {d60:.6f}  change {d60 - d45:+.6f}")
    print(f"  for scale, the 3x3x3 total energy itself moves by {shift:+.3f} between the cutoffs")
    require(abs(d60 - d45) < 0.5, "prediction 3 (cutoff changes the difference by less than 0.5)")

    mesh = diff("mac", "k12z2", "k15z2")
    ref45 = diff("mac", "k3z3", "k12z2")
    ref60 = diff("mac", "k3z3_e60", "k12z2_e60")
    print("further convergence checks on Mac, threshold 0.10 (meV/atom)")
    print(f"  E(12x12x2) - E(15x15x2) at 45/360 Ry: {mesh:+.6f}")
    print(f"  E(3x3x3) - E(12x12x2): 45/360 Ry {ref45:.6f}  60/480 Ry {ref60:.6f}  change {ref60 - ref45:+.6f}")
    require(abs(mesh + 0.001074850) < 1e-8 and abs(ref60 - ref45 - 0.003972862) < 1e-8, "signed changes")
    require(abs(mesh) < 0.10, "mesh check (12x12x2 against 15x15x2 within 0.10)")
    require(abs(ref60 - ref45) < 0.10, "cutoff check (3x3x3 minus 12x12x2 changes by less than 0.10)")
    return coarse


def check_public(coarse):
    with (BASE / "data" / "ZnS65.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    require(len(rows) == 65, "expected 65 ZnS entries")
    require(len({r["mp_id"] for r in rows}) == 65, "duplicate MP ID")
    groups = {}
    for row in rows:
        delta = 1000 * (float(row["mp"]) - float(row["loew"]))
        require(abs(delta - float(row["delta"])) < 1e-7, row["mp_id"] + " delta")
        require(abs(max(float(row[k]) for k in ("dk1","dk2","dk3")) - float(row["dk"])) < 1e-9,
                row["mp_id"] + " grid spacing")
        groups.setdefault(row["mesh"], []).append(float(row["delta"]))
    print("MP GGA minus Loew PBE by MP mesh, uncorrected energies (meV/atom)")
    for mesh, values in sorted(groups.items(), key=lambda item: -len(item[1])):
        print(f"  {mesh:7s} n={len(values):2d}  min {min(values):8.3f}  median {statistics.median(values):8.3f}  max {max(values):8.3f}")
    fine = [float(r["delta"]) for r in rows if float(r["dk"]) < 0.40]
    baseline = statistics.median(fine)
    target = float(next(r for r in rows if r["mp_id"] == "mp-18377")["delta"])
    relative = target - baseline
    require(len(fine) == 54 and abs(baseline + 85.1807076486) < 1e-7, "fine-mesh baseline")
    print(f"  baseline (54 entries with k spacing below 0.40 1/A): {baseline:.3f}")
    print(f"  mp-18377 relative to baseline: {relative:+.3f}   QE 3x3x3 effect: {coarse:+.3f}   difference: {coarse - relative:+.3f}")


if __name__ == "__main__":
    check_public(check_qe(check_inputs()))
    needed = {p.relative_to(BASE).as_posix() for sub in ("inputs","data","results","qe_linux") for p in (BASE/sub).rglob("*") if p.is_file()} | {"upf.sha256"}
    names = [r.split("  ",1)[1] for r in (BASE/"files.sha256").read_text().splitlines()]
    require(len(names)==len(needed)==20 and set(names)==needed, "manifest coverage")
    for line in (BASE / "files.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        target = (BASE / name).resolve()
        require(BASE in target.parents, "unexpected path")
        require(hashlib.sha256(target.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest, name + " checksum")
    print("PASS: ZnS checks completed")
