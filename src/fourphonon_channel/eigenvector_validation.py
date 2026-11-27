#!/usr/bin/env python3
"""Run eigenvector-based A/O channel validation (branch-index vs top-3 w_A vs continuous soft w_A)
on all 8 material-pressure states at 300 K using the cloned FourPhonon ShengBTE binary."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path
import numpy as np


ROOT = Path("/project/zuoyijing/data/6candidates")
EXEC = ROOT / "fourphonon_eig_ao_build/ShengBTE"
OUT_ROOT = ROOT / "phonon_property_pressure_compare/eig_ao_runs_300K"

DATASETS = {
    ("CdTe", "0GPa"): ROOT / "CdTe/ALAMODE/4-opt/3-4ph_4th_only/coherent/codex_T100_700_50_4thonly_20260830/4ph_born/T300K",
    ("CdTe", "5GPa"): ROOT / "CdTe/5GPa/ALAMODE/4-opt/3-4ph/coherent/codex_cutoff8p5_T100_700_50_20261125/4ph_born/T300K",
    ("MgTe", "0GPa"): ROOT / "MgTe/ALAMODE/4-opt/3-4ph_4th_only/coherent/codex_T100_700_50_4thonly_20260830/4ph_born/T300K",
    ("MgTe", "5GPa"): ROOT / "MgTe/5GPa/ALAMODE/4-opt/3-4ph/coherent/codex_T100_700_50_20260728_1051/4ph_born/T300K",
    ("Rb2Se", "0GPa"): ROOT / "Rb2Se/ALAMODE/4-opt/3-4ph/coherent/codex_T100_700_50_20260728_1051/4ph_born/T300K",
    ("Rb2Se", "5GPa"): ROOT / "Rb2Se/5Gpa/ALAMODE/4-opt/3-4ph/coherent/codex_T100_700_50_20260728_1051/4ph_born/T300K",
    ("Rb2Te", "0GPa"): ROOT / "Rb2Te/ALAMODE/4-opt/3-4ph/coherent/codex_T100_700_50_20260728_1051/4ph_born/T300K",
    ("Rb2Te", "5GPa"): ROOT / "Rb2Te/5GPa/ALAMODE/4-opt/3-4ph/coherent/codex_T100_700_50_20260728_1051/4ph_born/T300K",
}

INPUT_NAMES = ("CONTROL", "FORCE_CONSTANTS_2ND", "FORCE_CONSTANTS_3RD", "FORCE_CONSTANTS_4TH")


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    procs = []
    for (mat, pres), src in DATASETS.items():
        run_dir = OUT_ROOT / f"{mat}_{pres}"
        run_dir.mkdir(parents=True, exist_ok=True)
        for name in INPUT_NAMES:
            src_f = src / name
            dst_f = run_dir / name
            if not src_f.exists():
                raise FileNotFoundError(src_f)
            if dst_f.exists() or dst_f.is_symlink():
                dst_f.unlink()
            dst_f.symlink_to(src_f)

        log_path = run_dir / "run.log"
        cmd = (
            "source /software/intel/oneapi/2023/mpi/latest/env/vars.sh >/dev/null 2>&1 && "
            "source /software/intel/oneapi/2023/mkl/latest/env/vars.sh >/dev/null 2>&1 && "
            "export LD_LIBRARY_PATH=/project/zuoyijing/software/spglib/lib64:${LD_LIBRARY_PATH:-} && "
            "export I_MPI_FABRICS=shm && "
            f"OMP_NUM_THREADS=1 mpirun -np 4 {EXEC}"
        )
        f_log = log_path.open("w")
        p = subprocess.Popen(
            ["bash", "-c", cmd],
            cwd=run_dir,
            stdout=f_log,
            stderr=subprocess.STDOUT,
        )
        procs.append(((mat, pres), run_dir, p, f_log))
        print(f"Launched {mat} {pres} (pid={p.pid})")

    failed = []
    for (mat, pres), run_dir, p, f_log in procs:
        rc = p.wait()
        f_log.close()
        print(f"Finished {mat} {pres}: rc={rc}")
        if rc != 0:
            failed.append((mat, pres, rc))

    if failed:
        raise SystemExit(f"Failed runs: {failed}")

    print("\n=== ALL 8 RUNS COMPLETED SUCCESSFULLY ===\n")
    # Print audit + side-by-side summary
    ch3 = ["AAA", "AAO", "AOO", "OOO"]
    ch4 = ["AAAA", "AAAO", "AAOO", "AOOO", "OOOO"]
    methods = [("branch", ""), ("top3", "top3_"), ("eig_soft", "eig_")]

    for mat in ["CdTe", "MgTe", "Rb2Se", "Rb2Te"]:
        print(f"================ {mat} ================")
        for pres in ["0GPa", "5GPa"]:
            rdir = OUT_ROOT / f"{mat}_{pres}"
            audit = (rdir / "BTE.acoustic_weights_audit").read_text().strip().splitlines()
            print(f"  [{pres}] " + " | ".join(line.strip() for line in audit))
        for mname, prefix in methods:
            vals = {}
            for pres in ["0GPa", "5GPa"]:
                tdir = OUT_ROOT / f"{mat}_{pres}/T300K"
                tot = 0.0
                d = {}
                for c in ch3:
                    v = float(np.loadtxt(tdir / f"BTE.Scatt3_{prefix}{c}")[:, 4].sum())
                    d[c] = v
                    tot += v
                for c in ch4:
                    v = float(np.loadtxt(tdir / f"BTE.Scatt4_{prefix}{c}")[:, 4].sum())
                    d[c] = v
                    tot += v
                d["Total"] = tot
                vals[pres] = d
            print(f"  Method = {mname}:")
            for k in ["Total"] + ch3 + ch4:
                v0, v5 = vals["0GPa"][k], vals["5GPa"][k]
                pct = ((v5 - v0) / v0 * 100.0) if v0 > 1e-9 else float("nan")
                print(f"    {k:5s}: 0GPa={v0:8.3f} -> 5GPa={v5:8.3f} (diff={v5-v0:+8.3f}, {pct:+6.1f}%)")


if __name__ == "__main__":
    main()
