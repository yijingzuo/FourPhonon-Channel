#!/usr/bin/env python3
"""Validate and compare v0.2.0 A/O scattering channel schemes (branch, top3, eig_soft).

Reads FourPhonon-Channel v0.2.0 output directories without any hardcoded cluster
or dataset paths, checks mode-by-mode closure against upstream ``BTE.w_3ph`` and
``BTE.w_4ph`` totals, parses ``BTE.acoustic_weights_audit`` when present, and
optionally compares two states (e.g., 0 GPa vs 5 GPa).
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Tuple

import numpy as np

from .channel_io import ATOL, CHANNELS, RTOL

SCHEMES: Tuple[Tuple[str, str], ...] = (
    ("branch", ""),
    ("top3", "top3_"),
    ("eig_soft", "eig_"),
)


def _load_rate_column(path: Path) -> np.ndarray:
    arr = np.loadtxt(path, ndmin=2)
    return arr[:, -1].astype(float)


def parse_acoustic_weights_audit(run_dir: Path) -> Optional[Dict[str, str]]:
    """Locate and parse ``BTE.acoustic_weights_audit`` in *run_dir* or its parent."""
    for candidate in (run_dir / "BTE.acoustic_weights_audit", run_dir.parent / "BTE.acoustic_weights_audit"):
        if candidate.is_file():
            parsed: Dict[str, str] = {}
            for raw in candidate.read_text(encoding="utf-8", errors="replace").splitlines():
                line = raw.strip()
                if not line:
                    continue
                parts = line.split(None, 1)
                if len(parts) == 2:
                    parsed[parts[0]] = parts[1].strip()
            return parsed
    return None


def load_scheme_channels(temp_dir: Path, prefix: str = "") -> Dict[str, Dict[str, np.ndarray]]:
    """Load 3ph and 4ph channel rates for a given scheme prefix (``, ``top3_``, or ``eig_``)."""
    result: Dict[str, Dict[str, np.ndarray]] = {}
    for order, tag in (("3ph", "Scatt3"), ("4ph", "Scatt4")):
        channels: Dict[str, np.ndarray] = {}
        for ch in CHANNELS[order]:
            fpath = temp_dir / f"BTE.{tag}_{prefix}{ch}"
            if not fpath.is_file():
                raise FileNotFoundError(f"Missing channel file: {fpath}")
            channels[ch] = _load_rate_column(fpath)
        result[order] = channels
    return result


def check_closure(
    channels: Mapping[str, np.ndarray],
    upstream_total: np.ndarray,
    atol: float = ATOL,
    rtol: float = RTOL,
) -> Dict[str, float]:
    """Check mode-by-mode closure between summed A/O channels and *upstream_total*."""
    ao_sum = sum(channels.values())
    diff = np.abs(ao_sum - upstream_total)
    scale = np.maximum(np.abs(upstream_total), 1e-12)
    rel = diff / scale
    failed = int(np.count_nonzero(~np.isclose(ao_sum, upstream_total, atol=atol, rtol=rtol)))
    return {
        "max_abs": float(np.max(diff)) if diff.size else 0.0,
        "max_rel": float(np.max(rel)) if rel.size else 0.0,
        "failed": failed,
        "n_modes": int(upstream_total.size),
    }


def summarize_scheme(temp_dir: Path, prefix: str = "") -> Dict[str, float]:
    """Sum all channel scattering rates across modes for a single temperature directory."""
    data = load_scheme_channels(temp_dir, prefix=prefix)
    totals: Dict[str, float] = {}
    grand_total = 0.0
    for order in ("3ph", "4ph"):
        for ch in CHANNELS[order]:
            val = float(np.sum(data[order][ch]))
            totals[ch] = val
            grand_total += val
    totals["Total"] = grand_total
    return totals


def validate_directory(
    temp_dir: Path,
    schemes: Iterable[Tuple[str, str]] = SCHEMES,
    atol: float = ATOL,
    rtol: float = RTOL,
) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Validate closure of all available schemes in *temp_dir* against ``BTE.w_3ph``/``BTE.w_4ph``."""
    totals = {}
    for order, fname in (("3ph", "BTE.w_3ph"), ("4ph", "BTE.w_4ph")):
        fpath = temp_dir / fname
        if fpath.is_file():
            totals[order] = _load_rate_column(fpath)

    report: Dict[str, Dict[str, Dict[str, float]]] = {}
    for name, prefix in schemes:
        first_file = temp_dir / f"BTE.Scatt3_{prefix}AAA"
        if not first_file.is_file():
            continue
        ch_data = load_scheme_channels(temp_dir, prefix=prefix)
        scheme_rep: Dict[str, Dict[str, float]] = {}
        for order in ("3ph", "4ph"):
            if order in totals:
                scheme_rep[order] = check_closure(ch_data[order], totals[order], atol=atol, rtol=rtol)
        report[name] = scheme_rep
    return report


def _print_comparison(dir0: Path, dir1: Path, csv_out: Optional[Path] = None) -> None:
    keys = ["Total"] + list(CHANNELS["3ph"]) + list(CHANNELS["4ph"])
    rows: List[Tuple[str, str, float, float, float, float]] = []
    for name, prefix in SCHEMES:
        if not (dir0 / f"BTE.Scatt3_{prefix}AAA").is_file() or not (dir1 / f"BTE.Scatt3_{prefix}AAA").is_file():
            continue
        s0 = summarize_scheme(dir0, prefix=prefix)
        s1 = summarize_scheme(dir1, prefix=prefix)
        print(f"\nMethod = {name}:")
        for k in keys:
            v0, v1 = s0[k], s1[k]
            diff = v1 - v0
            pct = (diff / v0 * 100.0) if abs(v0) > 1e-12 else float("nan")
            rows.append((name, k, v0, v1, diff, pct))
            print(f"  {k:5s}: ref={v0:10.4f} -> cmp={v1:10.4f} (diff={diff:+10.4f}, {pct:+6.1f}%)")

    if csv_out is not None:
        with csv_out.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(("method", "channel", "sum_ref", "sum_cmp", "diff", "percent_change"))
            writer.writerows(rows)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m fourphonon_channel.eigenvector_validation",
        description="Validate and compare FourPhonon-Channel v0.2.0 A/O schemes (branch, top3, eig_soft).",
    )
    parser.add_argument("temp_dir", type=Path, help="Path to a temperature output directory (e.g., .../T300K).")
    parser.add_argument(
        "--compare",
        type=Path,
        default=None,
        help="Optional second temperature directory (e.g., high-pressure state) for side-by-side comparison.",
    )
    parser.add_argument("--csv", type=Path, default=None, help="Optional CSV output path for comparison table.")
    parser.add_argument("--atol", type=float, default=ATOL, help=f"Absolute closure tolerance (default: {ATOL}).")
    parser.add_argument("--rtol", type=float, default=RTOL, help=f"Relative closure tolerance (default: {RTOL}).")
    args = parser.parse_args(argv)

    audit = parse_acoustic_weights_audit(args.temp_dir)
    if audit:
        print("Acoustic-weight audit:")
        for key, val in audit.items():
            print(f"  {key}: {val}")

    report = validate_directory(args.temp_dir, atol=args.atol, rtol=args.rtol)
    if not report:
        print(f"No BTE.Scatt3_* channel files found in {args.temp_dir}")
        return 1

    ok = True
    for scheme, orders in report.items():
        for order, stats in orders.items():
            status = "PASS" if stats["failed"] == 0 else "FAIL"
            if stats["failed"] != 0:
                ok = False
            print(
                f"[{status}] {scheme:8s} {order}: max_abs={stats['max_abs']:.3e} "
                f"max_rel={stats['max_rel']:.3e} failed={stats['failed']}/{stats['n_modes']}"
            )

    if args.compare is not None:
        _print_comparison(args.temp_dir, args.compare, csv_out=args.csv)

    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
