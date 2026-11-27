"""Unit tests for v0.2.0 eigenvector_validation helpers."""

from __future__ import annotations

from pathlib import Path
import numpy as np

from fourphonon_channel.eigenvector_validation import (
    parse_acoustic_weights_audit,
    summarize_scheme,
    validate_directory,
)


def _write_channel_file(path: Path, rates: np.ndarray) -> None:
    rows = []
    for idx, val in enumerate(rates, start=1):
        rows.append(f"{idx:10d}{1:10d}{idx:10d}{1.0 * idx:24.14e}{val:24.14e}")
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")


def test_eigenvector_validation_closure_and_audit(tmp_path: Path) -> None:
    run_root = tmp_path / "run_0GPa"
    tdir = run_root / "T300K"
    tdir.mkdir(parents=True)

    (run_root / "BTE.acoustic_weights_audit").write_text(
        "gauge_L_ge4_neg_pos_zero 0.12 0.85 0.90\n"
        "selected_gauge_sign -1.0\n"
        "max_norm_err 1.11e-16\n"
        "max_sum_wA_minus_3 2.22e-16\n",
        encoding="utf-8",
    )

    # Synthetic soft-weight multinomial 3ph/4ph rates that close identically
    g3 = np.array([1.2, 0.8, 0.5])
    a1, a2, a3 = 0.85, 0.40, 0.25
    o1, o2, o3 = 1.0 - a1, 1.0 - a2, 1.0 - a3
    w3 = {
        "AAA": g3 * (a1 * a2 * a3),
        "AAO": g3 * (a1 * a2 * o3 + a1 * o2 * a3 + o1 * a2 * a3),
        "AOO": g3 * (a1 * o2 * o3 + o1 * a2 * o3 + o1 * o2 * a3),
        "OOO": g3 * (o1 * o2 * o3),
    }

    g4 = np.array([0.3, 0.2, 0.1])
    a4 = 0.60
    o4 = 1.0 - a4
    w4 = {
        "AAAA": g4 * (a1 * a2 * a3 * a4),
        "AAAO": g4 * (o1 * a2 * a3 * a4 + a1 * o2 * a3 * a4 + a1 * a2 * o3 * a4 + a1 * a2 * a3 * o4),
        "AAOO": g4 * (
            a1 * a2 * o3 * o4 + a1 * o2 * a3 * o4 + a1 * o2 * o3 * a4
            + o1 * a2 * a3 * o4 + o1 * a2 * o3 * a4 + o1 * o2 * a3 * a4
        ),
        "AOOO": g4 * (a1 * o2 * o3 * o4 + o1 * a2 * o3 * o4 + o1 * o2 * a3 * o4 + o1 * o2 * o3 * a4),
        "OOOO": g4 * (o1 * o2 * o3 * o4),
    }

    np.savetxt(tdir / "BTE.w_3ph", np.column_stack([np.array([1.0, 2.0, 3.0]), g3]))
    np.savetxt(tdir / "BTE.w_4ph", np.column_stack([np.array([1.0, 2.0, 3.0]), g4]))
    for ch, arr in w3.items():
        _write_channel_file(tdir / f"BTE.Scatt3_eig_{ch}", arr)
    for ch, arr in w4.items():
        _write_channel_file(tdir / f"BTE.Scatt4_eig_{ch}", arr)

    audit = parse_acoustic_weights_audit(tdir)
    assert audit is not None
    assert audit["selected_gauge_sign"] == "-1.0"

    report = validate_directory(tdir)
    assert "eig_soft" in report
    assert report["eig_soft"]["3ph"]["failed"] == 0
    assert report["eig_soft"]["4ph"]["failed"] == 0
    assert report["eig_soft"]["3ph"]["max_abs"] < 1e-14
    assert report["eig_soft"]["4ph"]["max_abs"] < 1e-14

    summary = summarize_scheme(tdir, prefix="eig_")
    np.testing.assert_allclose(summary["Total"], float(g3.sum() + g4.sum()), atol=1e-14)
