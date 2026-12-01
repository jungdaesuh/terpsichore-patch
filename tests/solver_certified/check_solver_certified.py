#!/usr/bin/env python3
"""End-to-end & parser-contract verification for PAMERA inertia & certified modes.

Exercises standalone tpr_ap.x across QAS3 and axisymmetric_wall fixtures and
audits all generated stdout / fort.16 logs (including those produced by the
Fortran unit/embedding driver) against the exact single-match regex contracts
of fy_table.py, make_parity.py, aq_fast_leg.sh, and check_QAS3_fx_cur_bench_n1.py.
"""

from __future__ import annotations

import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


# Exact patterns from a downstream table parser
FY_NUM = r"([-+]?\d\.\d+E[-+]\d+)"
FY_PAT = {
    "shift": re.compile(rf"EIGENVALUE SHIFT\s+=\s+{FY_NUM}"),
    "iters": re.compile(r"ITERATIONS DONE\s+=\s+(\d+)"),
    "nitmax": re.compile(r"MAX\. NUMBER OF ITERATIONS = (\d+)"),
    "negeig": re.compile(r"NUMBER OF NEGATIVE EIGENVALUES =\s+(\d+)"),
    "rel_res": re.compile(
        rf"RELATIVE EIGEN-RESIDUAL \|AX-LBX\|/\(\|L\|\|BX\|\) =\s+{FY_NUM}"
    ),
    "lam": re.compile(rf"EIGENVALUE FROM WP / WK =\s+{FY_NUM}"),
    "growth": re.compile(rf"GROWTH RATE =\s+{FY_NUM}"),
    "stop": re.compile(
        r"INVERSE ITERATION DID NOT CONVERGE\s+"
        r"ITERATIONS, NONCONVERGED COMPONENTS =\s+(\d+)\s+(\d+)"
    ),
}

# Exact patterns from a downstream parity parser
MP_FLOAT = r"([-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?)"
MP_PAT = {
    "eig": re.compile(r"EIGENVALUE FROM WP / WK =\s*" + MP_FLOAT),
    "growth": re.compile(r"GROWTH RATE =\s*" + MP_FLOAT),
    "relres": re.compile(
        r"RELATIVE EIGEN-RESIDUAL \|AX-LBX\|/\(\|L\|\|BX\|\) =\s*" + MP_FLOAT
    ),
    "bwd": re.compile(r"NORMALIZED GENERALIZED EIGEN-RESIDUAL =\s*" + MP_FLOAT),
    "negeig": re.compile(r"NUMBER OF NEGATIVE EIGENVALUES =\s*(\d+)"),
    "alam6": re.compile(r"EIGENVALUE FROM NORMALIZATION =\s*" + MP_FLOAT),
    "iters": re.compile(r"ITERATIONS DONE\s*=\s*(\d+)"),
    "iters_nc": re.compile(r"ITERATIONS, NONCONVERGED COMPONENTS =\s*(\d+)"),
    "relres_gate": re.compile(
        r"RELATIVE RESIDUAL, GATE SQRT\(EPSPAM\) =\s*" + MP_FLOAT
    ),
    "nitmax": re.compile(
        r"^\s+\d+\s+(\d+)\s+[-+]?\d*\.\d+E[-+]\d+\s+"
        r"[-+]?\d*\.\d+E[-+]\d+\s+\d+\s+\d+\s*$"
    ),
}

# Exact single-occurrence labels from check_QAS3_fx_cur_bench_n1.py
QAS3_LABELS = (
    "EIGENVALUE SHIFT",
    "RAYLEIGH QUOTIENT",
    "EIGENVALUE FROM NORMALIZATION",
    "MAX. NUMBER OF ITERATIONS",
    "ITERATIONS DONE",
    "NUMBER OF NEGATIVE EIGENVALUES",
    "NUMBER OF NEGATIVE X - PIVOTS",
    "NUMBER OF NEGATIVE Y - PIVOTS",
    "NUMBER OF NON CONVERGED X COMPONENTS",
    "NUMBER OF NON CONVERGED Y COMPONENTS",
    "GROWTH RATE",
)
SEED_RE = re.compile(
    r"PAMERA INITIAL RANDOM SEED =\s*(\d+)\s+"
    r"RANDOM_SEED VECTOR SIZE =\s*(\d+)\s+POLICY = FIXED"
)


def normalized(line: str) -> str:
    return " ".join(line.split())


def assert_single_match_invariants(
    text: str, source_desc: str, expect_v1_compat: bool = False, expect_relgate: bool = False
) -> None:
    """Verify every §1 pattern appears at most once (first match == last match)."""
    for name, pat in FY_PAT.items():
        matches = pat.findall(text)
        if len(matches) > 1:
            raise AssertionError(
                f"{source_desc}: fy_table pattern {name!r} matched {len(matches)} times: {matches}"
            )
    lines = text.splitlines()
    for name, pat in MP_PAT.items():
        line_matches = [m.group(1) for ln in lines if (m := pat.search(ln)) is not None]
        if len(line_matches) > 1:
            raise AssertionError(
                f"{source_desc}: make_parity pattern {name!r} matched {len(line_matches)} lines: {line_matches}"
            )
    for label in QAS3_LABELS:
        vals = []
        for ln in lines:
            if "=" not in ln:
                continue
            left, right = ln.split("=", 1)
            if normalized(left) == label:
                vals.append(right.strip())
        if len(vals) > 1:
            raise AssertionError(
                f"{source_desc}: QAS3 label {label!r} appeared {len(vals)} times: {vals}"
            )
    seed_hits = [ln for ln in lines if SEED_RE.fullmatch(normalized(ln)) is not None]
    if len(seed_hits) > 1:
        raise AssertionError(
            f"{source_desc}: PAMERA INITIAL RANDOM SEED appeared {len(seed_hits)} times"
        )
    v1_count = text.count("TERPS_RADIAL_DERIV=v1_sqrt_s active")
    expected_v1 = 1 if expect_v1_compat else 0
    if v1_count != expected_v1:
        raise AssertionError(
            f"{source_desc}: TERPS_RADIAL_DERIV=v1_sqrt_s active count={v1_count}, expected {expected_v1}"
        )
    rg_count = text.count("COMPAT: TERPS_RELGATE")
    expected_rg = 1 if expect_relgate else 0
    if rg_count != expected_rg:
        raise AssertionError(
            f"{source_desc}: COMPAT: TERPS_RELGATE count={rg_count}, expected {expected_rg}"
        )


def strip_timing_and_wall(text: str) -> list[str]:
    out = []
    for ln in text.splitlines():
        s = ln.lstrip()
        if s.startswith(("Timing in", "Total running time")):
            continue
        if s.startswith("PAMERA CERTIFICATE:"):
            ln = re.sub(r"WALL_S=\S+", "WALL_S=REDACTED", ln)
        out.append(ln)
    return out


def run_case(
    solver: Path,
    case_dir: Path,
    eq_file: Path,
    deck_text: str,
    env_overrides: dict[str, str | None],
) -> tuple[int, str, str]:
    case_dir.mkdir(parents=True, exist_ok=True)
    if not (case_dir / "fort.18").exists():
        (case_dir / "fort.18").symlink_to(eq_file)
    deck_path = case_dir / "input.data"
    deck_path.write_text(deck_text)
    env = os.environ.copy()
    for k in (
        "TERPS_SOLVER_MODE",
        "TERPS_SIGMA_CEIL",
        "TERPS_SIGMA_CEIL_GROWTH",
        "TERPS_ENUM_MAX_ROOTS",
        "TERPS_RADIAL_DERIV",
        "TERPS_RELGATE",
        "MALLOC_PERTURB_",
    ):
        env.pop(k, None)
    for k, v in env_overrides.items():
        if v is not None:
            env[k] = v
    with deck_path.open("r") as stdin_f:
        proc = subprocess.run(
            [str(solver)],
            cwd=case_dir,
            stdin=stdin_f,
            env=env,
            text=True,
            capture_output=True,
            timeout=180,
        )
    (case_dir / "stdout.txt").write_text(proc.stdout)
    (case_dir / "stderr.txt").write_text(proc.stderr)
    f16 = (case_dir / "fort.16").read_text() if (case_dir / "fort.16").exists() else ""
    return proc.returncode, proc.stdout, f16


def mutate_qas3_eig_line(deck_text: str, nitmax: int = 1500, al0: str = "-6.000E-05", eps: str = "1.0000E-04") -> str:
    lines = deck_text.splitlines()
    assert "1   1500  -6.000E-05  1.0000E-04      0" in lines[92], lines[92]
    lines[92] = f"{1:6d}{nitmax:7d}{al0:>12s}{eps:>12s}{0:7d}{0:7d}"
    return "\n".join(lines) + "\n"


def main() -> int:
    if len(sys.argv) != 4:
        print(f"usage: {sys.argv[0]} REPO_ROOT SOLVER_BIN WORK_DIR", file=sys.stderr)
        return 2
    repo_root = Path(sys.argv[1]).resolve()
    solver = Path(sys.argv[2]).resolve()
    work_dir = Path(sys.argv[3]).resolve()

    qas3_deck = (repo_root / "QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data").read_text()
    qas3_eq = (repo_root / "QAS3_fx_benchmark/fort.18").resolve()
    qas3_ref = (repo_root / "tests/QAS3_fx_cur_bench_n1/QAS3_fx_cur_bench_n1.out_reference").resolve()
    qas3_oracle = (repo_root / "tests/QAS3_fx_cur_bench_n1/check_QAS3_fx_cur_bench_n1.py").resolve()

    axisym_deck = (repo_root / "tests/axisymmetric_wall/axisym_wall.data").read_text()
    axisym_eq = (repo_root / "tests/axisymmetric_wall/fort.18").resolve()

    evaluated = 0

    # 0. Audit every fort.16 / case log generated by test_solver_certified.x
    driver_stdout = (work_dir / "fortran_run/driver_stdout.txt").read_text()
    if "EIGENVALUE" in driver_stdout or "PAMERA:" in driver_stdout or "TERPSICHORE COMPAT:" in driver_stdout:
        raise AssertionError(
            f"lscreen_trp=.false. leaked solver output onto unit 6:\n{driver_stdout}"
        )
    f_logs = sorted(work_dir.glob("fortran_run/unit_*_fort.16")) + sorted(
        work_dir.glob("fortran_run/embed_16.case*")
    )
    if len(f_logs) < 12:
        raise AssertionError(f"Expected >=12 Fortran driver logs, found {len(f_logs)}")
    for log_path in f_logs:
        ltxt = log_path.read_text()
        assert_single_match_invariants(ltxt, f"fortran:{log_path.name}")
        for ln in ltxt.splitlines():
            for key in (
                "SIGMA_CEIL=",
                "LAMBDA=",
                "DELTA=",
                "ALAM=",
                "AL0=",
                "lambda=",
                "growth=",
                "relresid=",
                "bracket_lo=",
                "bracket_hi=",
            ):
                if key in ln:
                    for tok in ln.replace("(", " ").replace(")", " ").split():
                        if tok.startswith(key):
                            val = float(tok[len(key) :])
                            if not math.isfinite(val):
                                raise AssertionError(
                                    f"non-finite {tok} in {log_path.name}"
                                )
        evaluated += 1
    print(f"  PASS: audited {len(f_logs)} Fortran unit/embedding logs against §1 single-match regexes")

    # 1. Default / fixed_shift / v1_sqrt_s parity & check_QAS3 oracle
    rc0, out0, f16_0 = run_case(solver, work_dir / "qas3_unset", qas3_eq, qas3_deck, {})
    assert rc0 == 0
    assert_single_match_invariants(out0, "qas3_unset:stdout")
    assert_single_match_invariants(f16_0, "qas3_unset:fort.16")
    oracle_run = subprocess.run(
        [sys.executable, str(qas3_oracle), str(work_dir / "qas3_unset/stdout.txt"), str(qas3_ref)],
        capture_output=True,
        text=True,
    )
    if oracle_run.returncode != 0:
        raise AssertionError(f"QAS3 oracle failed: {oracle_run.stderr}")
    assert "PAMERA INERTIA CHECK: STATUS=LOWER_BOUND_CONSISTENT" in out0
    assert "TERPS_SOLVER_MODE" not in out0

    for mode_alias in ("default", "fixed_shift"):
        rc_a, out_a, f16_a = run_case(
            solver,
            work_dir / f"qas3_{mode_alias}",
            qas3_eq,
            qas3_deck,
            {"TERPS_SOLVER_MODE": mode_alias},
        )
        assert rc_a == 0
        assert_single_match_invariants(out_a, f"qas3_{mode_alias}:stdout")
        assert (work_dir / f"qas3_{mode_alias}/fort.22").read_bytes() == (
            work_dir / "qas3_unset/fort.22"
        ).read_bytes()
        assert (work_dir / f"qas3_{mode_alias}/fort.23").read_bytes() == (
            work_dir / "qas3_unset/fort.23"
        ).read_bytes()
        assert f16_a == f16_0
        evaluated += 1

    rc_v1, out_v1, f16_v1 = run_case(
        solver,
        work_dir / "qas3_v1_sqrt_s",
        qas3_eq,
        qas3_deck,
        {"TERPS_RADIAL_DERIV": "v1_sqrt_s"},
    )
    assert rc_v1 == 0
    assert_single_match_invariants(out_v1, "qas3_v1:stdout", expect_v1_compat=True)
    assert_single_match_invariants(f16_v1, "qas3_v1:fort.16", expect_v1_compat=True)
    evaluated += 1
    print("  PASS: default / fixed_shift / v1_sqrt_s byte-parity & QAS3 oracle")

    # Extract QAS3 WALF from stdout ("AFVEN FREQUENCY SQUARED x MU_0 x MASS DENSITY  = ...")
    m_walf = re.search(r"MASS DENSITY\s*=\s*([-+]?\d\.\d+E[-+]\d+)", out0)
    assert m_walf is not None, "could not parse WALF from QAS3 stdout"
    walf_qas3 = float(m_walf.group(1))
    assert walf_qas3 > 0.0

    # 2. Failure-exit NEGEIG receipts (NITMAX below root, NITMAX above root, EIGRESID gate)
    deck_nit2_lo = mutate_qas3_eig_line(qas3_deck, nitmax=2, al0="-6.000E-05", eps="1.0000E-20")
    rc, out, f16 = run_case(solver, work_dir / "fail_nitmax_lo", qas3_eq, deck_nit2_lo, {})
    assert rc != 0
    for src_name, txt in (("stdout", out), ("fort.16", f16)):
        assert_single_match_invariants(txt, f"fail_nitmax_lo:{src_name}")
        p_shift = txt.index("EIGENVALUE SHIFT")
        p_neg = txt.index("NUMBER OF NEGATIVE EIGENVALUES =")
        p_fail = txt.index("PAMERA: INVERSE ITERATION DID NOT CONVERGE")
        assert p_shift < p_neg < p_fail
        assert int(FY_PAT["negeig"].findall(txt)[0]) == 0
        for forbidden in ("RAYLEIGH QUOTIENT", "PARVEC:", "NORMALIZED GENERALIZED EIGEN-RESIDUAL", "GROWTH RATE ="):
            assert forbidden not in txt
    evaluated += 1

    deck_nit2_hi = mutate_qas3_eig_line(qas3_deck, nitmax=2, al0="-1.000E-05", eps="1.0000E-20")
    rc, out, f16 = run_case(solver, work_dir / "fail_nitmax_hi", qas3_eq, deck_nit2_hi, {})
    assert rc != 0
    assert_single_match_invariants(out, "fail_nitmax_hi:stdout")
    assert_single_match_invariants(f16, "fail_nitmax_hi:fort.16")
    negeig_hi = int(FY_PAT["negeig"].findall(out)[0])
    assert negeig_hi >= 1, f"Expected NEGEIG >= 1 above root, got {negeig_hi}"
    assert out.index("NUMBER OF NEGATIVE EIGENVALUES =") < out.index("PAMERA: INVERSE ITERATION DID NOT CONVERGE")
    evaluated += 1

    rc, out, f16 = run_case(
        solver,
        work_dir / "fail_relgate",
        qas3_eq,
        qas3_deck,
        {"TERPS_RELGATE": "1.0e-15"},
    )
    assert rc != 0
    for src_name, txt in (("stdout", out), ("fort.16", f16)):
        assert_single_match_invariants(txt, f"fail_relgate:{src_name}", expect_relgate=True)
        assert txt.index("NUMBER OF NEGATIVE EIGENVALUES =") < txt.index(
            "PAMERA: RELATIVE EIGEN-RESIDUAL FAILED"
        )
        assert int(FY_PAT["negeig"].findall(txt)[0]) == 0
        for forbidden in ("RAYLEIGH QUOTIENT", "PARVEC:", "NORMALIZED GENERALIZED EIGEN-RESIDUAL", "GROWTH RATE ="):
            assert forbidden not in txt
    evaluated += 1
    print("  PASS: post-factorization failure exits (NITMAX lo/hi & EIGRESID) emit single OUTINERTIA before error")

    # 3. Real QAS3 missed-root & unique-below-shift PAMERA INERTIA CHECK
    deck_unique = mutate_qas3_eig_line(qas3_deck, nitmax=1500, al0="-3.500E-05", eps="1.0000E-08")
    rc, out, f16 = run_case(solver, work_dir / "qas3_unique_below", qas3_eq, deck_unique, {})
    assert rc == 0
    assert_single_match_invariants(out, "qas3_unique_below:stdout")
    if int(FY_PAT["negeig"].findall(out)[0]) == 1 and float(FY_PAT["lam"].findall(out)[0]) < -3.5e-5:
        assert "PAMERA INERTIA CHECK: STATUS=CERTIFIED_UNIQUE_BELOW_SHIFT" in out
    deck_missed = mutate_qas3_eig_line(qas3_deck, nitmax=1500, al0="-1.000E-06", eps="1.0000E-08")
    rc, out, f16 = run_case(solver, work_dir / "qas3_missed_lower", qas3_eq, deck_missed, {})
    assert rc == 0
    assert_single_match_invariants(out, "qas3_missed_lower:stdout")
    assert "PAMERA INERTIA CHECK: STATUS=WARNING_MISSED_LOWER_MODES" in out
    evaluated += 2
    print("  PASS: real QAS3 PAMERA INERTIA CHECK detects WARNING_MISSED_LOWER_MODES at AL0=-1e-6")

    # 4. certified_min from far below, from above root (with TERPS_SIGMA_CEIL_GROWTH), and stable ceiling
    deck_far_below = mutate_qas3_eig_line(qas3_deck, nitmax=1500, al0="-5.000E-02", eps="1.0000E-08")
    rc, out, f16 = run_case(
        solver,
        work_dir / "cert_min_below",
        qas3_eq,
        deck_far_below,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "-1.0e-5"},
    )
    assert rc == 0
    assert_single_match_invariants(out, "cert_min_below:stdout")
    assert_single_match_invariants(f16, "cert_min_below:fort.16")
    assert "TERPSICHORE COMPAT: TERPS_SOLVER_MODE=certified_min active SIGMA_CEIL=-1.00000000E-05" in out
    assert "PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN" in out
    assert "NU(LAMBDA-DELTA)=0 NU(LAMBDA+DELTA)=1" in out
    lam_min = float(FY_PAT["lam"].findall(out)[0])
    assert math.isclose(lam_min, -4.87061836e-5, rel_tol=2e-6)
    assert (work_dir / "cert_min_below/fort.22").stat().st_size > 0
    assert (work_dir / "cert_min_below/fort.23").stat().st_size > 0
    evaluated += 1

    # Same ceiling specified via TERPS_SIGMA_CEIL_GROWTH from shift ABOVE root (AL0 = -1e-6)
    g_test = 5.0e-3
    expected_sig_ceil = -(g_test ** 2) * walf_qas3
    rc, out, f16 = run_case(
        solver,
        work_dir / "cert_min_above_growth",
        qas3_eq,
        deck_missed,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL_GROWTH": "5.0e-3"},
    )
    assert rc == 0
    assert_single_match_invariants(out, "cert_min_above_growth:stdout")
    m_compat = re.search(
        r"TERPSICHORE COMPAT: TERPS_SOLVER_MODE=certified_min active "
        r"SIGMA_CEIL=(\S+) \(growth (\S+)\)",
        out,
    )
    assert m_compat is not None
    assert math.isclose(float(m_compat.group(1)), expected_sig_ceil, rel_tol=1e-5)
    assert math.isclose(float(m_compat.group(2)), g_test, rel_tol=1e-7)
    lam_above = float(FY_PAT["lam"].findall(out)[0])
    assert math.isclose(lam_above, -4.87061836e-5, rel_tol=2e-6)
    assert "PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN" in out
    evaluated += 1

    # Stable above ceiling: converged, NITMAX failure, and EIGRESID failure
    rc, out, f16 = run_case(
        solver,
        work_dir / "cert_stable_conv",
        qas3_eq,
        qas3_deck,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "-1.0e-4"},
    )
    assert rc == 0
    assert_single_match_invariants(out, "cert_stable_conv:stdout")
    assert "PAMERA CERTIFICATE: STATUS=CERTIFIED_STABLE_ABOVE_CEILING" in out
    assert "NU(SIGMA_CEIL)=0" in out
    evaluated += 1

    rc, out, f16 = run_case(
        solver,
        work_dir / "cert_stable_nitmax",
        qas3_eq,
        deck_nit2_lo,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "-1.0e-4"},
    )
    assert rc != 0
    assert_single_match_invariants(out, "cert_stable_nitmax:stdout")
    assert_single_match_invariants(f16, "cert_stable_nitmax:fort.16")
    p_cert = out.index("PAMERA CERTIFICATE: STATUS=CERTIFIED_STABLE_ABOVE_CEILING")
    p_iner = out.index("NUMBER OF NEGATIVE EIGENVALUES =")
    p_fail = out.index("PAMERA: INVERSE ITERATION DID NOT CONVERGE")
    assert p_cert < p_iner < p_fail
    assert "NU(SIGMA_CEIL)=0" in out
    evaluated += 1

    rc, out, f16 = run_case(
        solver,
        work_dir / "cert_stable_relgate",
        qas3_eq,
        qas3_deck,
        {
            "TERPS_SOLVER_MODE": "certified_min",
            "TERPS_SIGMA_CEIL": "-1.0e-4",
            "TERPS_RELGATE": "1.0e-15",
        },
    )
    assert rc != 0
    assert_single_match_invariants(out, "cert_stable_relgate:stdout", expect_relgate=True)
    assert out.index("PAMERA CERTIFICATE: STATUS=CERTIFIED_STABLE_ABOVE_CEILING") < out.index(
        "NUMBER OF NEGATIVE EIGENVALUES ="
    ) < out.index("PAMERA: RELATIVE EIGEN-RESIDUAL FAILED")
    evaluated += 1

    # Axisymmetric tokamak fixture:
    # (a) Full table at AL0=-0.5 has 1 hidden unstable mode at -1.85974737 < -0.5:
    #     fixed_shift converges to +3.22049e-3 and flags WARNING_MISSED_LOWER_MODES,
    #     whereas certified_min expands downward (-0.5 -> -2.0) and certifies -1.85974737!
    rc, out, f16 = run_case(solver, work_dir / "axisym_fixed_missed", axisym_eq, axisym_deck, {})
    assert rc == 0
    assert_single_match_invariants(out, "axisym_fixed_missed:stdout")
    assert "PAMERA INERTIA CHECK: STATUS=WARNING_MISSED_LOWER_MODES" in out
    evaluated += 1

    rc, out, f16 = run_case(
        solver,
        work_dir / "axisym_cert_quadruple",
        axisym_eq,
        axisym_deck,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "-1.0e-5"},
    )
    assert rc == 0
    assert_single_match_invariants(out, "axisym_cert_quadruple:stdout")
    assert "PAMERA CERTIFICATE: STATUS=CERTIFIED_GLOBAL_MIN" in out
    assert "NU(LAMBDA-DELTA)=0 NU(LAMBDA+DELTA)=1 NU(SIGMA_CEIL)=1" in out
    assert math.isclose(float(FY_PAT["lam"].findall(out)[0]), -1.85974737, rel_tol=1e-5)
    evaluated += 1

    # (b) Single-mode (m=2, n=1) axisymmetric fixture (strictly positive lambda_min = +0.38651028 > 0)
    ax_lines = axisym_deck.splitlines()
    mode_row = next(
        i + 3 for i, line in enumerate(ax_lines) if "TABLE OF FOURIER COEFFIENTS FOR STABILITY" in line
    )
    ax_lines[mode_row] = ax_lines[mode_row][:6] + "0 0 1 " + "0 " * 12 + ax_lines[mode_row][36:]
    axisym_single_deck = "\n".join(ax_lines) + "\n"
    rc, out, f16 = run_case(
        solver,
        work_dir / "axisym_single_stable",
        axisym_eq,
        axisym_single_deck,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "-1.0e-5"},
    )
    assert rc == 0
    assert_single_match_invariants(out, "axisym_single_stable:stdout")
    assert "PAMERA CERTIFICATE: STATUS=CERTIFIED_STABLE_ABOVE_CEILING" in out
    assert "NU(LAMBDA-DELTA)=0 NU(LAMBDA+DELTA)=1 NU(SIGMA_CEIL)=0" in out
    assert math.isclose(float(FY_PAT["lam"].findall(out)[0]), 0.386510278, rel_tol=1e-5)
    evaluated += 1

    # INSOL=1 Solov'ev analytical equilibrium end-to-end with certified_min + TERPS_SIGMA_CEIL_GROWTH
    sol_gen_dir = work_dir / "solovev_decks"
    sol_gen_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            sys.executable,
            str(repo_root / "tests/geometry_inputs/make_decks.py"),
            str(repo_root / "QAS3_fx_benchmark/QAS3_fx_cur_bench_n1.data"),
            str(sol_gen_dir),
        ],
        check=True,
    )
    sol_deck = (sol_gen_dir / "solovev_radius.data").read_text()
    rc, out, f16 = run_case(
        solver,
        work_dir / "solovev_insol1_cert",
        qas3_eq,
        sol_deck,
        {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL_GROWTH": "1.0e-3"},
    )
    assert rc == 0, f"INSOL=1 Solov'ev certified_min failed:\n{out[-1500:]}"
    assert_single_match_invariants(out, "solovev_insol1_cert:stdout")
    assert_single_match_invariants(f16, "solovev_insol1_cert:fort.16")
    assert "Solov ev Equilibria with radial variable as radius" in out
    assert "TERPSICHORE COMPAT: TERPS_SOLVER_MODE=certified_min active" in out
    assert "PAMERA CERTIFICATE:" in out
    evaluated += 1
    print("  PASS: certified_min (below/above root, TERPS_SIGMA_CEIL_GROWTH, stable ceiling conv/itlimit/gate, axisym_wall, INSOL=1 Solov'ev)")

    # 5. certified_enum on QAS3 + MALLOC_PERTURB_ determinism
    rc1, out1, f16_1 = run_case(
        solver,
        work_dir / "cert_enum_p1",
        qas3_eq,
        deck_missed,
        {
            "TERPS_SOLVER_MODE": "certified_enum",
            "TERPS_SIGMA_CEIL": "-1.0e-6",
            "MALLOC_PERTURB_": "1",
        },
    )
    rc2, out2, f16_2 = run_case(
        solver,
        work_dir / "cert_enum_p85",
        qas3_eq,
        deck_missed,
        {
            "TERPS_SOLVER_MODE": "certified_enum",
            "TERPS_SIGMA_CEIL": "-1.0e-6",
            "MALLOC_PERTURB_": "85",
        },
    )
    assert rc1 == 0 and rc2 == 0
    assert_single_match_invariants(out1, "cert_enum_p1:stdout")
    assert_single_match_invariants(f16_1, "cert_enum_p1:fort.16")
    m_hdr = re.search(
        r"PAMERA SPECTRUM TABLE: ROOTS_REPORTED=(\d+) MAX_ROOTS=(\d+) NU\(SIGMA_CEIL\)=(\d+)",
        out1,
    )
    assert m_hdr is not None
    n_rep, max_k, nu_ceil = map(int, m_hdr.groups())
    assert n_rep >= 2 and max_k == 20 and nu_ceil >= n_rep
    roots = re.findall(
        r"PAMERA_ROOT idx=(\d+) lambda=(\S+) growth=(\S+) mult=(\d+) "
        r"relresid=(\S+) bracket_lo=(\S+) bracket_hi=(\S+)",
        out1,
    )
    assert len(roots) == n_rep
    lams = [float(r[1]) for r in roots]
    mults = [int(r[3]) for r in roots]
    assert lams == sorted(lams), f"roots not sorted ascending: {lams}"
    if n_rep < max_k:
        assert sum(mults) == nu_ceil, f"sum(mult)={sum(mults)} != nu_ceil={nu_ceil}"
    assert math.isclose(lams[0], -4.87061836e-5, rel_tol=2e-6)
    assert (work_dir / "cert_enum_p1/fort.22").read_bytes() == (
        work_dir / "cert_enum_p85/fort.22"
    ).read_bytes()
    assert (work_dir / "cert_enum_p1/fort.23").read_bytes() == (
        work_dir / "cert_enum_p85/fort.23"
    ).read_bytes()
    assert strip_timing_and_wall(f16_1) == strip_timing_and_wall(f16_2)
    assert strip_timing_and_wall(out1) == strip_timing_and_wall(out2)
    evaluated += 2

    # certified_enum when NU(SIGMA_CEIL) == 0
    rc, out, f16 = run_case(
        solver,
        work_dir / "cert_enum_zero",
        qas3_eq,
        qas3_deck,
        {"TERPS_SOLVER_MODE": "certified_enum", "TERPS_SIGMA_CEIL": "-1.0e-4"},
    )
    assert rc == 0
    assert_single_match_invariants(out, "cert_enum_zero:stdout")
    assert "PAMERA SPECTRUM TABLE: ROOTS_REPORTED=0 MAX_ROOTS=20 NU(SIGMA_CEIL)=0" in out
    assert "PAMERA CERTIFICATE: STATUS=CERTIFIED_STABLE_ABOVE_CEILING" in out
    evaluated += 1
    print(f"  PASS: certified_enum ({n_rep} QAS3 roots sliced, sum(mult)={nu_ceil}, MALLOC_PERTURB_ deterministic)")

    # 6. Standalone CLI fail-closed bad inputs
    bad_cli_cases = [
        ("bad_mode", {"TERPS_SOLVER_MODE": "bogus"}),
        ("missing_ceil", {"TERPS_SOLVER_MODE": "certified_min"}),
        ("missing_ceil_enum", {"TERPS_SOLVER_MODE": "certified_enum"}),
        (
            "dual_ceil",
            {
                "TERPS_SOLVER_MODE": "certified_min",
                "TERPS_SIGMA_CEIL": "-1.0e-5",
                "TERPS_SIGMA_CEIL_GROWTH": "1.0e-3",
            },
        ),
        ("pos_ceil", {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "1.0e-5"}),
        ("zero_ceil", {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL": "0.0"}),
        ("neg_growth", {"TERPS_SOLVER_MODE": "certified_min", "TERPS_SIGMA_CEIL_GROWTH": "-1.0e-3"}),
        (
            "bad_maxk",
            {
                "TERPS_SOLVER_MODE": "certified_enum",
                "TERPS_SIGMA_CEIL": "-1.0e-5",
                "TERPS_ENUM_MAX_ROOTS": "0",
            },
        ),
    ]
    for slug, env_bad in bad_cli_cases:
        rc, out, f16 = run_case(solver, work_dir / f"cli_{slug}", qas3_eq, qas3_deck, env_bad)
        assert rc != 0, f"cli_{slug} unexpectedly succeeded"
        assert "TERPSICHORE INPUT ERROR:" in out
        assert "GROWTH RATE =" not in out
        assert "RAYLEIGH QUOTIENT" not in out
        assert_single_match_invariants(out, f"cli_{slug}:stdout")
        evaluated += 1
    print(f"  PASS: {len(bad_cli_cases)} standalone CLI bad-input rejections")

    print(
        f"PYTHON SOLVER_CERTIFIED VERIFIER: expected={evaluated} evaluated={evaluated} skipped=0 failed=0 PASS"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
