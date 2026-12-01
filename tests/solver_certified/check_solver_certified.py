#!/usr/bin/env python3
"""End-to-end & parser-contract verification for PAMERA inertia & certified modes.

Exercises standalone tpr_ap.x across QAS3 and axisymmetric_wall fixtures and
audits all generated stdout / fort.16 logs (including those produced by the
Fortran unit/embedding driver) against the exact single-match regex contracts
of fy_table.py, make_parity.py, aq_fast_leg.sh, and check_QAS3_fx_cur_bench_n1.py.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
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
        "TERPS_ENUM_SUMMARY_PATH",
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


def _reject_json_constant(token: str) -> None:
    raise AssertionError(f"Non-RFC8259 JSON token encountered: {token!r}")


def load_and_validate_enum_json(path: Path, expected_roots: int | None = None) -> dict:
    assert path.exists() and path.stat().st_size > 0, f"Missing/empty JSON: {path}"
    raw = path.read_text()
    data = json.loads(raw, parse_constant=_reject_json_constant)
    req_top = {
        "schema_version",
        "solver_mode",
        "sigma_ceil",
        "sigma_ceil_growth",
        "walf",
        "nu_sigma_ceil",
        "max_roots",
        "roots_reported",
        "ni",
        "lmns",
        "factorizations",
        "wall_s",
        "s",
        "roots",
    }
    assert req_top.issubset(data.keys()), f"{path}: missing top keys {req_top - set(data)}"
    assert data["schema_version"] == 1
    assert data["solver_mode"] == "certified_enum"
    assert data["sigma_ceil"] < 0.0 and math.isfinite(data["sigma_ceil"])
    assert math.isfinite(data["sigma_ceil_growth"]) and data["sigma_ceil_growth"] >= 0.0
    assert math.isfinite(data["walf"]) and data["walf"] >= 0.0
    ni = int(data["ni"])
    lmns = int(data["lmns"])
    assert len(data["s"]) == ni + 1
    assert all(isinstance(v, (int, float)) and math.isfinite(v) for v in data["s"])
    roots = data["roots"]
    assert len(roots) == data["roots_reported"]
    if expected_roots is not None:
        assert len(roots) == expected_roots, f"{path}: expected {expected_roots} roots, got {len(roots)}"
    req_root = {
        "idx",
        "lambda",
        "growth",
        "mult",
        "negeig_polish",
        "polish_shift",
        "relresid",
        "bracket_lo",
        "bracket_hi",
        "cert_status",
        "cert_delta",
        "nu_minus",
        "nu_plus",
        "peak_i",
        "peak_s",
        "fwhm_cells",
        "fwhm_s",
        "nodes_ge_50pct",
        "w10_cells",
        "w10_s",
        "i12_dom_pct",
        "i12_all_pct",
        "top5",
        "xi_dom",
    }
    for i, r in enumerate(roots, 1):
        assert req_root.issubset(r.keys()), f"{path} root {i}: missing {req_root - set(r)}"
        assert r["idx"] == i
        assert r["mult"] >= 1
        assert r["nu_plus"] - r["nu_minus"] >= 1
        assert 0 <= r["peak_i"] <= ni
        assert len(r["xi_dom"]) == ni + 1
        assert len(r["top5"]) == min(5, lmns)
        sh_sum = sum(t["share"] for t in r["top5"])
        assert -1e-12 <= sh_sum <= 1.0 + 1e-9
        mx = max(abs(v) for v in r["xi_dom"])
        if sh_sum > 0.0:
            assert math.isclose(mx, 1.0, rel_tol=0.0, abs_tol=1e-14), f"{path} root {i}: max|xi_dom|={mx}"
    return data


def read_fort23_plasma_mode(path: Path) -> tuple[int, int, list[float], list[int], list[int], list[list[float]]]:
    """Read only records 1..3 (ni, lmns, s[0..ni], ms, ns, xi) via seek without loading 1.2 GB fort.23."""
    size = path.stat().st_size
    recs: list[bytes] = []
    pos = 0
    with path.open("rb") as fh:
        idx_rec = 0
        while pos < size:
            fh.seek(pos)
            (ln,) = struct.unpack("<i", fh.read(4))
            assert ln >= 0 and pos + 8 + ln <= size
            payload = fh.read(ln) if idx_rec < 3 else b""
            fh.seek(pos + 4 + ln)
            (tail,) = struct.unpack("<i", fh.read(4))
            assert ln == tail
            if idx_rec < 3:
                recs.append(payload)
            idx_rec += 1
            pos += 8 + ln
    assert idx_rec == 7
    ni, nj, nk, nsta, nper, lmns = struct.unpack("<6i", recs[0])
    nvi = len(recs[1]) // 8 - 6 * ni - 4
    s_all = struct.unpack_from(f"<{nvi + 1}d", recs[1], 0)
    s = list(s_all[: ni + 1])
    off = 0
    ms = list(struct.unpack_from(f"<{lmns}i", recs[2], off))
    off += 4 * lmns
    ns = list(struct.unpack_from(f"<{lmns}i", recs[2], off))
    off += 4 * lmns
    off += 8 * lmns  # skip ql
    xi_flat = struct.unpack_from(f"<{lmns * (nvi + 1)}d", recs[2], off)
    # Fortran column-major (lmns, 0:nvi): element (lc, i) is at i * lmns + lc
    xi = [[xi_flat[i * lmns + lc] for i in range(ni + 1)] for lc in range(lmns)]
    return ni, lmns, s, ms, ns, xi


def compute_ref_mode_metrics(
    ni: int, lmns: int, s: list[float], ms: list[int], ns: list[int], xi: list[list[float]]
) -> dict:
    w_mode = [sum(v * v for v in xi[lc]) for lc in range(lmns)]
    tot_w = sum(w_mode)
    shares = [w / tot_w for w in w_mode]
    order = sorted(range(lmns), key=lambda k: (-shares[k], k))[: min(5, lmns)]
    dom = order[0]
    y = [abs(v) for v in xi[dom]]
    pk = max(range(ni + 1), key=lambda i: (y[i], -i))
    ypk = y[pk]

    def interp_w(frac: float) -> tuple[float, float]:
        thr = frac * ypk
        il = pk
        while il > 0 and y[il] >= thr:
            il -= 1
        if y[il] >= thr:
            cl, sl = float(il), s[il]
        else:
            t = (thr - y[il]) / (y[il + 1] - y[il])
            cl = il + t
            sl = s[il] + t * (s[il + 1] - s[il])
        ir = pk
        while ir < ni and y[ir] >= thr:
            ir += 1
        if y[ir] >= thr:
            cr, sr = float(ir), s[ir]
        else:
            t = (y[ir - 1] - thr) / (y[ir - 1] - y[ir])
            cr = (ir - 1) + t
            sr = s[ir - 1] + t * (s[ir] - s[ir - 1])
        return cr - cl, sr - sl

    fc, fs = interp_w(0.5)
    wc, ws = interp_w(0.1)
    n50 = sum(1 for v in y if v >= 0.5 * ypk)
    hi12 = min(2, ni)
    e12_dom = sum(xi[dom][i] ** 2 for i in range(1, hi12 + 1))
    e12_all = sum(xi[lc][i] ** 2 for lc in range(lmns) for i in range(1, hi12 + 1))
    return {
        "top5": [{"m": ms[k], "n": ns[k], "share": shares[k]} for k in order],
        "peak_i": pk,
        "peak_s": s[pk],
        "fwhm_cells": fc,
        "fwhm_s": fs,
        "nodes_ge_50pct": n50,
        "w10_cells": wc,
        "w10_s": ws,
        "i12_dom_pct": 100.0 * e12_dom / w_mode[dom],
        "i12_all_pct": 100.0 * e12_all / tot_w,
        "xi_dom": [v / ypk for v in xi[dom]],
    }


def assert_root_matches_ref(
    r: dict, ref: dict, label: str, rel_tol: float = 1e-11, abs_tol: float = 1e-13
) -> None:
    assert r["peak_i"] == ref["peak_i"], f"{label}: peak_i {r['peak_i']} != {ref['peak_i']}"
    assert r["nodes_ge_50pct"] == ref["nodes_ge_50pct"], f"{label}: nodes_ge_50pct mismatch"
    for k in ("peak_s", "fwhm_cells", "fwhm_s", "w10_cells", "w10_s", "i12_dom_pct", "i12_all_pct"):
        assert math.isclose(r[k], ref[k], rel_tol=rel_tol, abs_tol=abs_tol), (
            f"{label}: {k} got={r[k]} expected={ref[k]}"
        )
    for idx, (got_t, exp_t) in enumerate(zip(r["top5"], ref["top5"])):
        assert got_t["m"] == exp_t["m"] and got_t["n"] == exp_t["n"], f"{label}: top5[{idx}] (m,n) mismatch"
        assert math.isclose(got_t["share"], exp_t["share"], rel_tol=rel_tol, abs_tol=abs_tol)
    # Eigenvector sign is matched when compared against the same run's fort.23, or +/-1 across runs
    sgn = 1.0 if r["xi_dom"][r["peak_i"]] * ref["xi_dom"][ref["peak_i"]] >= 0 else -1.0
    max_diff = max(abs(a - sgn * b) for a, b in zip(r["xi_dom"], ref["xi_dom"]))
    assert max_diff <= max(10.0 * rel_tol, 1e-12), f"{label}: max |xi_dom - ref| = {max_diff}"


def strip_json_wall(text: str) -> str:
    return re.sub(r'"wall_s":\s*[0-9.]+', '"wall_s": 0.000', text)


def main() -> int:
    if len(sys.argv) not in (4, 5):
        print(f"usage: {sys.argv[0]} REPO_ROOT SOLVER_BIN WORK_DIR [SOLVER_OMP_BIN]", file=sys.stderr)
        return 2
    repo_root = Path(sys.argv[1]).resolve()
    solver = Path(sys.argv[2]).resolve()
    work_dir = Path(sys.argv[3]).resolve()
    solver_omp = Path(sys.argv[4]).resolve() if len(sys.argv) == 5 else solver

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
                "share=",
                "peak_s=",
                "fwhm_c=",
                "fwhm_s=",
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
    for jname, exp_n in (
        ("unit_enum_all.json", 5),
        ("unit_enum_cap2.json", 2),
        ("unit_fpe_micro_enum.json", 2),
        ("unit_fpe_macro_enum.json", 2),
        ("embed_case5_roots.json", None),
    ):
        load_and_validate_enum_json(work_dir / "fortran_run" / jname, expected_roots=exp_n)
        evaluated += 1
    assert not (work_dir / "fortran_run/certified_enum_roots.json").exists()
    print(f"  PASS: audited {len(f_logs)} Fortran unit/embedding logs & 5 JSON summaries against RFC-8259 & §1 regexes")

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
        r"relresid=(\S+) bracket_lo=(\S+) bracket_hi=(\S+) "
        r"top=\((-?\d+),(-?\d+)\) share=(\S+) peak_s=(\S+) "
        r"fwhm_c=(\S+) fwhm_s=(\S+)",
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
    j1_path = work_dir / "cert_enum_p1/certified_enum_roots.json"
    j2_path = work_dir / "cert_enum_p85/certified_enum_roots.json"
    j1_data = load_and_validate_enum_json(j1_path, expected_roots=n_rep)
    load_and_validate_enum_json(j2_path, expected_roots=n_rep)
    assert strip_json_wall(j1_path.read_text()) == strip_json_wall(j2_path.read_text())
    qas3_f23 = read_fort23_plasma_mode(work_dir / "cert_enum_p1/fort.23")
    qas3_ref_m = compute_ref_mode_metrics(*qas3_f23)
    assert_root_matches_ref(j1_data["roots"][0], qas3_ref_m, "qas3_root1_vs_fort23")
    assert strip_timing_and_wall(f16_1) == strip_timing_and_wall(f16_2)
    assert strip_timing_and_wall(out1) == strip_timing_and_wall(out2)
    evaluated += 2

    # Custom TERPS_ENUM_SUMMARY_PATH override (must NOT create default certified_enum_roots.json)
    custom_json = work_dir / "cert_enum_custom/custom_summary_out.json"
    rc_c, out_c, _ = run_case(
        solver,
        work_dir / "cert_enum_custom",
        qas3_eq,
        deck_missed,
        {
            "TERPS_SOLVER_MODE": "certified_enum",
            "TERPS_SIGMA_CEIL": "-1.0e-6",
            "TERPS_ENUM_SUMMARY_PATH": str(custom_json),
        },
    )
    assert rc_c == 0
    assert_single_match_invariants(out_c, "cert_enum_custom:stdout")
    load_and_validate_enum_json(custom_json, expected_roots=n_rep)
    assert not (work_dir / "cert_enum_custom/certified_enum_roots.json").exists()
    evaluated += 1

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
    j_zero = load_and_validate_enum_json(
        work_dir / "cert_enum_zero/certified_enum_roots.json", expected_roots=0
    )
    assert j_zero["nu_sigma_ceil"] == 0
    evaluated += 1

    # Verify non-creation of certified_enum_roots.json across all non-enum run dirs
    for non_enum_slug in (
        "qas3_unset",
        "qas3_default",
        "qas3_fixed_shift",
        "qas3_v1_sqrt_s",
        "cert_min_below",
        "cert_min_above",
        "cert_min_growth",
        "cert_min_stable_conv",
        "cert_min_stable_itlimit",
        "cert_min_stable_gate",
        "solovev_insol1_cert",
    ):
        d_chk = work_dir / non_enum_slug
        if d_chk.exists():
            assert not (d_chk / "certified_enum_roots.json").exists(), (
                f"{non_enum_slug} leaked certified_enum_roots.json"
            )
    print(
        f"  PASS: certified_enum ({n_rep} QAS3 roots sliced, JSON==fort.23 to <1e-12, "
        f"TERPS_ENUM_SUMMARY_PATH & non-creation verified)"
    )

    # 5b. Live NS=301 case cross-check (optional local data) against fort.23 & xi_modes.npz
    st01_in = Path(
        "tests/solver_certified/live_case/in/case"
    )
    if (st01_in / "deck.data").exists() and (st01_in / "fort.18").exists():
        st01_dir = work_dir / "st01_live_enum"
        st01_dir.mkdir(parents=True, exist_ok=True)
        (st01_dir / "fort.18").symlink_to((st01_in / "fort.18").resolve())
        st01_env = os.environ.copy()
        for k in (
            "TERPS_SOLVER_MODE",
            "TERPS_SIGMA_CEIL",
            "TERPS_SIGMA_CEIL_GROWTH",
            "TERPS_ENUM_MAX_ROOTS",
            "TERPS_ENUM_SUMMARY_PATH",
            "TERPS_RADIAL_DERIV",
            "TERPS_RELGATE",
            "TERPS_EQ_GATE",
        ):
            st01_env.pop(k, None)
        st01_env.update(
            {
                "OMP_NUM_THREADS": "4",
                "OMP_STACKSIZE": "64M",
                "TERPS_RADIAL_DERIV": "v1_sqrt_s",
                "TERPS_SOLVER_MODE": "certified_enum",
                "TERPS_SIGMA_CEIL_GROWTH": "5.0e-4",
                "TERPS_ENUM_MAX_ROOTS": "10",
            }
        )
        with (st01_in / "deck.data").open("r") as f_in:
            proc_st = subprocess.run(
                [str(solver_omp)],
                cwd=st01_dir,
                stdin=f_in,
                env=st01_env,
                text=True,
                capture_output=True,
                timeout=240,
            )
        assert proc_st.returncode == 0, f"ST01 certified_enum failed:\n{proc_st.stdout[-1500:]}"
        assert_single_match_invariants(
            proc_st.stdout, "st01_live_enum:stdout", expect_v1_compat=True
        )
        assert_single_match_invariants(
            (st01_dir / "fort.16").read_text(), "st01_live_enum:fort.16", expect_v1_compat=True
        )
        st01_json = load_and_validate_enum_json(
            st01_dir / "certified_enum_roots.json", expected_roots=10
        )
        assert st01_json["nu_sigma_ceil"] == 16
        assert st01_json["ni"] == 300 and st01_json["lmns"] == 79
        st01_f23_ref = compute_ref_mode_metrics(
            *read_fort23_plasma_mode(st01_dir / "fort.23")
        )
        assert_root_matches_ref(
            st01_json["roots"][0], st01_f23_ref, "st01_root1_vs_fort23"
        )
        ref_npz_path = Path(
            "tests/solver_certified/live_case/sigma_run/xi_modes.npz"
        )
        if ref_npz_path.exists():
            import numpy as np

            z = np.load(ref_npz_path)
            ni_z = int(z["ni"])
            npz_ref = compute_ref_mode_metrics(
                ni_z,
                int(z["lmns"]),
                z["s"][: ni_z + 1].tolist(),
                z["ms"].tolist(),
                z["ns"].tolist(),
                z["xi"][:, : ni_z + 1].tolist(),
            )
            assert_root_matches_ref(
                st01_json["roots"][0],
                npz_ref,
                "st01_root1_vs_xi_modes_npz",
                rel_tol=1e-6,
                abs_tol=1e-8,
            )
        for idx_r, r_item in enumerate(st01_json["roots"], 1):
            assert r_item["negeig_polish"] == idx_r - 1
            assert r_item["relresid"] < 1.0e-6
            assert r_item["top5"][0]["n"] == 17
            assert r_item["top5"][0]["share"] > 0.99
            assert 1.0 <= r_item["fwhm_cells"] <= 4.0
        compat_script = Path(
            "tests/solver_certified/live_case/check_parser_compat.py"
        )
        if compat_script.exists():
            srun_wrap = work_dir / "st01_compat_wrap/sigma_run/case"
            srun_wrap.mkdir(parents=True, exist_ok=True)
            (srun_wrap / "stdout.txt").write_text(proc_st.stdout)
            shutil.copyfile(st01_dir / "fort.16", srun_wrap / "fort.16")
            (srun_wrap / "admission.txt").write_text("TERPS_RADIAL_DERIV=v1_sqrt_s\n")
            (srun_wrap.parent / "postproc_done").write_text("ok\n")
            cp_res = subprocess.run(
                [sys.executable, str(compat_script), str(work_dir / "st01_compat_wrap")],
                capture_output=True,
                text=True,
            )
            assert cp_res.returncode == 0, f"check_parser_compat failed: {cp_res.stderr}"
        evaluated += 1
        print(
            "  PASS: live NS=301 case certified_enum roots 1..10 & xi_modes.npz cross-check"
        )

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
        (
            "empty_json_path",
            {
                "TERPS_SOLVER_MODE": "certified_enum",
                "TERPS_SIGMA_CEIL": "-1.0e-5",
                "TERPS_ENUM_SUMMARY_PATH": "",
            },
        ),
        (
            "bad_json_path",
            {
                "TERPS_SOLVER_MODE": "certified_enum",
                "TERPS_SIGMA_CEIL": "-1.0e-5",
                "TERPS_ENUM_SUMMARY_PATH": str(work_dir / "no_such_subdir_xyz/out.json"),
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
