#!/usr/bin/env python3
"""End-to-end verification helper for tests/eq_parity_half/run_eq_parity_half_regressions.sh.

Verifies:
1. Default & legacy_s & v1_sqrt_s & warn/default EQ_GATE byte-identity & COMPAT line exclusivity.
2. Bundled axisymmetric_wall/fort.18: PP1_SIGN_FLIP (PP1 > 0) under default & v1_sqrt_s vs
   STATUS=OK (PP1 < 0, |EQUI1| reduced >100x) under parity_half, plus TERPS_EQ_GATE=strict
   blocking default & v1_sqrt_s while passing parity_half.
3. Synthetic high-m (M=36) non-s^(m/2) core-plateau equilibrium: FOLDED_SURFACE under v1_sqrt_s
   and huge MAX_VP_RATIO under default (both blocked by TERPS_EQ_GATE=strict) vs STATUS=OK
   (0.99 < MIN_VP_RATIO <= MAX_VP_RATIO < 1.01, passing strict gate) under parity_half.
4. Standalone tpr_eq_check.x:
   - Character-for-character agreement of 'TERPSICHORE EQ CHECK:' with full tpr_ap.x across
     QAS3, axisymmetric_wall, and synthetic high-m plateau across all 3 radial modes.
   - CLI default mode (without --deck) + --tsv 8-column output agreement + < 0.20 s wall time.
   - Fail-closed rejection of invalid env vars, INSOL=1 parity_half, bad CLI options, and
     truncated/missing fort.18 files.
"""
from __future__ import annotations

import os
import pathlib
import re
import shutil
import subprocess
import sys
import time

EQ_RE = re.compile(
    r"^ TERPSICHORE EQ CHECK: STATUS=(\S+) MIN_VP_RATIO=(\S+) MAX_VP_RATIO=(\S+) "
    r"PP1=(\S+) PVPI1=(\S+) EQUI1=(\S+)$"
)


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    raise SystemExit(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def run_cmd(
    args: list[str],
    *,
    cwd: pathlib.Path | None = None,
    stdin_path: pathlib.Path | None = None,
    env_extra: dict[str, str | None] | None = None,
    expect_ok: bool = True,
) -> tuple[int, str, str, float]:
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env.setdefault("OMP_NUM_THREADS", "4")
    env.pop("TERPS_RADIAL_DERIV", None)
    env.pop("TERPS_EQ_GATE", None)
    if env_extra:
        for k, v in env_extra.items():
            if v is None:
                env.pop(k, None)
            else:
                env[k] = v
    t0 = time.perf_counter()
    if stdin_path is not None:
        with stdin_path.open("rb") as fh:
            proc = subprocess.run(
                args, cwd=cwd, stdin=fh, capture_output=True, text=True, env=env
            )
    else:
        proc = subprocess.run(args, cwd=cwd, capture_output=True, text=True, env=env)
    dt = time.perf_counter() - t0
    if expect_ok and proc.returncode != 0:
        fail(
            f"command failed (rc={proc.returncode}): {args}\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )
    if not expect_ok and proc.returncode == 0:
        fail(f"expected non-zero exit for {args}, got rc=0\nstdout:\n{proc.stdout}")
    return proc.returncode, proc.stdout, proc.stderr, dt


def extract_eq_line(text: str, label: str) -> tuple[str, dict[str, str]]:
    lines = [ln for ln in text.splitlines() if "TERPSICHORE EQ CHECK:" in ln]
    require(len(lines) == 1, f"{label}: expected exactly 1 EQ CHECK line, got {len(lines)}")
    m = EQ_RE.match(lines[0])
    require(m is not None, f"{label}: malformed EQ CHECK line: {lines[0]!r}")
    assert m is not None
    parsed = {
        "status": m.group(1),
        "min_vp": m.group(2),
        "max_vp": m.group(3),
        "pp1": m.group(4),
        "pvpi1": m.group(5),
        "equi1": m.group(6),
    }
    return lines[0], parsed


def build_plateau_fixture(
    qas3_f18: pathlib.Path, qas3_deck: pathlib.Path, out_dir: pathlib.Path
) -> tuple[pathlib.Path, pathlib.Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = qas3_f18.read_text().splitlines()
    hdr = lines[0]
    mpnt = int(hdr[60:64])
    nrho = int(hdr[64:68])
    out_f18 = [hdr[:60] + f"{mpnt + 1:4d}" + hdr[64:]]
    idx = 1
    for j in range(1, nrho + 1):
        for _ in range(mpnt):
            out_f18.append(lines[idx])
            out_f18.append(lines[idx + 1])
            idx += 2
        amp = 2.5e-3 if j == 2 else 0.0
        out_f18.append(f" {36.0:22.14E}{0.0:22.14E}{amp:22.14E}{amp:22.14E}{0.0:22.14E}")
        out_f18.append(f" {0.0:22.14E}{0.0:22.14E}{0.0:22.14E}{0.0:22.14E}")
    out_f18.extend(lines[idx:])
    f18_path = out_dir / "fort.18"
    f18_path.write_text("\n".join(out_f18) + "\n")

    dk_lines = qas3_deck.read_text().splitlines()
    dk_lines[3] = "         36   -10   +10    10   -14    14     1     0"
    dk_lines[6] = "        120    73    16  9999  1065    230     38"
    deck_path = out_dir / "deck.data"
    deck_path.write_text("\n".join(dk_lines) + "\n")
    return f18_path, deck_path


def build_solovev_deck(qas3_deck: pathlib.Path, out_dir: pathlib.Path) -> pathlib.Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = qas3_deck.read_text().splitlines()
    lines[3] = re.sub(r"^\s*14\s+-10\s+\+10", "         14     0     0", lines[3])
    lines[3] = re.sub(r"     1     0$", "     1     1", lines[3])
    lines[6] = lines[6].replace("    73    16", "     1     0", 1)
    lines[46] = lines[46].replace("1.6001e+00", "1.0000e+00", 1)
    lines[56] = lines[56].replace("NSTA =      3", "NSTA =      1", 1)
    p = out_dir / "solov.data"
    p.write_text("\n".join(lines) + "\n")
    return p


def main() -> None:
    if len(sys.argv) not in (4, 5):
        fail(
            "usage: check_eq_parity_half.py <repo_root> <build_dir> "
            "<scratch_dir> [tpr_eq_check_fpe.x]"
        )
    repo_root = pathlib.Path(sys.argv[1]).resolve()
    build_dir = pathlib.Path(sys.argv[2]).resolve()
    scratch_dir = pathlib.Path(sys.argv[3]).resolve()
    tpr_ck_fpe = pathlib.Path(sys.argv[4]).resolve() if len(sys.argv) == 5 else None

    tpr_ap = build_dir / "tpr_ap.x"
    tpr_ck = build_dir / "tpr_eq_check.x"
    require(tpr_ap.is_file() and os.access(tpr_ap, os.X_OK), f"missing {tpr_ap}")
    require(tpr_ck.is_file() and os.access(tpr_ck, os.X_OK), f"missing {tpr_ck}")
    if tpr_ck_fpe is not None:
        require(tpr_ck_fpe.is_file() and os.access(tpr_ck_fpe, os.X_OK), f"missing {tpr_ck_fpe}")

    qas3_f18 = repo_root / "QAS3_fx_benchmark" / "fort.18"
    qas3_deck = repo_root / "QAS3_fx_benchmark" / "QAS3_fx_cur_bench_n1.data"
    qas3_ref = repo_root / "QAS3_fx_benchmark"
    qas3_checker = repo_root / "tests" / "QAS3_fx_cur_bench_n1" / "check_QAS3_fx_cur_bench_n1.py"
    qas3_out_ref = repo_root / "tests" / "QAS3_fx_cur_bench_n1" / "QAS3_fx_cur_bench_n1.out_reference"

    axisym_f18 = repo_root / "tests" / "axisymmetric_wall" / "fort.18"
    axisym_deck = repo_root / "tests" / "axisymmetric_wall" / "axisym_wall.data"

    # ------------------------------------------------------------------
    # 1. QAS3 default / legacy_s / v1_sqrt_s / parity_half + COMPAT checks
    # ------------------------------------------------------------------
    qas3_runs: dict[str, pathlib.Path] = {}
    qas3_eq_lines: dict[str, str] = {}
    for tag, env_map in [
        ("unset", {}),
        ("default_kw", {"TERPS_RADIAL_DERIV": "default", "TERPS_EQ_GATE": "default"}),
        ("legacy_kw", {"TERPS_RADIAL_DERIV": "legacy_s", "TERPS_EQ_GATE": "warn"}),
        ("v1_sqrt_s", {"TERPS_RADIAL_DERIV": "v1_sqrt_s"}),
        ("parity_half", {"TERPS_RADIAL_DERIV": "parity_half", "TERPS_EQ_GATE": "strict"}),
    ]:
        rdir = scratch_dir / f"qas3_{tag}"
        rdir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(qas3_f18, rdir / "fort.18")
        _, out_ap, _, _ = run_cmd([str(tpr_ap)], cwd=rdir, stdin_path=qas3_deck, env_extra=env_map)
        (rdir / "stdout.txt").write_text(out_ap)
        f16_txt = (rdir / "fort.16").read_text()
        eq_ap, parsed_ap = extract_eq_line(out_ap, f"qas3_{tag}:stdout")
        eq_16, _ = extract_eq_line(f16_txt, f"qas3_{tag}:fort16")
        require(eq_ap == eq_16, f"qas3_{tag}: stdout vs fort.16 EQ CHECK mismatch")
        qas3_runs[tag] = rdir
        qas3_eq_lines[tag] = eq_ap

        if tag in ("unset", "default_kw", "legacy_kw"):
            require("TERPSICHORE COMPAT:" not in out_ap, f"qas3_{tag}: unexpected COMPAT in stdout")
            require("TERPSICHORE COMPAT:" not in f16_txt, f"qas3_{tag}: unexpected COMPAT in fort.16")
        elif tag == "v1_sqrt_s":
            require(
                f16_txt.count("TERPSICHORE COMPAT: TERPS_RADIAL_DERIV=v1_sqrt_s active") == 1,
                "v1_sqrt_s COMPAT missing in fort.16",
            )
            require("parity_half active" not in f16_txt, "v1_sqrt_s leaked parity_half")
        elif tag == "parity_half":
            require(
                f16_txt.count("TERPSICHORE COMPAT: TERPS_RADIAL_DERIV=parity_half active") == 1,
                "parity_half COMPAT missing in fort.16",
            )
            require(
                f16_txt.count("TERPSICHORE COMPAT: TERPS_EQ_GATE=strict active") == 1,
                "strict gate COMPAT missing in fort.16",
            )
            require(
                "v1_sqrt_s active" not in f16_txt and "v1_sqrt_s active" not in out_ap,
                "parity_half MUST NOT contain v1_sqrt_s active",
            )
            require(parsed_ap["status"] == "OK", f"QAS3 parity_half status={parsed_ap['status']}")
            require(abs(float(parsed_ap["equi1"])) < 5.0e-3, "QAS3 parity_half |EQUI1| < 5e-3")

    # Verify QAS3 oracle on unset default and exact byte-identity across aliases
    run_cmd([sys.executable, str(qas3_checker), str(qas3_runs["unset"] / "stdout.txt"), str(qas3_out_ref)])
    for alias in ("default_kw", "legacy_kw"):
        for prod in ("fort.16", "fort.22", "fort.23"):
            b0 = (qas3_runs["unset"] / prod).read_bytes()
            b1 = (qas3_runs[alias] / prod).read_bytes()
            require(b0 == b1, f"QAS3 {alias} {prod} differs from unset default")
    print("  PASS: default/legacy_s/v1_sqrt_s preservation & COMPAT exclusivity on QAS3")

    # ------------------------------------------------------------------
    # 2. Bundled axisymmetric_wall: PP1_SIGN_FLIP -> OK under parity_half
    # ------------------------------------------------------------------
    axisym_eq_lines: dict[str, str] = {}
    for mode in ("default", "v1_sqrt_s", "parity_half"):
        rdir = scratch_dir / f"axisym_{mode}"
        rdir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(axisym_f18, rdir / "fort.18")
        env_m = {} if mode == "default" else {"TERPS_RADIAL_DERIV": mode}
        _, out_ap, _, _ = run_cmd([str(tpr_ap)], cwd=rdir, stdin_path=axisym_deck, env_extra=env_m)
        eq_ln, parsed = extract_eq_line(out_ap, f"axisym_{mode}")
        axisym_eq_lines[mode] = eq_ln
        if mode in ("default", "v1_sqrt_s"):
            require(parsed["status"] == "PP1_SIGN_FLIP", f"axisym {mode} expected PP1_SIGN_FLIP")
            require(float(parsed["pp1"]) > 0.0 and float(parsed["pvpi1"]) < 0.0, "axisym sign flip")
            # Must fail under TERPS_EQ_GATE=strict!
            rdir_s = scratch_dir / f"axisym_{mode}_strict"
            rdir_s.mkdir(parents=True, exist_ok=True)
            shutil.copy2(axisym_f18, rdir_s / "fort.18")
            _, out_s, err_s, _ = run_cmd(
                [str(tpr_ap)],
                cwd=rdir_s,
                stdin_path=axisym_deck,
                env_extra={**env_m, "TERPS_EQ_GATE": "strict"},
                expect_ok=False,
            )
            require(
                "TERPS_EQ_GATE=strict rejected PP1_SIGN_FLIP" in (out_s + err_s),
                f"axisym {mode} strict gate error text",
            )
        else:
            require(parsed["status"] == "OK", f"axisym parity_half expected OK, got {parsed['status']}")
            require(float(parsed["pp1"]) < 0.0 and float(parsed["pvpi1"]) < 0.0, "axisym PP1 < 0")
            require(abs(float(parsed["equi1"])) < 2.0e-3, "axisym parity_half |EQUI1| < 2e-3")
            # Must pass under TERPS_EQ_GATE=strict!
            rdir_s = scratch_dir / "axisym_parity_half_strict"
            rdir_s.mkdir(parents=True, exist_ok=True)
            shutil.copy2(axisym_f18, rdir_s / "fort.18")
            run_cmd(
                [str(tpr_ap)],
                cwd=rdir_s,
                stdin_path=axisym_deck,
                env_extra={"TERPS_RADIAL_DERIV": "parity_half", "TERPS_EQ_GATE": "strict"},
            )
    print("  PASS: axisymmetric_wall PP1_SIGN_FLIP eliminated & strict gate verified")

    # ------------------------------------------------------------------
    # 3. Synthetic M=36 core-plateau equilibrium: FOLDED_SURFACE -> OK
    # ------------------------------------------------------------------
    plat_f18, plat_deck = build_plateau_fixture(qas3_f18, qas3_deck, scratch_dir / "plateau_src")
    plat_eq_lines: dict[str, str] = {}
    for mode in ("default", "v1_sqrt_s", "parity_half"):
        rdir = scratch_dir / f"plat_{mode}"
        rdir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(plat_f18, rdir / "fort.18")
        env_m = {} if mode == "default" else {"TERPS_RADIAL_DERIV": mode}
        _, out_ap, _, _ = run_cmd([str(tpr_ap)], cwd=rdir, stdin_path=plat_deck, env_extra=env_m)
        eq_ln, parsed = extract_eq_line(out_ap, f"plat_{mode}")
        plat_eq_lines[mode] = eq_ln
        if mode == "default":
            require(float(parsed["max_vp"]) > 1.0e5, "plat default MAX_VP_RATIO > 1e5")
        elif mode == "v1_sqrt_s":
            require(parsed["status"] == "FOLDED_SURFACE", "plat v1_sqrt_s FOLDED_SURFACE")
            require(float(parsed["min_vp"]) < 0.0, "plat v1_sqrt_s MIN_VP_RATIO < 0")
        else:
            require(parsed["status"] == "OK", f"plat parity_half expected OK, got {parsed['status']}")
            require(0.99 < float(parsed["min_vp"]) <= float(parsed["max_vp"]) < 1.01, "plat VP ~ 1")
            require(float(parsed["pp1"]) < 0.0, "plat parity_half PP1 < 0")

        # Strict gate: blocks default & v1_sqrt_s, passes parity_half (on tpr_eq_check.x too!)
        expect_pass = mode == "parity_half"
        _, out_ck_s, err_ck_s, _ = run_cmd(
            [str(tpr_ck), "--deck", str(plat_deck), "--tsv", str(plat_f18)],
            env_extra={**env_m, "TERPS_EQ_GATE": "strict"},
            expect_ok=expect_pass,
        )
        if not expect_pass:
            require(out_ck_s.strip() == "", "failed --tsv strict check must keep stdout empty")
            require(
                "TERPS_EQ_GATE=strict rejected" in err_ck_s,
                f"failed --tsv strict stderr reason: {err_ck_s!r}",
            )
    print("  PASS: high-m core-plateau FOLDED_SURFACE eliminated under parity_half")

    # ------------------------------------------------------------------
    # 4. tpr_eq_check.x character-for-character match, --tsv, & < 0.20 s
    # ------------------------------------------------------------------
    for label, f18_p, dk_p, ref_map in [
        ("qas3", qas3_f18, qas3_deck, {"default": qas3_eq_lines["unset"], "v1_sqrt_s": qas3_eq_lines["v1_sqrt_s"], "parity_half": qas3_eq_lines["parity_half"]}),
        ("axisym", axisym_f18, axisym_deck, axisym_eq_lines),
        ("plateau", plat_f18, plat_deck, plat_eq_lines),
    ]:
        for mode in ("default", "v1_sqrt_s", "parity_half"):
            env_m = {} if mode == "default" else {"TERPS_RADIAL_DERIV": mode}
            _, out_ck, _, dt_ck = run_cmd(
                [str(tpr_ck), "--deck", str(dk_p), str(f18_p)], env_extra=env_m
            )
            eq_ck, parsed_ck = extract_eq_line(out_ck, f"ck:{label}:{mode}")
            require(
                eq_ck == ref_map[mode],
                f"tpr_eq_check.x != tpr_ap.x on {label}/{mode}:\n  ck={eq_ck}\n  ap={ref_map[mode]}",
            )
            _, out_tsv, _, dt_tsv = run_cmd(
                [str(tpr_ck), "--deck", str(dk_p), "--tsv", str(f18_p)], env_extra=env_m
            )
            tsv_lines = [ln for ln in out_tsv.splitlines() if ln.strip()]
            require(len(tsv_lines) == 1, f"--tsv expected 1 line, got {len(tsv_lines)}")
            cols = tsv_lines[0].split("\t")
            require(len(cols) == 8, f"--tsv expected 8 columns, got {len(cols)}: {cols}")
            require(
                cols[1:] == [
                    mode,
                    parsed_ck["status"],
                    parsed_ck["min_vp"],
                    parsed_ck["max_vp"],
                    parsed_ck["pp1"],
                    parsed_ck["pvpi1"],
                    parsed_ck["equi1"],
                ],
                f"--tsv columns mismatch: {cols}",
            )
            if label in ("qas3", "axisym"):
                best_dt = min(dt_ck, dt_tsv)
                if best_dt >= 0.20:
                    _, _, _, dt_retry = run_cmd(
                        [str(tpr_ck), "--deck", str(dk_p), "--tsv", str(f18_p)], env_extra=env_m
                    )
                    best_dt = min(best_dt, dt_retry)
                require(
                    best_dt < 0.20,
                    f"tpr_eq_check.x too slow on {label}/{mode}: {best_dt:.3f}s >= 0.20s",
                )

    # Pure CLI mode (NO --deck!) on QAS3 and axisym_wall under parity_half
    _, out_cli_ax, _, dt_cli_ax = run_cmd(
        [str(tpr_ck), "--lpress", "0", "--lcurrf", "1", "--tsv", str(axisym_f18)],
        env_extra={"TERPS_RADIAL_DERIV": "parity_half"},
    )
    cols_ax = out_cli_ax.strip().split("\t")
    require(cols_ax[1] == "parity_half" and cols_ax[2] == "OK", f"CLI axisym cols={cols_ax}")
    if dt_cli_ax >= 0.20:
        _, _, _, dt2 = run_cmd(
            [str(tpr_ck), "--lpress", "0", "--lcurrf", "1", "--tsv", str(axisym_f18)],
            env_extra={"TERPS_RADIAL_DERIV": "parity_half"},
        )
        dt_cli_ax = min(dt_cli_ax, dt2)
    require(dt_cli_ax < 0.20, f"CLI axisym runtime {dt_cli_ax:.3f}s >= 0.20s")

    _, out_cli_q, _, dt_cli_q = run_cmd(
        [str(tpr_ck), "--mm", "14", "--nmax", "10", "--nj", "91", "--nk", "73", "--lpress", "0", "--lcurrf", "1", "--tsv", str(qas3_f18)],
        env_extra={"TERPS_RADIAL_DERIV": "parity_half"},
    )
    cols_q = out_cli_q.strip().split("\t")
    require(cols_q[1] == "parity_half" and cols_q[2] == "OK", f"CLI QAS3 cols={cols_q}")
    require(
        " ".join(cols_q[2:]) == " ".join(extract_eq_line(qas3_eq_lines["parity_half"], "qas3_ph_ref")[1].values()),
        f"CLI QAS3 without --deck must match --deck QAS3 exact digits: {cols_q}",
    )
    if dt_cli_q >= 0.20:
        _, _, _, dt2 = run_cmd(
            [str(tpr_ck), "--mm", "14", "--nmax", "10", "--nj", "91", "--nk", "73", "--lpress", "0", "--lcurrf", "1", "--tsv", str(qas3_f18)],
            env_extra={"TERPS_RADIAL_DERIV": "parity_half"},
        )
        dt_cli_q = min(dt_cli_q, dt2)
    require(dt_cli_q < 0.20, f"CLI QAS3 runtime {dt_cli_q:.3f}s >= 0.20s")
    print("  PASS: tpr_eq_check.x exact character match with tpr_ap.x, --tsv, and <0.20s speed")

    # ------------------------------------------------------------------
    # 5. Fail-closed env vars, INSOL=1 parity_half, & CLI error handling
    # ------------------------------------------------------------------
    solov_deck = build_solovev_deck(qas3_deck, scratch_dir / "solov")
    r_sol = scratch_dir / "solov_run"
    r_sol.mkdir(parents=True, exist_ok=True)
    _, out_sol, err_sol, _ = run_cmd(
        [str(tpr_ap)],
        cwd=r_sol,
        stdin_path=solov_deck,
        env_extra={"TERPS_RADIAL_DERIV": "parity_half"},
        expect_ok=False,
    )
    require(
        "incompatible radial derivative mode for INSOL=1" in (out_sol + err_sol),
        "INSOL=1 parity_half rejection",
    )

    for bad_env in [
        {"TERPS_RADIAL_DERIV": "invalid_mode"},
        {"TERPS_EQ_GATE": "invalid_gate"},
    ]:
        run_cmd([str(tpr_ck), str(qas3_f18)], env_extra=bad_env, expect_ok=False)
        r_bad = scratch_dir / "bad_env_ap"
        shutil.rmtree(r_bad, ignore_errors=True)
        r_bad.mkdir(parents=True)
        shutil.copy2(qas3_f18, r_bad / "fort.18")
        run_cmd([str(tpr_ap)], cwd=r_bad, stdin_path=qas3_deck, env_extra=bad_env, expect_ok=False)

    trunc_f18 = scratch_dir / "trunc.fort.18"
    trunc_f18.write_text("\n".join(qas3_f18.read_text().splitlines()[:25]) + "\n")
    for bad_cli in [
        [],
        ["--mm", "999", str(qas3_f18)],
        ["--lpress", "7", str(qas3_f18)],
        ["--lcurrf", "4", str(qas3_f18)],
        ["--unknown-flag", str(qas3_f18)],
        [str(scratch_dir / "does_not_exist.fort.18")],
        [str(trunc_f18)],
    ]:
        run_cmd([str(tpr_ck), *bad_cli], expect_ok=False)

    # F-EQ-4: --help exits 0 and documents --nsurf 4 fast near-axis sweep
    _, out_help, _, _ = run_cmd([str(tpr_ck), "--help"])
    require("--nsurf 4" in out_help, f"--help missing --nsurf 4 note: {out_help!r}")

    # F-EQ-2A: --lpress / --lcurrf CLI flags override --deck values
    # axisym_deck has LPRESS=0 (giving PP1_SIGN_FLIP, PP1=+3.347792E+00 under v1_sqrt_s);
    # overriding with --lpress 2 sets PP(1)=PVPI(1)=-3.473943E+00 -> STATUS=OK!
    _, out_lp2, _, _ = run_cmd(
        [str(tpr_ck), "--deck", str(axisym_deck), "--lpress", "2", "--tsv", str(axisym_f18)],
        env_extra={"TERPS_RADIAL_DERIV": "v1_sqrt_s"},
    )
    cols_lp2 = out_lp2.strip().split("\t")
    require(
        cols_lp2[2] == "OK" and float(cols_lp2[5]) < 0.0,
        f"--deck + --lpress 2 failed to override deck LPRESS=0: {cols_lp2}",
    )
    # Prove --lcurrf overrides deck's LCURRF: a deck with LCURRF=7 is rejected
    # when --lcurrf is omitted, and succeeds when overridden by --lcurrf 2!
    bad_lc_dk = scratch_dir / "deck_bad_lcurrf.data"
    blc_lines = qas3_deck.read_text().splitlines()
    blc_lines[41] = "           7           1           2           1"
    bad_lc_dk.write_text("\n".join(blc_lines) + "\n")
    _, _, err_blc, _ = run_cmd(
        [str(tpr_ck), "--deck", str(bad_lc_dk), "--nsurf", "4", "--tsv", str(qas3_f18)],
        expect_ok=False,
    )
    require("invalid LCURRF in deck" in err_blc, f"expected invalid LCURRF error: {err_blc!r}")
    _, out_ok_lc, _, _ = run_cmd(
        [
            str(tpr_ck),
            "--deck",
            str(bad_lc_dk),
            "--lcurrf",
            "2",
            "--tsv",
            str(qas3_f18),
        ],
        env_extra={"TERPS_RADIAL_DERIV": "parity_half"},
    )
    require(
        out_ok_lc.strip().split("\t")[2] == "OK",
        f"--deck + --lcurrf 2 failed to override deck LCURRF=7: {out_ok_lc}",
    )

    # F-EQ-2B: --deck with INSOL=1 or INSOL=2 must fail closed via tpr_input_error
    solov_insol2 = scratch_dir / "solov" / "solov_insol2.data"
    sol2_lines = solov_deck.read_text().splitlines()
    sol2_lines[3] = re.sub(r"     1     1$", "     1     2", sol2_lines[3])
    solov_insol2.write_text("\n".join(sol2_lines) + "\n")
    for bad_dk in (solov_deck, solov_insol2):
        for env_dk in ({}, {"TERPS_RADIAL_DERIV": "parity_half"}):
            _, out_bdk, err_bdk, _ = run_cmd(
                [str(tpr_ck), "--deck", str(bad_dk), "--tsv", str(qas3_f18)],
                env_extra=env_dk,
                expect_ok=False,
            )
            require(out_bdk.strip() == "", "rejected INSOL/=0 --tsv must keep stdout empty")
            require(
                "TERPSICHORE INPUT ERROR:" in err_bdk,
                f"INSOL/=0 deck missing TERPSICHORE INPUT ERROR: {err_bdk!r}",
            )

    # F-EQ-2C: truncated Boozer row in --deck (both MM<=36 and MM>36 formats) must fail closed
    trunc_dk_36 = scratch_dir / "trunc_boozer_36.data"
    dk36_lines = qas3_deck.read_text().splitlines()
    dk36_lines[14] = "     1"
    trunc_dk_36.write_text("\n".join(dk36_lines) + "\n")
    _, _, err_tdk36, _ = run_cmd(
        [str(tpr_ck), "--deck", str(trunc_dk_36), "--tsv", str(qas3_f18)], expect_ok=False
    )
    require("truncated deck Boozer row" in err_tdk36, f"expected truncated row error: {err_tdk36!r}")

    trunc_dk_100 = scratch_dir / "trunc_boozer_100.data"
    dk100_lines = qas3_deck.read_text().splitlines()
    dk100_lines[3] = re.sub(r"^\s*14", "         64", dk100_lines[3])
    # Keep rows shorter than 207 chars so 101i2 row-length check catches it
    trunc_dk_100.write_text("\n".join(dk100_lines) + "\n")
    _, _, err_tdk100, _ = run_cmd(
        [str(tpr_ck), "--deck", str(trunc_dk_100), "--tsv", str(qas3_f18)], expect_ok=False
    )
    require("truncated deck Boozer row" in err_tdk100, f"expected 101i2 truncated row error: {err_tdk100!r}")

    # F-EQ-3: FPE-trapped tpr_eq_check_fpe.x must fail closed without SIGFPE on
    # nonpositive/missing edge R00, PHIP1(J+1)==0, GAM/=0 with PRES<0, and NaN
    ck_fpe_bin = tpr_ck_fpe if tpr_ck_fpe is not None else tpr_ck
    base_f18_lines = qas3_f18.read_text().splitlines()
    hdr_q = base_f18_lines[0]
    mpnt_q = int(hdr_q[60:64])
    nrho_q = int(hdr_q[64:68])
    edge_geom_idx = 1 + 2 * mpnt_q * (nrho_q - 1)
    prof_j2_idx = 1 + 2 * mpnt_q * nrho_q + 1

    # Case A: edge (0,0) XRC == 0.0
    f18_r00_zero = scratch_dir / "fpe_r00_zero.fort.18"
    l_a = list(base_f18_lines)
    l_a[edge_geom_idx] = f" {0.0:22.14E}{0.0:22.14E}{0.0:22.14E}{0.0:22.14E}{0.0:22.14E}"
    f18_r00_zero.write_text("\n".join(l_a) + "\n")

    # Case B: missing (0,0) mode on edge surface NRHO (replace m=0 with m=2)
    f18_no_r00 = scratch_dir / "fpe_no_r00.fort.18"
    l_b = list(base_f18_lines)
    l_b[edge_geom_idx] = f" {2.0:22.14E}{0.0:22.14E}{1.0e-3:22.14E}{0.0:22.14E}{0.0:22.14E}"
    f18_no_r00.write_text("\n".join(l_b) + "\n")

    # Case C: PHIP1(J+1) == 0.0 on J=1 (profile line 2)
    f18_phip_zero = scratch_dir / "fpe_phip_zero.fort.18"
    l_c = list(base_f18_lines)
    pvals = [float(l_c[prof_j2_idx][1 + 22 * k : 1 + 22 * (k + 1)]) for k in range(5)]
    pvals[3] = 0.0
    l_c[prof_j2_idx] = " " + "".join(f"{v:22.14E}" for v in pvals)
    f18_phip_zero.write_text("\n".join(l_c) + "\n")

    # Case D: GAM = 1.6667 /= 0 with negative PRES(J+1) = -1.0e-3 (fractional power)
    f18_gam_negp = scratch_dir / "fpe_gam_negp.fort.18"
    l_d = list(base_f18_lines)
    l_d[0] = hdr_q[:24] + f"{1.6667:12.5E}" + hdr_q[36:]
    pvals_d = [float(l_d[prof_j2_idx][1 + 22 * k : 1 + 22 * (k + 1)]) for k in range(5)]
    pvals_d[2] = -1.0e-3
    l_d[prof_j2_idx] = " " + "".join(f"{v:22.14E}" for v in pvals_d)
    f18_gam_negp.write_text("\n".join(l_d) + "\n")

    # Case E: NaN token in geometry line
    f18_nan = scratch_dir / "fpe_nan.fort.18"
    l_e = list(base_f18_lines)
    l_e[1] = "                   NaN" + l_e[1][22:]
    f18_nan.write_text("\n".join(l_e) + "\n")

    for tag_fpe, bad_f18 in [
        ("r00_zero", f18_r00_zero),
        ("no_r00", f18_no_r00),
        ("phip_zero", f18_phip_zero),
        ("gam_negp", f18_gam_negp),
        ("nan_geom", f18_nan),
    ]:
        rc_f, out_f, err_f, _ = run_cmd(
            [str(ck_fpe_bin), "--nsurf", "4", "--tsv", str(bad_f18)], expect_ok=False
        )
        require(
            rc_f > 0 and rc_f != 136 and "Floating point exception" not in err_f and "SIGFPE" not in err_f,
            f"FPE case {tag_fpe} crashed with signal instead of clean error (rc={rc_f}): {err_f!r}",
        )
        require(
            "TERPSICHORE INPUT ERROR:" in err_f,
            f"FPE case {tag_fpe} missing TERPSICHORE INPUT ERROR: {err_f!r}",
        )

    print("  PASS: fail-closed env var, --deck overrides/INSOL/row-length, FPE safety, & CLI checks")


if __name__ == "__main__":
    main()
