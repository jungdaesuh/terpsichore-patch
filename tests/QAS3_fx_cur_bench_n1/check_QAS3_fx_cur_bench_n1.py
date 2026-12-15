#!/usr/bin/env python3
"""Check the stable, labelled fields of a QAS3 TERPSICHORE run.

The solver uses a documented fixed seed for its inverse-iteration vector.
Iteration counts and low-amplitude PARVEC rows can still vary across numerical
toolchains, so they are not exact-string regression fields.  This oracle
requires the seed receipt, a bounded converged run, and both residual receipts
-- the Frobenius backward error and the gating relative residual
|AX-LBX|/(|L||BX|) -- to be present, finite and nonnegative.  The backward
error must meet the stock deck's EPSPAM tolerance.  The relative residual
must meet sqrt(EPSPAM).  Both printed limits must match these values, and
runs with a TERPS_RELGATE override are outside this stock regression.
The oracle checks discrete mode data exactly and compares selected physics
fields with tolerances tied to their printed precision.

Float comparisons use ``abs(actual - expected) <= max(abs_tol,
rel_tol * max(abs(actual), abs(expected)))``.  The tolerances below are part of
the test contract:

* six-significant-digit eigenvalue/energy fields: ``2e-5`` relative,
  ``1e-9`` absolute;
* the higher-precision WP/WK eigenvalue and growth fields: ``2e-7`` relative,
  ``2e-10`` absolute;
* wall coordinates: ``5e-5`` absolute and relative;
* selected four-significant-digit PARVEC amplitudes: ``5e-3`` relative,
  ``5e-8`` absolute.

Timing lines are deliberately not parsed.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import math
from pathlib import Path
import re
import sys


NUMBER = r"[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[EeDd][+-]?\d+)?"
INTEGER = r"[+-]?\d+"
NUMBER_PATTERN = re.compile(NUMBER)
INTEGER_PATTERN = re.compile(INTEGER)

PARVEC_HEADER = "PARVEC: LC, MS(LC), NS(LC), XIMAX, ETAMAX"
OCCUPANCY_HEADER = (
    "Modes in the Stability Table in which Xi,Eta Fourier Amplitude exceeds:"
)
WALL_HEADER = (
    "INTERIOR WALL|INTERIOR PVI|EXTERIOR PVI|EXTERIOR WALL|WALL / PVI"
)
# PAMERA's gating receipt, printed by OUTEIG right after the backward error.
RELATIVE_RESIDUAL_PATTERN = re.compile(
    r"RELATIVE EIGEN-RESIDUAL \|AX-LBX\|/\(\|L\|\|BX\|\) =\s+(" + NUMBER + r")"
    r" PUBLICATION GATE SQRT\(EPSPAM\) =\s+(" + NUMBER + r")"
)

# The rows are keyed by the solver's printed (LC, MS(LC), NS(LC)) identity.
PARVEC_REGRESSION_KEYS = (
    (86, 2, 1),
    (85, 1, 1),
    (74, 1, -1),
    (64, 1, -2),
)
SIX_DIGIT_TOLERANCE = (2e-5, 1e-9)
HIGH_PRECISION_TOLERANCE = (2e-7, 2e-10)
WALL_TOLERANCE = (5e-5, 5e-5)
PARVEC_TOLERANCE = (5e-3, 5e-8)
EXPECTED_RANDOM_SEED = 104729
# QAS3_fx_cur_bench_n1.data, NEV/NITMAX/AL0/EPSPAM card.  Both limits
# are exactly representable at the precision used for the printed receipts.
EXPECTED_EPSPAM = 1.0e-4
EXPECTED_PUBLICATION_GATE = math.sqrt(EXPECTED_EPSPAM)


@dataclass(frozen=True)
class ParsedQAS3Output:
    eigenvalue_shift: float
    rayleigh_quotient: float
    eigenvalue_normalization: float
    max_iterations: int
    iterations_done: int
    negative_eigenvalues: int
    negative_x_pivots: int
    negative_y_pivots: int
    nonconverged_x: int
    nonconverged_y: int
    wp: float
    wk: float
    eigenvalue_ratio: float
    growth_rate: float
    wall_positions: tuple[float, ...]
    lambda_mode_count: int
    parvec: dict[tuple[int, int, int], tuple[float, float]]
    occupancy_threshold: float
    occupancy_count: int
    occupancy: dict[int, tuple[int, ...]]


def normalized(line: str) -> str:
    """Collapse output whitespace while retaining labels and punctuation."""

    return " ".join(line.split())


def normalized_pipe_label(line: str) -> str:
    """Normalize whitespace around the vertical bars in a table label."""

    return normalized(line).replace(" |", "|").replace("| ", "|")


def parse_number(token: str, description: str) -> float:
    if NUMBER_PATTERN.fullmatch(token) is None:
        raise ValueError(f"{description} is not a floating-point value: {token!r}")
    value = float(token.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError(f"{description} is not finite: {token!r}")
    return value


def parse_integer(token: str, description: str) -> int:
    if INTEGER_PATTERN.fullmatch(token) is None:
        raise ValueError(f"{description} is not an integer: {token!r}")
    return int(token)


def labelled_scalar(
    text: str, label: str, source: Path, integer: bool = False
) -> float | int:
    values: list[str] = []
    for line in text.splitlines():
        if "=" not in line:
            continue
        left, right = line.split("=", 1)
        if normalized(left) == label:
            values.append(right.strip())
    if len(values) != 1:
        raise ValueError(
            f"{source}: expected one labelled field {label!r}, found {len(values)}"
        )
    if integer:
        return parse_integer(values[0], f"{source}: {label}")
    return parse_number(values[0], f"{source}: {label}")


def parse_wp_wk_ratio(text: str, source: Path) -> tuple[float, float, float]:
    pattern = re.compile(
        rf"WP = ({NUMBER}) WK = ({NUMBER}) "
        rf"EIGENVALUE FROM WP / WK = ({NUMBER})"
    )
    values: list[re.Match[str]] = []
    for line in text.splitlines():
        match = pattern.fullmatch(normalized(line))
        if match is not None:
            values.append(match)
    if len(values) != 1:
        raise ValueError(
            f"{source}: expected one labelled WP/WK line, found {len(values)}"
        )
    match = values[0]
    return (
        parse_number(match.group(1), f"{source}: WP"),
        parse_number(match.group(2), f"{source}: WK"),
        parse_number(match.group(3), f"{source}: eigenvalue from WP / WK"),
    )


def parse_wall_positions(text: str, source: Path) -> tuple[float, ...]:
    lines = text.splitlines()
    header_indices = [
        index
        for index, line in enumerate(lines)
        if normalized_pipe_label(line) == WALL_HEADER
    ]
    if len(header_indices) != 1:
        raise ValueError(
            f"{source}: expected one wall-position label, found {len(header_indices)}"
        )
    index = header_indices[0] + 1
    while index < len(lines) and not lines[index].strip():
        index += 1
    if index == len(lines):
        raise ValueError(f"{source}: wall-position label has no data row")
    tokens = lines[index].split()
    if len(tokens) != 5:
        raise ValueError(
            f"{source}: wall-position row has {len(tokens)} fields, expected 5"
        )
    return tuple(
        parse_number(token, f"{source}: wall position {field_index}")
        for field_index, token in enumerate(tokens, start=1)
    )


def parse_lambda_mode_count(text: str, source: Path) -> int:
    pattern = re.compile(
        r"Number of Modes in the Lambda Reconstruction Table:\s*(" + INTEGER + r")"
    )
    values: list[re.Match[str]] = []
    for line in text.splitlines():
        match = pattern.fullmatch(normalized(line))
        if match is not None:
            values.append(match)
    if len(values) != 1:
        raise ValueError(
            f"{source}: expected one lambda-reconstruction mode count, found {len(values)}"
        )
    match = values[0]
    return parse_integer(match.group(1), f"{source}: lambda-reconstruction mode count")


def parse_parvec(text: str, source: Path) -> dict[tuple[int, int, int], tuple[float, float]]:
    lines = text.splitlines()
    parsed: dict[tuple[int, int, int], tuple[float, float]] = {}
    header_count = 0
    for index, line in enumerate(lines):
        if normalized(line) != PARVEC_HEADER:
            continue
        header_count += 1
        row_index = index + 1
        while row_index < len(lines) and not lines[row_index].strip():
            row_index += 1
        if row_index == len(lines):
            raise ValueError(f"{source}: PARVEC label has no data row")
        tokens = lines[row_index].split()
        if len(tokens) != 5:
            raise ValueError(
                f"{source}: PARVEC row after label has {len(tokens)} fields, expected 5"
            )
        key = (
            parse_integer(tokens[0], f"{source}: PARVEC LC"),
            parse_integer(tokens[1], f"{source}: PARVEC MS"),
            parse_integer(tokens[2], f"{source}: PARVEC NS"),
        )
        if key in parsed:
            raise ValueError(f"{source}: duplicate PARVEC key {key}")
        parsed[key] = (
            parse_number(tokens[3], f"{source}: PARVEC XIMAX {key}"),
            parse_number(tokens[4], f"{source}: PARVEC ETAMAX {key}"),
        )
    if header_count == 0:
        raise ValueError(f"{source}: no PARVEC labels found")
    return parsed


def parse_occupancy(
    text: str, source: Path
) -> tuple[float, int, dict[int, tuple[int, ...]]]:
    lines = text.splitlines()
    header_indices = [
        index for index, line in enumerate(lines) if normalized(line) == OCCUPANCY_HEADER
    ]
    if len(header_indices) != 1:
        raise ValueError(
            f"{source}: expected one occupancy label, found {len(header_indices)}"
        )

    threshold_index = header_indices[0] + 1
    while threshold_index < len(lines) and not lines[threshold_index].strip():
        threshold_index += 1
    if threshold_index == len(lines):
        raise ValueError(f"{source}: occupancy label has no threshold row")
    threshold_tokens = lines[threshold_index].split()
    if len(threshold_tokens) != 2:
        raise ValueError(
            f"{source}: occupancy threshold row has {len(threshold_tokens)} fields, expected 2"
        )
    threshold = parse_number(threshold_tokens[0], f"{source}: occupancy threshold")
    count = parse_integer(threshold_tokens[1], f"{source}: occupancy count")

    occupancy: dict[int, tuple[int, ...]] = {}
    for line in lines[threshold_index + 1 :]:
        tokens = line.split()
        if len(tokens) < 2:
            if occupancy:
                break
            continue
        attached_mode = re.fullmatch(r"([01])(-\d+)", tokens[-1])
        if attached_mode is None:
            bits = tokens[:-1]
            mode_n = tokens[-1]
        else:
            bits = [*tokens[:-1], attached_mode.group(1)]
            mode_n = attached_mode.group(2)
        if any(bit not in {"0", "1"} for bit in bits):
            break
        if INTEGER_PATTERN.fullmatch(mode_n) is None:
            break
        mode_number = parse_integer(mode_n, f"{source}: occupancy mode number")
        if mode_number in occupancy:
            raise ValueError(f"{source}: duplicate occupancy mode number {mode_number}")
        occupancy[mode_number] = tuple(int(bit) for bit in bits)
    if not occupancy:
        raise ValueError(f"{source}: no occupancy rows found")
    return threshold, count, occupancy


def parse_output(source: Path) -> ParsedQAS3Output:
    text = source.read_text(encoding="utf-8")
    wp, wk, eigenvalue_ratio = parse_wp_wk_ratio(text, source)
    occupancy_threshold, occupancy_count, occupancy = parse_occupancy(text, source)
    return ParsedQAS3Output(
        eigenvalue_shift=labelled_scalar(
            text, "EIGENVALUE SHIFT", source
        ),
        rayleigh_quotient=labelled_scalar(
            text, "RAYLEIGH QUOTIENT", source
        ),
        eigenvalue_normalization=labelled_scalar(
            text, "EIGENVALUE FROM NORMALIZATION", source
        ),
        max_iterations=labelled_scalar(
            text, "MAX. NUMBER OF ITERATIONS", source, integer=True
        ),
        iterations_done=labelled_scalar(
            text, "ITERATIONS DONE", source, integer=True
        ),
        negative_eigenvalues=labelled_scalar(
            text, "NUMBER OF NEGATIVE EIGENVALUES", source, integer=True
        ),
        negative_x_pivots=labelled_scalar(
            text, "NUMBER OF NEGATIVE X - PIVOTS", source, integer=True
        ),
        negative_y_pivots=labelled_scalar(
            text, "NUMBER OF NEGATIVE Y - PIVOTS", source, integer=True
        ),
        nonconverged_x=labelled_scalar(
            text, "NUMBER OF NON CONVERGED X COMPONENTS", source, integer=True
        ),
        nonconverged_y=labelled_scalar(
            text, "NUMBER OF NON CONVERGED Y COMPONENTS", source, integer=True
        ),
        wp=wp,
        wk=wk,
        eigenvalue_ratio=eigenvalue_ratio,
        growth_rate=labelled_scalar(text, "GROWTH RATE", source),
        wall_positions=parse_wall_positions(text, source),
        lambda_mode_count=parse_lambda_mode_count(text, source),
        parvec=parse_parvec(text, source),
        occupancy_threshold=occupancy_threshold,
        occupancy_count=occupancy_count,
        occupancy=occupancy,
    )


def compare_float(
    name: str,
    actual: float,
    expected: float,
    relative_tolerance: float,
    absolute_tolerance: float,
) -> None:
    difference = abs(actual - expected)
    allowance = max(
        absolute_tolerance,
        relative_tolerance * max(abs(actual), abs(expected)),
    )
    if difference > allowance:
        raise ValueError(
            f"{name} differs: actual={actual:.12g}, expected={expected:.12g}, "
            f"allowed={allowance:.3g}"
        )


def compare_outputs(actual: ParsedQAS3Output, expected: ParsedQAS3Output) -> None:
    if actual.max_iterations != expected.max_iterations:
        raise ValueError(
            f"MAX. NUMBER OF ITERATIONS differs: actual={actual.max_iterations}, "
            f"expected={expected.max_iterations}"
        )
    if actual.max_iterations <= 0:
        raise ValueError("MAX. NUMBER OF ITERATIONS must be positive")
    if not 1 <= actual.iterations_done <= actual.max_iterations:
        raise ValueError(
            f"ITERATIONS DONE is outside [1, MAX]: actual={actual.iterations_done}, "
            f"max={actual.max_iterations}"
        )
    if actual.nonconverged_x != 0 or actual.nonconverged_y != 0:
        raise ValueError(
            "non-converged components are present: "
            f"X={actual.nonconverged_x}, Y={actual.nonconverged_y}"
        )
    if actual.negative_eigenvalues != 0:
        raise ValueError(
            "the QAS3 lower-bound shift did not produce zero negative eigenvalues: "
            f"NEGEIG={actual.negative_eigenvalues}"
        )
    if actual.wk == 0:
        raise ValueError("WK must be nonzero for the WP / WK eigenvalue")
    if not actual.eigenvalue_shift < actual.eigenvalue_ratio:
        raise ValueError(
            "the eigenvalue shift is not below the reported WP/WK eigenvalue: "
            f"shift={actual.eigenvalue_shift}, eigenvalue={actual.eigenvalue_ratio}"
        )

    exact_fields = (
        (
            "NUMBER OF NEGATIVE EIGENVALUES",
            actual.negative_eigenvalues,
            expected.negative_eigenvalues,
        ),
        (
            "NUMBER OF NEGATIVE X - PIVOTS",
            actual.negative_x_pivots,
            expected.negative_x_pivots,
        ),
        (
            "NUMBER OF NEGATIVE Y - PIVOTS",
            actual.negative_y_pivots,
            expected.negative_y_pivots,
        ),
        (
            "NUMBER OF NON CONVERGED X COMPONENTS",
            actual.nonconverged_x,
            expected.nonconverged_x,
        ),
        (
            "NUMBER OF NON CONVERGED Y COMPONENTS",
            actual.nonconverged_y,
            expected.nonconverged_y,
        ),
        (
            "lambda-reconstruction mode count",
            actual.lambda_mode_count,
            expected.lambda_mode_count,
        ),
        ("occupancy count", actual.occupancy_count, expected.occupancy_count),
    )
    for name, actual_value, expected_value in exact_fields:
        if actual_value != expected_value:
            raise ValueError(f"{name} differs: actual={actual_value}, expected={expected_value}")

    scalar_fields = (
        (
            "EIGENVALUE SHIFT",
            actual.eigenvalue_shift,
            expected.eigenvalue_shift,
            *SIX_DIGIT_TOLERANCE,
        ),
        (
            "RAYLEIGH QUOTIENT",
            actual.rayleigh_quotient,
            expected.rayleigh_quotient,
            *SIX_DIGIT_TOLERANCE,
        ),
        (
            "EIGENVALUE FROM NORMALIZATION",
            actual.eigenvalue_normalization,
            expected.eigenvalue_normalization,
            *SIX_DIGIT_TOLERANCE,
        ),
        ("WP", actual.wp, expected.wp, *SIX_DIGIT_TOLERANCE),
        ("WK", actual.wk, expected.wk, *SIX_DIGIT_TOLERANCE),
        (
            "EIGENVALUE FROM WP / WK",
            actual.eigenvalue_ratio,
            expected.eigenvalue_ratio,
            *HIGH_PRECISION_TOLERANCE,
        ),
        (
            "GROWTH RATE",
            actual.growth_rate,
            expected.growth_rate,
            *HIGH_PRECISION_TOLERANCE,
        ),
    )
    for name, actual_value, expected_value, relative_tolerance, absolute_tolerance in scalar_fields:
        compare_float(
            name,
            actual_value,
            expected_value,
            relative_tolerance,
            absolute_tolerance,
        )
    compare_float(
        "WP / WK consistency",
        actual.eigenvalue_ratio,
        actual.wp / actual.wk,
        *SIX_DIGIT_TOLERANCE,
    )

    if len(actual.wall_positions) != len(expected.wall_positions):
        raise ValueError("wall-position field count differs from the reference")
    for index in range(len(actual.wall_positions)):
        actual_position = actual.wall_positions[index]
        expected_position = expected.wall_positions[index]
        compare_float(
            f"wall position {index + 1}",
            actual_position,
            expected_position,
            *WALL_TOLERANCE,
        )

    if actual.occupancy != expected.occupancy:
        raise ValueError("stability-table occupancy differs from the reference")
    if actual.occupancy_threshold != expected.occupancy_threshold:
        raise ValueError(
            "stability-table occupancy threshold differs: "
            f"actual={actual.occupancy_threshold}, expected={expected.occupancy_threshold}"
        )

    for key in PARVEC_REGRESSION_KEYS:
        if key not in actual.parvec:
            raise ValueError(f"missing PARVEC regression key {key}")
        if key not in expected.parvec:
            raise ValueError(f"reference is missing PARVEC regression key {key}")
        actual_amplitudes = actual.parvec[key]
        expected_amplitudes = expected.parvec[key]
        if len(actual_amplitudes) != len(expected_amplitudes):
            raise ValueError(f"PARVEC amplitude count differs for key {key}")
        for component in range(len(actual_amplitudes)):
            actual_amplitude = actual_amplitudes[component]
            expected_amplitude = expected_amplitudes[component]
            compare_float(
                f"PARVEC {key} amplitude {component + 1}",
                actual_amplitude,
                expected_amplitude,
                *PARVEC_TOLERANCE,
            )

    actual_dominant_key = max(
        actual.parvec,
        key=lambda key: max(actual.parvec[key]),
    )
    expected_dominant_key = max(
        expected.parvec,
        key=lambda key: max(expected.parvec[key]),
    )
    if actual_dominant_key != expected_dominant_key:
        raise ValueError(
            f"dominant PARVEC key differs: actual={actual_dominant_key}, "
            f"expected={expected_dominant_key}"
        )


def check_solver_receipt(source: Path) -> None:
    text = source.read_text(encoding="utf-8")
    seed_pattern = re.compile(
        r"PAMERA INITIAL RANDOM SEED =\s*(\d+)\s+"
        r"RANDOM_SEED VECTOR SIZE =\s*(\d+)\s+POLICY = FIXED"
    )
    seed_matches = [
        match
        for line in text.splitlines()
        if (match := seed_pattern.fullmatch(normalized(line))) is not None
    ]
    if len(seed_matches) != 1:
        raise ValueError(
            f"{source}: expected one fixed random-seed receipt, "
            f"found {len(seed_matches)}"
        )
    seed = parse_integer(seed_matches[0].group(1), f"{source}: random seed")
    seed_size = parse_integer(
        seed_matches[0].group(2), f"{source}: random seed vector size"
    )
    if seed != EXPECTED_RANDOM_SEED:
        raise ValueError(
            f"{source}: random seed differs: actual={seed}, "
            f"expected={EXPECTED_RANDOM_SEED}"
        )
    if seed_size <= 0:
        raise ValueError(f"{source}: random seed vector size must be positive")

    if "TERPS_RELGATE" in text:
        raise ValueError(f"{source}: stock QAS3 requires the default publication gate")

    residual_pattern = re.compile(
        rf"CONVERGED IF ERROR SMALLER THEN\s+({NUMBER})\s+"
        rf"NORMALIZED GENERALIZED EIGEN-RESIDUAL =\s+({NUMBER})"
    )
    residual_matches = [
        match
        for line in text.splitlines()
        if (match := residual_pattern.fullmatch(normalized(line))) is not None
    ]
    if len(residual_matches) != 1:
        raise ValueError(
            f"{source}: expected one normalized residual receipt, "
            f"found {len(residual_matches)}"
        )
    tolerance = parse_number(
        residual_matches[0].group(1), f"{source}: residual tolerance"
    )
    residual = parse_number(
        residual_matches[0].group(2), f"{source}: normalized residual"
    )
    if tolerance != EXPECTED_EPSPAM:
        raise ValueError(
            f"{source}: residual tolerance differs from stock EPSPAM: "
            f"actual={tolerance}, expected={EXPECTED_EPSPAM}"
        )
    if residual < 0:
        raise ValueError(
            f"{source}: normalized residual must be nonnegative: "
            f"residual={residual}"
        )
    if residual > EXPECTED_EPSPAM:
        raise ValueError(
            f"{source}: normalized residual exceeds tolerance: "
            f"residual={residual}, tolerance={tolerance}"
        )

    # The backward error above is a receipt only: on this deck the pencil
    # Frobenius norm dominates its denominator, so it barely moves when the
    # eigenvalue is wrong.  Publication is gated on the relative residual
    # against the stock deck's sqrt(EPSPAM).
    relative_matches = [
        match
        for line in text.splitlines()
        if (match := RELATIVE_RESIDUAL_PATTERN.fullmatch(normalized(line)))
        is not None
    ]
    if len(relative_matches) != 1:
        raise ValueError(
            f"{source}: expected one relative eigen-residual receipt, "
            f"found {len(relative_matches)}"
        )
    relative_residual = parse_number(
        relative_matches[0].group(1), f"{source}: relative eigen-residual"
    )
    publication_gate = parse_number(
        relative_matches[0].group(2), f"{source}: publication gate"
    )
    if relative_residual < 0:
        raise ValueError(
            f"{source}: relative eigen-residual must be nonnegative: "
            f"residual={relative_residual}"
        )
    if publication_gate != EXPECTED_PUBLICATION_GATE:
        raise ValueError(
            f"{source}: publication gate differs from stock sqrt(EPSPAM): "
            f"actual={publication_gate}, expected={EXPECTED_PUBLICATION_GATE}"
        )
    if relative_residual > EXPECTED_PUBLICATION_GATE:
        raise ValueError(
            f"{source}: relative eigen-residual exceeds the publication gate: "
            f"residual={relative_residual}, gate={publication_gate}"
        )


def main(arguments: Sequence[str]) -> int:
    if len(arguments) != 3:
        print(f"usage: {arguments[0]} ACTUAL_OUTPUT REFERENCE_OUTPUT", file=sys.stderr)
        return 2
    actual_path = Path(arguments[1])
    reference_path = Path(arguments[2])
    try:
        actual = parse_output(actual_path)
        expected = parse_output(reference_path)
        check_solver_receipt(actual_path)
        compare_outputs(actual, expected)
    except (OSError, ValueError) as error:
        print(f"QAS3 regression check failed: {error}", file=sys.stderr)
        return 1
    print("QAS3 regression check passed: stable labelled fields match; timing is ignored.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
