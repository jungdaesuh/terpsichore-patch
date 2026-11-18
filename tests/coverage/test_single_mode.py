"""Full single-mode solves must give the same result at both print levels."""
from pathlib import Path
import re
import subprocess
import sys


solver, fixture, scratch = map(Path, sys.argv[1:])
deck = (fixture / "axisym_wall.data").read_text().splitlines()
print_row = next(i + 1 for i, line in enumerate(deck) if "LLHSPR" in line)
mode_row = next(i + 3 for i, line in enumerate(deck)
                if "TABLE OF FOURIER COEFFIENTS FOR STABILITY" in line)
assert deck[mode_row].split()[:15] == ["1"] * 15
# Retain the m=2 entry in this n=1 row and preserve the deck's fixed columns.
deck[mode_row] = deck[mode_row][:6] + "0 0 1 " + "0 " * 12 + deck[mode_row][36:]
reference = None
for name, lhs, rhs in [("quiet", 0, 0), ("left", 9, 0), ("right", 0, 9)]:
    case = scratch / ("single_mode_" + name)
    case.mkdir()
    (case / "fort.18").symlink_to(fixture / "fort.18")
    deck[print_row] = f"{lhs:12d}{rhs:12d}" + deck[print_row][24:]
    deck_path = case / "deck.data"
    deck_path.write_text("\n".join(deck) + "\n")
    with deck_path.open() as deck_input:
        run = subprocess.run([solver], cwd=case, stdin=deck_input,
                             text=True, capture_output=True)
    if run.returncode:
        raise RuntimeError(run.stderr + run.stdout[-2000:])
    value = float(re.search(r"EIGENVALUE FROM WP / WK =\s*(\S+)", run.stdout)[1])
    if reference is None:
        reference = value
        assert abs(value - 0.386510278) < 1e-6, value
    assert value == reference, (name, value, reference)
    if lhs or rhs:
        report = (case / "fort.16").read_text()
        header = "LHSMAT:       A,C,D" if lhs else "LHSMAT1: AI,CC,DI"
        row = report.split(header, 1)[1].split("\n", 1)[1].lstrip().splitlines()[0]
        coefficient, surface = row.split()
        assert int(surface) == 1 and abs(float(coefficient)) < float("inf")
print("Single-mode matrix diagnostics passed")
