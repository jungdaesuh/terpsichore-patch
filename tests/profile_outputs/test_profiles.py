"""Exercise published solver outputs with flat pressure and invalid volume.

Pass an externally built production executable and a durable scratch directory.
Optional --baseline checks ordinary nonzero-gradient displacement and eigenvalue
compatibility against the executable before the correction.
"""
import argparse
import array
import math
from pathlib import Path
import re
import struct
import subprocess


def record(handle):
    size = struct.unpack('=i', handle.read(4))[0]
    data = handle.read(size)
    assert struct.unpack('=i', handle.read(4))[0] == size
    return data


def run(executable, directory, equilibrium, deck):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'fort.18').write_text('\n'.join(equilibrium) + '\n')
    (directory / 'deck').write_text('\n'.join(deck) + '\n')
    with (directory / 'deck').open() as deck_input:
        result = subprocess.run([str(executable)], stdin=deck_input,
                                cwd=directory, text=True, capture_output=True,
                                timeout=120)
    (directory / 'stdout').write_text(result.stdout)
    (directory / 'stderr').write_text(result.stderr)
    return result


def outputs(directory):
    with (directory / 'fort.23').open('rb') as handle:
        ni, _, _, _, _, lmns = struct.unpack('=6i', record(handle))
        record(handle)
        block = record(handle)
    data = array.array('d', block[lmns * 8:])
    nvi = (len(data) // lmns - 2) // 3
    rmu = data[-lmns * nvi:]
    assert all(math.isfinite(x) for x in rmu), 'nonfinite parallel displacement'
    text = (directory / 'stdout').read_text()
    eigenvalue = float(re.search(r'EIGENVALUE FROM WP / WK =\s*(\S+)', text)[1])
    growth = float(re.search(r'GROWTH RATE =\s*(\S+)', text)[1])
    assert math.isfinite(eigenvalue) and math.isfinite(growth)
    assert ni > 0
    return eigenvalue, rmu


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True, type=Path)
    parser.add_argument('--scratch', required=True, type=Path)
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--model', type=int, choices=(0, 1, 2, 3), default=0)
    args = parser.parse_args()
    fixture = Path(__file__).resolve().parents[1] / 'axisymmetric_wall'
    original = (fixture / 'fort.18').read_text().splitlines()
    deck = (fixture / 'axisym_wall.data').read_text().splitlines()
    mpnt = int(original[0][60:64])
    ns = int(original[0][64:68])
    start = 1 + 2 * mpnt * ns
    assert len(original) - start == ns
    model_row = next(i for i, line in enumerate(deck) if 'MODELK =' in line)
    deck[model_row] = deck[model_row][:71] + f'{args.model:6d}'
    pressure = next(i + 1 for i, line in enumerate(deck) if 'LEQVPL' in line)
    deck[pressure] = deck[pressure][:36] + f'{2:12d}'
    control_dir = args.scratch / 'control'
    result = run(args.executable, control_dir, original, deck)
    assert result.returncode == 0, result.stderr
    control, control_rmu = outputs(control_dir)
    if args.baseline:
        baseline_dir = args.scratch / 'baseline'
        result = run(args.baseline, baseline_dir, original, deck)
        assert result.returncode == 0, result.stderr
        expected, expected_rmu = outputs(baseline_dir)
        assert math.isclose(control, expected, rel_tol=1.e-7)
        assert len(control_rmu) == len(expected_rmu)
        assert all(math.isclose(a, b, rel_tol=1.e-7, abs_tol=1.e-9)
                   for a, b in zip(control_rmu, expected_rmu)), 'ordinary displacement changed'
    flat = original.copy()
    for i in range(ns // 2 - 2, ns // 2 + 3):
        row = flat[start + i]
        flat[start + i] = row[:45] + original[start + ns // 2][45:67] + row[67:]
    flat_dir = args.scratch / 'flat'
    result = run(args.executable, flat_dir, flat, deck)
    if args.model == 3:
        assert result.returncode != 0, 'undefined KO flat-gradient output accepted'
        assert 'zero pressure gradient in KO parallel displacement' in result.stdout
        assert 'GROWTH RATE =' not in result.stdout
    else:
        assert result.returncode == 0, result.stderr
        outputs(flat_dir)
    for name, volume in [('negative', -1.), ('zero', 0.)]:
        invalid = original.copy()
        for i in range(start, len(invalid)):
            row = invalid[i]
            invalid[i] = row[:89] + f'{volume * abs(float(row[89:111])):22.14E}'
        result = run(args.executable, args.scratch / name, invalid, deck)
        assert result.returncode != 0, f'{name} volume was accepted'
        assert 'plasma volume must be finite and positive' in result.stdout
        assert 'GROWTH RATE =' not in result.stdout, 'invalid growth published'
    compatibility = ('ordinary displacement preserved' if args.baseline
                     else 'ordinary outputs finite')
    print(f'PASS: model {args.model}; flat-pressure contract; '
          f'{compatibility}; invalid volumes rejected')


if __name__ == '__main__':
    main()
