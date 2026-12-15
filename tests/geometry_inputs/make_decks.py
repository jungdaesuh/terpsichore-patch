#!/usr/bin/env python3
"""Derive geometry regressions from the bundled fixed-width deck."""
from pathlib import Path
import sys

source = Path(sys.argv[1]).read_text().splitlines(keepends=True)
out = Path(sys.argv[2])
for name, mm, nmin, nmax, selector in (
    ('source_high_m', 7, -10, 10, 0),
    ('source_high_n', 14, -4, 4, 0),
    ('wide_mapping', 14, -31, 31, 0),
    ('solovev_radius', 14, 0, 0, 1),
    ('solovev_flux', 14, 0, 0, 2),
    ('solovev_3d_mapping', 7, -1, 1, 2),
    ('invalid_selector', 14, 0, 0, 3),
    ('solovev_small_mapping', 3, 0, 0, 1),
):
    rows = source[:]
    rows[3] = '     ' + ''.join(f'{v:6d}' for v in (mm,nmin,nmax,4,1,1,1,selector)) + '\n'
    if name == 'wide_mapping':
        rows[6] = rows[6].replace('    73', '    97').replace('     38', '     64')
    if selector:
        rows[6] = '     ' + ''.join(f'{v:6d}' for v in (91,7 if name=='solovev_3d_mapping' else 1,0,4920,1065)) + f'{230:7d}{38:7d}\n'
        rows[46] = rows[46].replace('1.6001e+00','1.0000e+00')
        # One toroidal period; m=2..4 displacement harmonics, n=1.
        rows[56] = rows[56][:-2] + '1\n'
    eqrows = []
    for n in range(nmin,nmax+1):
        if name == 'wide_mapping' and abs(n) > 10:
            # Keep a sparse mapping with active modes on both sides of the
            # VMEC file's toroidal limit. The source spectrum is unchanged.
            flags = [int(m == 1 and abs(n) in (30, 31)) for m in range(37)]
            eqrows.append('     ' + ''.join(f'{v:2d}' for v in flags) + f'{n:3d}\n')
            continue
        eqrows.append('     '+''.join(f'{int(m>0 or n>=0):2d}' for m in range(37))+f'{n:3d}\n')
    stabrow = '     '+''.join(f'{int(2<=m<=4):2d}' for m in range(56))+'\n'
    rows = rows[:12] + eqrows + rows[33:61] + [stabrow] + rows[90:]
    (out / (name+'.data')).write_text(''.join(rows))
