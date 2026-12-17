#!/usr/bin/env python3
"""Solvate the delivered slab and install exactly eight Ca2+ counterions."""

import argparse
from pathlib import Path
import random
import subprocess


def gro_xyz(line):
    return tuple(float(line[i:i+8]) for i in (20, 28, 36))


def minimum_image_distance_squared(a, b, box):
    delta = (x-y for x, y in zip(a, b))
    return sum((d-length*round(d/length))**2 for d, length in zip(delta, box))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gmx', default='gmx_mpi')
    parser.add_argument('--seed', type=int, default=12841)
    parser.add_argument('--out', type=Path, default=Path('run'))
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    source = Path(__file__).resolve().parent
    template = (source/'topol.top').read_text()
    (args.out/'silica.itp').write_bytes((source/'silica.itp').read_bytes())
    wet = args.out/'water_only.gro'
    subprocess.run([args.gmx, 'solvate', '-cp', str(source/'slab.gro'),
                    '-cs', 'spc216.gro', '-o', str(wet)], check=True)

    lines = wet.read_text().splitlines()
    atoms = lines[2:-1]
    box = tuple(map(float, lines[-1].split()))
    slab_count = int((source/'slab.gro').read_text().splitlines()[1])
    slab = atoms[:slab_count]
    solvent = atoms[slab_count:]
    waters = [solvent[i:i+3] for i in range(0, len(solvent), 3)]
    if not all(len(w) == 3 and all(a[5:10].strip() == 'SOL' for a in w)
               and w[0][10:15].strip() == 'OW' for w in waters):
        raise ValueError('Expected consecutive three-site SOL molecules after the slab')
    oxygen = [gro_xyz(w[0]) for w in waters]
    # The slab is centered at z=3.2 nm. First place all ions in the middle
    # of the water gap, with at least 0.55 nm between starting ion positions.
    candidates = [i for i, p in enumerate(oxygen) if min(p[2], box[2]-p[2]) < 0.8]
    random.Random(args.seed).shuffle(candidates)
    chosen = []
    for i in candidates:
        if all(minimum_image_distance_squared(oxygen[i], oxygen[j], box) >= 0.55**2
               for j in chosen):
            chosen.append(i)
            if len(chosen) == 8:
                break
    if len(chosen) != 8:
        raise ValueError('Could not place eight separated ions in the central water gap')
    chosen = set(chosen)

    coordinates = list(slab)
    for i, water in enumerate(waters):
        if i not in chosen:
            coordinates.extend(water)
    for j, i in enumerate(sorted(chosen), 1):
        x, y, z = oxygen[i]
        coordinates.append(f'{j:5d}{"CA":<5}{"CA":>5}{0:5d}{x:8.3f}{y:8.3f}{z:8.3f}')
    coordinates = [f'{line[:15]}{i%100000:5d}{line[20:]}'
                   for i, line in enumerate(coordinates, 1)]
    (args.out/'system.gro').write_text('\n'.join([
        'Hydrated silica with 8 Ca2+', str(len(coordinates)), *coordinates, lines[-1], '',
    ]))
    (args.out/'topol.top').write_text(template + f'SOL {len(waters)-8}\nCA 8\n')
    wet.unlink()
    print(f'{len(coordinates)} atoms including {len(waters)-8} waters and 8 calcium ions')


if __name__ == '__main__':
    main()
