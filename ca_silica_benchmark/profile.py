#!/usr/bin/env python3
"""Measure Ca charge density normal to the two silica faces."""

import argparse
import csv
from pathlib import Path

import numpy as np


def relative_z(z, origin, period):
    return (z-origin+period/2) % period-period/2


def frame_histograms(si_z, ca_z, period, edges, quantile):
    phase = np.exp(2j*np.pi*si_z/period).mean()
    if abs(phase) < 0.1:
        raise ValueError('Silicon does not define a compact slab along z')
    center = np.angle(phase)*period/(2*np.pi)
    si = relative_z(si_z, center, period)
    ca = relative_z(ca_z, center, period)
    lower, upper = np.quantile(si, [1-quantile, quantile])
    distances = [lower-ca[ca < 0], ca[ca >= 0]-upper]
    histograms = [np.histogram(d, edges)[0] for d in distances]
    if sum(h.sum() for h in histograms) != len(ca):
        raise ValueError('Profile grid failed to cover all Ca ions')
    return histograms


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('structure')
    parser.add_argument('trajectory')
    parser.add_argument('--last-ps', type=float, default=1000)
    parser.add_argument('--bin-a', type=float, default=0.1)
    parser.add_argument('--si-quantile', type=float, default=0.99)
    parser.add_argument('--reference-csv', type=Path,
                        help='Optional digitization with headers z_A,rho_e_A3')
    parser.add_argument('--out', type=Path, default=Path('ca_profile'))
    args = parser.parse_args()
    if args.last_ps <= 0 or args.bin_a <= 0 or not 0.5 < args.si_quantile <= 1:
        parser.error('Time and bin width must be positive, with 0.5 < Si quantile <= 1')

    import MDAnalysis as mda
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    universe = mda.Universe(args.structure, args.trajectory)
    silicon = universe.select_atoms('resname SIL and name SI')
    calcium = universe.select_atoms('resname CA and name CA')
    if len(calcium) != 8 or not len(silicon):
        raise ValueError(f'Expected 8 Ca and slab silicon, found {len(calcium)} Ca and {len(silicon)} Si')
    end = universe.trajectory[-1].time
    start = end-args.last_ps
    if universe.trajectory[0].time > start+1e-4:
        raise ValueError('Trajectory is shorter than the requested window. Set --last-ps for a smoke run.')
    box = universe.dimensions.copy()
    if not np.allclose(box[3:], 90):
        raise ValueError('This analysis requires an orthorhombic cell')
    n_half = int(np.ceil(box[2]/args.bin_a))
    edges = np.arange(-n_half, n_half+1)*args.bin_a
    z = (edges[:-1]+edges[1:])/2
    frames = []
    for frame in universe.trajectory:
        if frame.time < start-1e-4:
            continue
        if not np.allclose(frame.dimensions, box, atol=1e-3):
            raise ValueError('This analysis assumes a fixed-volume cell')
        frames.append(frame_histograms(silicon.positions[:, 2], calcium.positions[:, 2],
                                       box[2], edges, args.si_quantile))
    if len(frames) < 2:
        raise ValueError('Need at least two sampled frames')

    # MDAnalysis returns Å. Normalize by one face area and bin width.
    charge = np.asarray(frames)*2.0
    rho = charge/(box[0]*box[1]*args.bin_a)
    lower, upper = rho.mean(axis=0)
    mean = (lower+upper)/2
    blocks = [block.mean(axis=(0, 1)) for block in np.array_split(rho, min(5, len(rho)))]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    names = ['z_A', 'mean_e_A3', 'lower_face_e_A3', 'upper_face_e_A3']
    names += [f'block_{i}_e_A3' for i in range(1, len(blocks)+1)]
    with args.out.with_suffix('.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(names)
        writer.writerows(zip(z, mean, lower, upper, *blocks))

    fig, ax = plt.subplots(figsize=(6.6, 4), layout='constrained')
    ax.axvspan(-4, 0, color='#e8dfeb', label='Slab side of Si edge')
    ax.plot(z, lower, color='#9eb6c5', lw=0.8, label='Individual faces')
    ax.plot(z, upper, color='#9eb6c5', lw=0.8)
    ax.plot(z, mean, color='#195174', label='Two-face average')
    if args.reference_csv:
        ref = np.genfromtxt(args.reference_csv, delimiter=',', names=True)
        ax.plot(ref['z_A'], ref['rho_e_A3'], color='#c34534', label='Fig. 6a digitization')
    ax.axvline(2.2, color='#c34534', ls='--', lw=1.1, label='Reported Ca layer at 2.2 Å')
    ax.set(xlim=(-4, 10), ylim=(0, None), xlabel='Distance outward from silicon edge (Å)',
           ylabel=r'Ca$^{2+}$ charge density ($e$ Å$^{-3}$)')
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(args.out.with_suffix('.png'), dpi=180)

    def peak(profile):
        region = np.flatnonzero((z >= -2) & (z <= 8))
        if not len(region) or not np.any(profile[region]):
            return 'absent'
        i = region[np.argmax(profile[region])]
        return f'{z[i]:.2f} Å ({profile[i]:.4f} e/Å³)'

    print(f'{len(rho)} frames from {start:g} to {end:g} ps; Si edge quantile {args.si_quantile:g}')
    print(f'Ca per face: {charge.sum(axis=(0, 2))/len(rho)/2}; total charge +{charge.sum()/len(rho):g} e')
    print(f'Peak near interface: {peak(mean)}. Fig. 6a target position: ~2.2 Å.')
    print('Block peaks:', ', '.join(peak(block) for block in blocks))


if __name__ == '__main__':
    main()
