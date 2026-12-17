# Eight-Ca²⁺ amorphous silica benchmark

This GROMACS benchmark tests whether an adapted force field produces the calcium layer in Morales-García et al. Fig. 6a. The simulation cell has one periodically repeated hydroxylated silica slab, water, and eight Ca²⁺. There is no Na⁺, chloride, or DNA. The original model used BKS/Buckingham and DL_POLY. The GROMACS adaptation uses 12–6 Lennard-Jones terms throughout.

## Geometry and parameters

- Slab geometry comes from [the deposited BKS slab set](https://acs.figshare.com/articles/journal_contribution/16832688), file `BKS/5Kps/random/4OHnm2/5Kps_4OH_rand_006.xyz`. The deposited geometry was tiled 2 × 2 in plane, retaining its native lateral pitch of 2.101554 nm. Silica bonds were reconstructed with lateral minimum-image distances. Each Si is four-coordinate, each O has two neighbors before deprotonation, and each original H has one bond.
- The cell is **4.203108 × 4.203108 × 6.400 nm**, with the slab near z = 3.2 nm and water filling the space between periodic images. The slab has 2,504 atoms and two water-facing surfaces. Eight well-separated silanols with distinct Si atoms were deprotonated on each face. This gives −16e total and −0.453e/nm² per face. The paper's reported 0.835e/nm² corresponds to 16 charges divided by roughly one reported face area. Here the charge is defined per face and split explicitly across the two faces.
- Silica parameters are from [Emami et al., Tables 3 and 4](https://doi.org/10.1021/cm500365c). Each O–H removal is paired with changing its O from −0.675e to −0.900e and its Si from +1.100e to +0.725e. All three changes sum to −1e. Bond and angle force constants are converted to GROMACS's one-half convention. The topology uses the 0.168 nm Si–O equilibrium distance and excludes 1–2 and 1–3 nonbonded interactions. Si atoms have 1,000 kJ/mol/nm² position restraints throughout, with hydrogens and oxygens mobile.
- The Ca LJ values are σ = 0.226453 nm and ε = 2.338830 kJ/mol, from [Cruz-León et al. and their TIP3P files](https://github.com/bio-phys/ff-Mg-Ca-NucleicAcids). Water uses standard rigid TIP3P. Lorentz–Berthelot mixing gives Ca–water O (0.270757 nm, 1.22000 kJ/mol), Ca–bulk silica O (0.2867265 nm, 0.726929 kJ/mol), and Ca–silanol/siloxide O (0.2867265 nm, 1.092635 kJ/mol).
- The Ca–silica LJ cross terms are **untuned mixing-rule estimates**. The published Buckingham Ca–O(silica) term is a reference for later fitting. It uses a different silica charge model and cannot be inserted into stock [GROMACS 2026.4 mdrun](https://gromacs-manual.biophysics.kth.se/2026.4/reference-manual/functions/nonbonded-interactions.html). This benchmark tests the transferability of the mixed parameters.
- The attached Freeman paper uses calcite and SPC/E for its MD and refers the Ca–DNA cross terms to a separate appendix. Its 11-bp periodic duplex was neutralized with 11 Ca²⁺. This supports a −22e duplex in that study and leaves the original silica paper's DNA-only count unresolved.

## Run on Linux

From this directory, with GROMACS MPI and Open MPI available:

```bash
source /usr/local/gromacs-mpi/bin/GMXRC
./run.sh run
```

The script creates a fresh run directory. It uses `gmx solvate` to fill the roughly 4 nm gap, then replaces eight waters with calcium and writes the actual molecule counts. The reference build produced 2,632 waters and 10,408 atoms total. `spc216.gro` supplies starting positions and the topology supplies rigid TIP3P for dynamics. Matching the paper's 5,000 waters would require changing the geometry or liquid density.

The script runs minimization, 200 ps of NVT equilibration, and 6 ns of NVT production at 297 K with a 0.5 fs step and 1 ps trajectory output. The water fills the periodic gap, so it uses 3D PME with no vacuum correction. The script starts at 6 MPI ranks × 2 OpenMP threads. Set `RANKS=3 THREADS=4` if testing a different layout. `SEED` changes the initial Ca placements. For independent dynamics also change `gen-seed` in a copy of `nvt.mdp`. Inspect the minimization maximum force and equilibration energy and temperature before interpreting the production trajectory. Extend sampling if the face populations or block peaks are still drifting.

To extend a completed production trajectory by 2 ns from its checkpoint:

```bash
cd run
gmx_mpi convert-tpr -s md.tpr -extend 2000 -o md_extend.tpr
mpirun -np 6 gmx_mpi mdrun -s md_extend.tpr -deffnm md -cpi md.cpt -append -ntomp 2 -pin on
```

## Compare with Figure 6a

From this directory:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install MDAnalysis matplotlib
.venv/bin/python profile.py run/system.gro run/md.xtc --out run/ca_profile
```

The script uses the final 1 ns, unwraps the slab along z with a periodic center, and aligns each face to its outer 99th-percentile Si plane in each frame. It averages the two reflected profiles and also exports each face and five time blocks. The density is in e/Å³, with integral times area equal to +8e for the two-face average (+16e across both faces). The printed peak search spans −2 to +8 Å relative to the Si edge. The PNG marks the ~2.2 Å layer position reported in [the text describing Fig. 6a](https://pmc-oa-opendata.s3.amazonaws.com/PMC8397393.1/PMC8397393.1.pdf#page=8). A digitized reference curve can be overlaid with `--reference-csv` and columns `z_A,rho_e_A3` (Fig. 6a prints these quantities on vertical and horizontal axes, respectively).

Compare layer position and confinement first. The figure's peak is roughly 0.11 e/Å³ by visual reading. Peak height depends on bin width and the surface origin. Repeat with `--bin-a 0.2` and `--si-quantile 1` to see sensitivity to both. Use the per-face and time-block profiles to distinguish persistent layering from differences caused by individual sites or slow redistribution of eight ions.
