#!/usr/bin/env bash
set -euo pipefail

src=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ranks=${RANKS:-6}
threads=${THREADS:-2}
gmx=${GMX:-gmx_mpi}
work=${1:-run}
command -v "$gmx" >/dev/null
command -v mpirun >/dev/null

python3 "$src/prepare.py" --gmx "$gmx" --out "$work" --seed "${SEED:-12841}"
cd -- "$work"
mdrun() { mpirun -np "$ranks" "$gmx" mdrun -ntomp "$threads" -pin on -deffnm "$@"; }

"$gmx" grompp -f "$src/em.mdp" -c system.gro -r system.gro -p topol.top -o em.tpr -pp processed.top
mdrun em
"$gmx" grompp -f "$src/nvt.mdp" -c em.gro -r system.gro -p topol.top -o nvt.tpr
mdrun nvt
"$gmx" grompp -f "$src/md.mdp" -c nvt.gro -r system.gro -t nvt.cpt -p topol.top -o md.tpr
mdrun md
