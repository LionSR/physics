# Calculation scripts

Working scripts that produced `data/`. Run them inside `code/src`.

| Script | Purpose |
|---|---|
| `infinite_u.py OUT.csv` | exact 3x3: checks the parity relation (Eq. 2) and the folded circuit (Eq. 5) with random flux, then computes the dynamics at infinite repulsion (Fig. 2c). Under a minute |
| `protocol.py`, `sector.py` | gate sequence of the experiment; exact propagation at fixed particle numbers |
| `echo.py` | exact magnetization and double occupancy against the interaction phase (Fig. 2a,b). 4x4 needs about 10 GB and 20 minutes per phase |
| `foldchk.py` | checks of the folding relation on 4x4 and 6x6 one-particle matrices |
| `lib.py`, `fold6.py`, `foldsum.py`, `kern2.cpp` | expansion in interacting sites (Fig. 2d). Compile `g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp kern2.cpp -o kern`, set `KERN=./kern`, run `fold6.py L FLUX JT U K SHARD NSHARDS` for every K, then `foldsum.py` |

`foldchk.py` and the expansion use an equivalent frame in which spin up is described by holes. There the operator R of the paper appears site by site as a phase on the occupations of a particle and a hole.
