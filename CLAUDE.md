# CLAUDE.md — P3 Multizonal Aerosol Model (HiPerGator)

Context for Claude Code working on HiPerGator. Put this file in the folder that holds
the case folders, e.g. `/blue/bala1s/<user>/multizonal/` containing `room5x5/` and
`room5x5_particles/`.

## Project in one paragraph
We predict aerosol dispersal across connected indoor zones (rooms, halls, auditoriums)
that each have their own ceiling cassette ventilation unit. A multizonal well-mixed model
(paper in progress) is validated against **statistically overloaded Euler–Lagrange LES**:
Nek5000 (spectral-element LES, dynamic Smagorinsky) solves the airflow. ppiclF tracks
millions of one-way-coupled droplet nuclei (10 sizes, Langevin sub-grid velocity, Stokes
settling) so that source–sink statistics for every pair of locations come from one run
(Salinas et al. 2022, PRF; Krishnaprasad et al. 2025). PI/mentor: Krishna (K. A. Krishnaprasad).
Simulations are run by undergraduate Sami Latouf.

Roadmap: (1) single 5×5×3.2 m room (current); (2) four 5×5 rooms in a row, periodic in x;
(3) 2×2 rooms, periodic in x and z. Later stages need ppiclF periodicity and counters
for particles crossing periodic boundaries / zones.

## Cases
| folder | purpose | key settings |
|---|---|---|
| `room5x5/` | fluid-only spin-up (baseline, 40° vanes) | `userParam05 = 0`, no `startFrom`, `endTime = 600` |
| `room5x5_v2/` | fluid-only spin-up with 60° vanes (jets aimed more at the floor for the smaller room) | `userParam07 = 60`, `endTime = 100`; inlet 1.3254 m/s (same vertical velocity as 40°) |
| `room5x5_particles/` | particle stage, restarts from `room0.ini` = last field of `room5x5` | `userParam05 = 1`, 5 M particles, re-seeding every 1 s |
| `room5x5_particles_v2/` | periodic seeding: a fresh uniform batch every 0.1 s, batches accumulate | 60°, `userParam11 = 0.1` (interval), `userParam12 = 1000` (per batch), `userParam08 = 1000` (t = 0), top-up off, `endTime = 1440` |
| `room5x5_particles_periodic/` | room periodic in x and z (flow + particles), signed per-particle crossing counters | 60°, `P` faces in `room.box`, rprop 18/19 = net crossings in x/z, t = 0 seeding only (5 M) |
| `room5x5_periodic/` | fluid-only spin-up of the x/z-periodic room (same mesh as the periodic particle case) | 60°, `userParam05 = 0`, `startFrom = room0.ini` (v2 t = 100 s), `endTime = 100`, field every 2 s |

`base-case/`, `base-case2/` are the earlier failed attempts; `docs/base-case-to-room5x5.md` explains
why they failed and what room5x5 changed. Each `room5x5*` folder also has `test.batch` (hpg-dev,
32 ranks, 30 min) for 200-step smoke tests.

Each folder has a README.md. Read it before changing anything.

Geometry:
- Room box 30×19×30 elements (0 ≤ x,z ≤ 5 m, 0 ≤ y ≤ 3.2 m; **y is vertical**).
- Outlet box 4×3×4 elements (2.2–2.8 m in x and z, y 3.2–3.7 m) on top of the room.
- 17,148 elements in total, polynomial order lx1 = 6.
- Four inlet slots 0.055 × 0.44 m sit around the outlet. The inlet velocity is set in `userbc` from ACH (`userParam06`) and the vane angle (`userParam07`).

## Toolchain (do not mix)
```bash
module purge
module load gcc/14.2.0 openmpi/5.0.10
export NEK_SOURCE_ROOT=$HOME/codes/Nek5000   # Nek5000 master d083ef3 (the scripts default to this)
```
- Source clones live in the **home directory**, never in /blue: Nek5000 at `~/codes/Nek5000`,
  each case's ppiclF at `~/codes/ppiclF_<case folder name>`. The case scripts default to these paths.
- Each case builds its **own** ppiclF (`./build_ppiclf.sh`, github.com/dpzwick/ppiclF @ 72483db).
  `ppiclf_user.f` and `PPICLF_USER.h` are compiled *into* `libppiclF.a`. After editing
  them, re-run `./build_ppiclf.sh` and then `./makenek room`.
- Do NOT use the old shared `~/Nek5000` or `~/ppiclF` from 2022, and do not use Intel
  compilers. Mixing compilers caused earlier failures, e.g. gfortran-built
  libppiclF linked into Intel Nek → `_gfortran_*` undefined references.
- `genbox`/`genmap` come from `$NEK_SOURCE_ROOT/bin` (built by `setup_nek.sh`).

## Standard workflow
```bash
./setup_nek.sh        # once per user: clone Nek5000, build genbox/genmap
./build_ppiclf.sh     # per case
./make_mesh.sh        # room.box -> room.re2 + room.ma2; expect 19295 unique vertices
./makenek room        # -> ./nek5000 ; look for "Compilation successful" in build.log
sbatch room.batch     # account bala1s, qos bala1s-b (4-day limit), 1 node, 64 ranks
```
- Quick tests: `sbatch test.batch` (hpg-dev, `--qos=bala1s`, 32 ranks). Before it, copy `room.par`
  to `room.par.prod` and set `stopAt = numSteps`, `numSteps = 200`; restore afterwards.
  hpg-dev accepted `--qos=bala1s-b` on 2026-12-14 (`sbatch --qos=bala1s-b test.batch`); `bala1s` sat pending.
  A 200-step fluid test takes about 1.5 min (0.41 s/step on 32 ranks).
- The committed scripts in the older case folders lack the execute bit: run them as `bash ./makenek room`
  (or `chmod +x`). The two new particle folders are fixed.
- Never run `nek5000` on a login node. Compiling there is fine.
- Logs: `logfile_<jobid>.out`. Healthy start-up prints the line
  `room5x5: ACH 5.00 vane angle 40.0 deg -> inlet speed 1.7857 m/s`, and the CFL number `C=`
  stays below about 0.6. With particles you also see `PPICLF: -Global particles` and,
  every second, `room5x5: re-seeded particles N`.

## Rules that prevent known failures
1. **No `--distribution=cyclic:cyclic`** in Slurm scripts. The current Nek5000 file reader
   uses one aggregator per node and assumes each node holds a contiguous block of ranks. Cyclic placement gives
   `Error reading .re2 mesh ierr=<64*10>` (error 10 = NEKIO_RDERR_USRBUF).
2. **MPI ranks ≥ `lpmin` (32) in SIZE.** If the element count changes, update `lelg`,
   `lelx/lely/lelz` (room box only) in SIZE, `room.box`, and the geometry block at the top of
   `usrdat2` in `room.usr` together.
3. **Room and outlet meshes must conform.** The room-box x/z node lists must contain the outlet
   box nodes (2.2, 2.35, 2.5, 2.65, 2.8). Check that `make_mesh.sh` reports the expected number of
   unique vertices. If there are more, the boxes don't match.
4. **Regenerate `room.re2`/`room.ma2` after every `room.box` edit.**
5. **Particles per rank**: `PPICLF_LPART = 160000`. `room.usr` aborts if the particles per rank
   exceed LPART/2. 5 M particles needs 64 ranks; on 32 ranks use ≤ 2.5 M. Memory grows about
   1.2 GB/rank per 100k LPART.
6. **Fixed-form Fortran** (`.usr`, `ppiclf_user.f`): code must stay within column 72, and
   continuation lines take a character in column 6. Watch for names that clash with Nek
   common blocks: `xc`, `zc`, `wx`, `wy`, `wz` are already Nek arrays.
7. Particle restarts: run `./new_segment.sh segNN room0.f000XX parYYYYY.vtu` with a field file
   and a par file from the *same* time. Each segment runs in its own folder, because ppiclF restarts
   output numbering at 00001. The first `par00001.vtu` of a segment repeats the restart file
   (TIME = 0) and should be skipped.
8. Disk: each par file with 5 M particles is about 0.6 GB, written every 1 s. Check `/blue` quota
   (`blue_quota`) before long runs.
9. **Submitting from an interactive job** (e.g. the VS Code tunnel) leaks its `SLURM_*` step
   variables into the batch job, even with `--export=NONE`. srun then dies in seconds with
   `SLURM_MEM_PER_CPU ... SLURM_MEM_PER_NODE are mutually exclusive` or `Unable to satisfy cpu
   bind request`. Keep the `unset ${!SLURM_CPU_BIND*} ...` block before `srun` in every batch script.

## Code map (`room.usr`)
- `uservp` / `userf`: eddy viscosity plus a sponge/buffer in the outlet box.
- `userchk`:
  - dynamic Smagorinsky;
  - Langevin wall-damping functions f1–f3 (particles only);
  - inlet random-perturbation array;
  - ppiclF interpolation, integration and `parout` output;
  - re-seeding (`reseed_particles`).
- `userbc`: inlet velocity on the ceiling, using a tanh shape function times the inlet speed derived from ACH.
- `usrdat2`:
  - the geometry block ("USER DEFINED GEOMETRY");
  - room/outlet boundary conditions, with ceiling elements under the outlet found from their coordinates;
  - ppiclF initialisation: fresh seeding, or a restart from `parRST.vtu`.
- `ppiclf_user.f`: particle equations of motion and the Langevin model. Particles are removed at
  walls/outlet, and the exit location code goes into `iprop_out(5)`: 1 floor, 2/4 x-walls,
  3 ceiling, 5/6 z-walls, 7 outlet.
- Particle tags (`tag01..03` in VTU files) = (rank, birth cycle, index). Birth time = cycle × dt.

## Post-processing
- `tools/nek_slices.py <file with coords> <field file> <outdir>`: |u| contours on the planes
  y = 1.6 m (horizontal, mid-height) and x = 2.5 m (vertical, through the outlet). Only the first
  field file of a run (`room0.f00001`) holds coordinates, so pass it as the coord file.
- System python3 has no matplotlib. A working env (numpy, scipy, matplotlib) is
  `/blue/bala1s/krishnap.kalivel/TLFHydrodynamics/thinfilm-closure-ml/software/envs/thinfilm-ml-py311/bin/python`
  (another project's env: use it, don't modify it).
- `tools/par_vtu.py A.vtu [B.vtu]`: reads ppiclF par/parout VTU files. With one file it prints a summary (positions, sizes,
  birth ranks); with two it lists the particles in A missing from B (matched on tag01..03). Run with the python env below.
- PNG output is gitignored; plots go in `<case>/plots/`.
- Session write-ups go in `explainers/` (summary + `-technical` file per session; preferences in `explainers/README.md`).

## Current status (update this section as work progresses)
_Last updated 2026-12-14._
- **room5x5** (40°): hpg-dev 200-step test passed at production size (lx1 = 6, 32 ranks), job 48427833.
  Max CFL 0.142, no NaNs, 13.3 GB total memory. No long run yet.
- **room5x5_v2** (60°): spin-up to t = 100 s **done**, job 48435715 (64 ranks, 6 h 57 min, COMPLETED).
  The earlier attempt, job 48429339, was cancelled. Inlet speed 1.3254 m/s, final CFL 0.103, no NaNs.
  The log has harmless pmix/UCX "connection reset" warnings. Output: `room0.f00001`–`f00052`
  (every 2 s, ~4.5 GB). No time-averaging, so this gives a spun-up field but no statistics.
  `room0.f00052` (t = 100 s) can serve as the restart field for averaging (v3) or as `room0.ini`
  for a 60° particle run. `room.batch` is now set to `--qos=bala1s`, 1 day.
- **room5x5_particles**: hpg-dev 200-step test passed, job 48433337 (2.5 M particles, 32 ranks,
  restarted from the t = 0.16 s room5x5 test field). Re-seeding worked, max CFL 0.143, no NaNs, 1.39 s/step,
  22.2 GB total memory, ~290 MB per par file at 2.5 M. That test predates the wall-damping fix below (it was
  harmless there only because the flow was near rest). Test output is still in the folder.
- **Wall-damping bug fixed (2026-12-14)** in all three particle cases: `wrx_grad`/`wlx_grad` were declared
  `(ly1,lz1,lelz,lely)` but indexed `(j,k,ey,ez)`, so ez >= 20 (z > 3.14 m) went out of bounds. In a developed
  flow this gave NaN particles in x > 2.5, z > 3.14 that ppiclF deleted **silently** (no parout record; ~11%
  per 0.1 s). Now `(ly1,lz1,lely,lelz)`. `room5x5`/`room5x5_v2` (fluid-only) keep the old declaration; harmless there.
  Check for silent loss: particles missing between par files (`tools/par_vtu.py`) must equal parout counts.
- **room5x5_particles_v2** (periodic seeding): hpg-dev 300-step test after the fix, 1000 at t = 0 + 1000 per
  0.1 s: totals 1000 / 2000 / 2999 at t = 0 / 0.1 / 0.2 s, the 1 missing particle is a parout exit; CFL 0.10,
  no NaNs. Production not yet sized: 1000 per 0.1 s for 1440 s seeds ~14.4 M (plan >= 128 ranks; seed_batch
  aborts above 0.9 LPART per rank) and par files would total ~1-2 TB at 1 s output.
- **room5x5_particles_periodic**: hpg-dev 1000-step test (0.8 s, 99,840 particles, 32 ranks) passed: crossings
  +x/-x/+z/-z = 29/28/35/27 at t = 0.8 s, particles 99,840 -> 99,286 with all 554 losses in parout (floor,
  ceiling, outlet); CFL ~0.105, no NaNs. Mesh: 18,075 vertices after periodic merge. Wrap is done by
  `wrap_particles` after each full step, not by ppiclF's `InitPeriodicX/Z` (its `y1` wrap at the upper face
  looks wrong). par files are written before the wrap, so x or z can exceed 5 by ~1 mm with the counter not yet
  updated. The initial field is the walled v2 field: the periodic flow needs its own spin-up before statistics.
- **room5x5_periodic** (fluid-only periodic spin-up): hpg-dev 200-step test passed (periodic in x, z = 1 1, fluid-only,
  60° / 1.3254 m/s, max CFL 0.110, no NaNs). 100 s spin-up submitted 2026-12-14 as job 55700687 (bala1s-b, 64 ranks,
  1-day limit, ~7 h expected). When done: check CFL/NaNs, compare early/late slices for settling, then copy the last
  field to `room5x5_particles_periodic/room0.ini`. Whether 100 s is enough is still open (no KE/probe history yet).
- Full write-up of the 2026-12-14 work: `explainers/2026-12-14-particle-seeding-periodic-bcs*.md`.
- **Time-averaging is missing** from all room5x5 cases (and from the 2022 v30/v36 cases). `room.usr`
  only declares unused `uavg/vavg/wavg` arrays. `base-case/room.usr` (userchk, ~lines 300–560) has a full
  `avg1/avg2/avg3` + `outpost2` block (files `av1`..`av6`) but averages from step 1 with no reset.
  Proposed next step, awaiting Krishna's go-ahead: new folder `room5x5_v3` (from v2) with running means of
  u, v, w and u², v², w², uv, uw, vw, an averaging start time from `room.par`, output at the field write
  interval. Open question: average within one long run after ~100 s, or restart from the v2 t = 100 s field and
  average from the start. The second option needs no new spin-up.
- Plots so far: `room5x5/plots/slice_*.png` from the 200-step test (t = 0.16 s, flow not developed).

## Conventions
- Keep the 2022 reference cases (`room_one_v30`, `room_one_v36`, Intel 2018 era) read-only.
  They are the physics reference, not build templates.
- Before a production run, make every change in a new, versioned case folder,
  e.g. `room5x5_v2/`.
- Record decisions and results in the case README so Krishna and Sami can follow them.
- Open decisions are for Krishna: the ACH choice for the 5×5 room (inlet Re is 4× lower at the same
  ACH), turning inlet injection back on (v36 style), and periodic boundaries for the multi-room cases.
