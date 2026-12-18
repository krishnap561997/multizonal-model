# To-do for Sami: vane-angle sweep with periodic boundaries

*Set 2026-12-18 by Krishna. Start from* `room5x5_particles_periodic/`*; read its README and* `explainers/2026-12-14-particle-seeding-periodic-bcs.md` *first.*

**The question:** do particle exit times change with the cassette vane angle? A secondary question is how much the periodic boundaries are used (how often particles leave one room copy and enter the next).

**The plan:** 5 angles × 2 boundary set-ups = 10 particle runs, each preceded by its own fluid spin-up.

|  | x | z | angles |
| --- | --- | --- | --- |
| Set-up A | periodic | periodic | 30°, 40°, 50°, 60°, 70° |
| Set-up B | periodic | walls | 30°, 40°, 50°, 60°, 70° |

Fixed for every run: **ACH = 2.5** (`userParam06 = 2.5`; all existing cases use 5), only the 0.2 µm size, about 10,000 particles seeded at t = 0, no re-seeding and no continuous seeding, and 500 s of particle time.

---

## 0. Before you start

- [ ] Toolchain and workflow as in `CLAUDE.md` (gcc 14.2 + openmpi 5.0.10, own ppiclF per case, never run `nek5000` on a login node).
- [ ] Every folder gets a short README: what it is, what changed, and the result.
- [ ] Do a 200-step `test.batch` (hpg-dev, `--qos=bala1s`) before every long run.
- [ ] Production runs go on `--qos=bala1s-b`.

## 1. Vane angle (task 1)

The angle is `userParam07` in `room.par`. `userbc` sets the inlet speed so that the vertical flow through the slots gives the requested ACH, so **the flow rate stays at 2.5 ACH for every angle**: only the speed and direction of the jet change.

| angle | expected inlet speed (m/s) |
| --- | --- |
| 30° | 1.148 |
| 40° | 0.893 |
| 50° | 0.749 |
| 60° | 0.663 |
| 70° | 0.611 |

- [ ] Check the start-up line in each log: `room5x5: ACH 2.50 vane angle NN.0 deg -> inlet speed X m/s` must match the table.
- [ ] The speeds are half those of the existing ACH 5 cases, so CFL should be lower; still check `C=` stays below about 0.6.

### Fluid spin-ups

Each angle and set-up needs its own flow before particles go in. `room5x5_periodic/` is the template: fluid only (`userParam05 = 0`), 100 s, field files every 2 s. Its finished spin-up is at ACH 5, so it **cannot** be reused as a result: all 10 spin-ups (5 per set-up) are new.

- [ ] Set-up A: copy `room5x5_periodic/`, set `userParam06 = 2.5` and `userParam07`, and use `room5x5_periodic/room0.f00052` (periodic, 60°, ACH 5) as `room0.ini`; starting from a periodic flow shortens the transient.
- [ ] Set-up B: see section 4 for the mesh change. Use `room5x5_v2/room0.f00052` (walled 60° flow, ACH 5) as `room0.ini`.
- [ ] About 7.5 h per spin-up on 64 ranks (perhaps less: the time step may grow with the slower jets).
- [ ] **Is 100 s enough at 2.5 ACH?** The jets are half as fast and the room turns over half as often (3600/ACH = 1440 s), so the flow may take longer to settle than at ACH 5. Judge from the slices; if it is still changing at 100 s, extend the spin-up rather than start particles.
- [ ] After each one: no NaNs, CFL fine, and compare the slices at \~80 s and 100 s (`tools/nek_slices.py`). If they still differ a lot, tell Krishna before starting particles.

## 2. Particle runs: 0.2 µm only, t = 0 seeding, 500 s (task 2)

Start each particle folder from `room5x5_particles_periodic/` (set-up B: from its x-only version, section 4). Use the last field of the matching spin-up as `room0.ini`.

### Code change: seed a single size

At the moment the t = 0 seeding in `usrdat2` always fills all 10 sizes (`dp` list: 0.2, 1, 5, …, 50 µm) equally, with `npart = int(NPARTTOT/(ndiam*np))` per rank per size.

- [ ] Add a user parameter, e.g. `userParam13` = index of the only size to seed (0 = all sizes, as now; 1 = 0.2 µm).
- [ ] When it is set, seed `npart = int(NPARTTOT/np)` particles of that one size per rank and none of the others.
  - On 64 ranks, 10,000 requested gives 156 per rank = 9,984 particles. That's fine; just report the real number (the log line `total` and the first par file).
- [ ] Keep the code within column 72 (fixed-form Fortran).
- [ ] Rebuild after editing: `./build_ppiclf.sh` only if `ppiclf_user.f`/`PPICLF_USER.h` changed, then always `./makenek room`.

### `room.par` for the particle runs

```ini
endTime = 500
userParam05 = 1        # particles on
userParam06 = 2.5      # ACH
userParam07 = NN       # vane angle
userParam08 = 1.0e4    # particles at t = 0
userParam09 = 0        # no re-seeding
userParam10 = 0        # fresh start, not parRST.vtu
userParam13 = 1        # 0.2 um only (your new parameter)
```

- [ ] Leave `userParam01 = 1250` (par and parout files every 1 s, 500 of each; small files at 10k particles).
- [ ] 500 s is about 38 h on 64 ranks, inside the 4-day bala1s-b limit, so one segment per run. The particle count is tiny, so 32 ranks would also work if the queue is busy (expect roughly twice the wall time).
- [ ] Test first: 200 steps, check `room5x5: periodic in x, z:` (1 1 for set-up A, 1 0 for set-up B), the seeded total, and that the crossings line appears.

## 3. Exits and periodic-boundary use (task 3)

Everything comes from post-processing the par and parout files. Write one script, e.g. `tools/exits_crossings.py`; `tools/par_vtu.py` already reads the VTU format, so reuse its reader.

Where the data lives:

- `parNNNNN.vtu` (every 1 s): every particle still in the room, with its tags (`tag01..03`) and its crossing counters `rprop` 18 (net x crossings) and 19 (net z crossings).
- `paroutNNNNN.vtu` (every 1 s): the particles removed since the previous file, with the exit time and the exit code (1 floor, 2/4 x-walls, 3 ceiling, 5/6 z-walls, 7 outlet).

### Exits

- [ ] Number of exits per second and cumulative exits versus time, split by exit code.
- [ ] Fraction still in the room versus time. Compare with the well-mixed curve exp(−t · ACH/3600) (time constant 1440 s at 2.5 ACH: only about 29% of particles are expected to have left by 500 s, so the exit-time histograms cover the early part of the decay).
- [ ] Exit-time distribution (histogram) and mean/median exit time for particles that left by 500 s, plus how many were still in the room at 500 s.
- [ ] One plot per quantity with the 5 angles overlaid, separately for set-ups A and B.

### Periodic-boundary use

- [ ] For each pair of consecutive par files, match particles on the tags and take the change in rprop 18 and 19. +1 in x means the particle went out through x = 5 and back in at x = 0; −1 means the opposite. Same for z.
  - This gives crossings per second through each face (+x, −x, +z, −z). A particle can in principle cross twice within 1 s, but in practice that is rare; mention any |change| > 1 you find.
- [ ] Check your counts against the log, which prints the exact running totals every second: `room5x5: crossings +x -x +z -z n1 n2 n3 n4 particles N t = ...`.
- [ ] Plots: crossings per second per face versus time; cumulative crossings; and, at a few times (e.g. 100, 250, 500 s), the histogram of each particle's net crossings.
- [ ] From parout: the net crossings each particle had when it left, versus its exit time (do particles that wander through more room copies stay longer?).
- [ ] Set-up B: z crossings must be exactly 0, and particles must now also exit through the z walls (codes 5/6).

## 4. One direction non-periodic (task 4: set-up B)

Make x periodic and z walls. This is roadmap stage 2 (rooms in a row, periodic in x).

- [ ] In `room.box`, the BC strings are listed per face in the order x−, x+, y−, y+, z−, z+. Room box now: `P ,P ,W ,v ,P ,P ,`. Change the **last two** (z faces) in **both** BC lines of the room box: in the velocity line `P `→ `W `, in the temperature line `P `→ `I `(as the floor uses). The two lines become `P ,P ,W ,v ,W ,W ,` and `P ,P ,I ,t ,I ,I ,`. Leave the outlet box unchanged.
- [ ] Rerun `./make_mesh.sh`. The vertex count must lie between 18,075 (x and z periodic) and 19,295 (no periodicity). Write the number in the README.
- [ ] No code changes needed for the walls themselves: `usrdat2` detects periodicity per direction from the mesh, and the z-wall damping and z-wall removal switch back on automatically. Check the start-up line says `periodic in x, z: 1 0`.
- [ ] Do the fluid spin-ups for all 5 angles (section 1), then the particle runs (section 2), with the same post-processing (section 3).

---

## What to report back to Krishna

- [ ] A table: angle × set-up → particles seeded, fraction left at 500 s, mean exit time, exits by code, total crossings per face.
- [ ] The overlaid plots from section 3 (in each case's `plots/`, PNGs are gitignored, so also put copies somewhere Krishna can see).
- [ ] Anything odd: NaNs, CFL near 0.6, particles disappearing without a parout record (check with `tools/par_vtu.py A.vtu B.vtu`; missing particles must equal parout counts), or unbalanced crossings.

## Compute budget (rough)

| item | count | each | total |
| --- | --- | --- | --- |
| fluid spin-ups | 10 | \~7.5 h, 64 ranks | \~75 h |
| particle runs | 10 | \~38 h, 64 ranks | \~380 h |

All on `--qos=bala1s-b` (no CPU cap there). Disk is small at 10k particles; field files are about 90 MB each, so don't keep every 2 s field from the particle runs unless needed (`writeInterval` can be raised).
