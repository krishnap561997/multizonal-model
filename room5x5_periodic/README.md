# room5x5_periodic — fluid-only spin-up of the 5 × 5 room, periodic in x and z

This case spins up the flow for `../room5x5_particles_periodic`. That case currently starts from the walled-room field (`room5x5_v2`), so the periodic flow needs time to adjust before particle statistics mean anything.

## Setup

- **Code, mesh and toolchain:** identical to `../room5x5_particles_periodic`, including the wall-damping array fix.
  - `room.box` has `P` on the room's x and z faces; the mesh has 18,075 vertices after periodic merging.
  - `usrdat2` reads the periodic directions from the mesh and prints `room5x5: periodic in x, z: 1 1`.
- **Fluid only:** `userParam05 = 0`, so ppiclF is linked but never called.
- **Flow settings:** 60° vanes, ACH 5, inlet speed 1.3254 m/s.
- **Initial condition:** `room0.ini` is a copy of `../room5x5_v2/room0.f00052`, the walled room at t = 100 s, restarted at time = 0. The jets are already developed; only the side-wall boundary layers and the flow near the x/z faces have to adjust. `room0.ini` is not tracked in git.
- **Run length:** `endTime = 100` s, with a field file every 2 s (`writeInterval = 2500`, so 50 files of about 90 MB each, about 4.5 GB in total).
- **Batch:** `room.batch` uses bala1s-b, 1 node, 64 ranks, a 1-day limit. Going by `room5x5_v2`, 100 s takes about 7 h.

## After the run

1. Check the log: CFL `C=` should stay below about 0.6, with no NaNs.
2. Look at slices: `tools/nek_slices.py room0.f00001 room0.f000NN plots/`. Compare early and late fields to see whether the flow has settled.
3. Copy the last field file to `../room5x5_particles_periodic/room0.ini` for the particle stage.

As in all room5x5 cases, there is no time-averaging in `room.usr` yet.

## Status (2026-12-14)

- hpg-dev 200-step smoke test (32 ranks) passed: log reports periodic in x, z = 1 1, fluid-only,
  60° / 1.3254 m/s inlet; max CFL 0.110, no NaNs, 1 min 10 s.
- 100 s spin-up submitted (bala1s-b, 64 ranks, 1-day limit, ~7 h expected).
