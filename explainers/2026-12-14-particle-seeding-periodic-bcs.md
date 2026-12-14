# 2026-12-14 — Periodic particle seeding, a periodic 5×5 room, and a wall-damping bug

Summary. The full record is in `2026-12-14-particle-seeding-periodic-bcs-technical.md`.

## 1. Status catch-up

- **`room5x5_v2` (60° vanes):** had already run its fluid spin-up to t = 100 s without problems (CFL 0.103, no NaNs, 52 field files). CLAUDE.md said it had no output, which was wrong.
- **Inlet speed:** at 60° the inlet speed is **1.3254 m/s**, not ≈ 1.55. The code keeps the vertical velocity component the same at both vane angles.
- **Docs:** CLAUDE.md and the v2 README are corrected. `room5x5_v2/room0.f00052` (t = 100 s) is now the starting field for every particle test.

## 2. `room5x5_particles_v2`: a fresh batch every 0.1 s

- **What it does:** a new batch of particles is placed uniformly in the room every `userParam11` s (0.1 s), with `userParam12` particles per batch (1000 for now). The t = 0 batch is `userParam08`. Batches accumulate; there's no target count.
- **Re-seeding:** the old top-up re-seeding is kept, but switched off.
- **Batch identity:** each particle's birth cycle (tag 2) identifies its batch.
- **Seeding code:** `place_batch` spreads N particles exactly over the 10 sizes and all ranks. The old per-rank integer division lost particles at small counts (1000 on 32 ranks gave 960).
- **Result:** the totals were 1000, 2000 and 2999 at t = 0, 0.1 and 0.2 s. The one missing particle is a recorded exit. **Works**, but only after the bug fix in section 4.

## 3. `room5x5_particles_periodic`: the room periodic in x and z

- **Flow:** the room's x and z faces are `P` in `room.box`. The mesh merges to 18,075 vertices, as expected. Wall damping f1–f3 uses only the floor and ceiling.
- **Particles:** they are no longer removed at x/z faces. `wrap_particles` runs after each full time step: it shifts a crossing particle by ±5 m and updates two signed counters per particle, rprop 18 (x) and 19 (z).
  - Unwrapped position = x + 5·n<sub>x</sub>.
  - The log prints running crossing totals.
- **Seeding:** once at t = 0, with no re-seeding.
- **Smoke test** (100k particles, 0.8 s): crossings grew to 29 / 28 / 35 / 27 (+x / −x / +z / −z). The particle count fell from 99,840 to 99,286, and the 554 lost are exactly the 554 recorded floor, ceiling and outlet exits. **Counters work, and particles re-enter.**
- **Why not ppiclF's built-in periodicity:** its wrap of the stage-1 position `y1` looks wrong for particles leaving through the upper face (it reflects instead of shifting). Wrapping only between full steps avoids the problem.

## 4. A bug that silently deleted particles

- **Symptom:** the first v2 test lost about 11% of particles per 0.1 s with no exit record. All the lost particles came from a block at x > 2.5 m, z > 3.14 m, at every height.
- **Cause:** in `userchk`, `wrx_grad`/`wlx_grad` were declared `(ly1,lz1,lelz,lely)` but indexed `(j,k,ey,ez)`. With lely = 19 < lelz = 30, element columns with ez ≥ 20 went out of bounds. The garbage x⁺ gave NaN in f1–f3, the particle velocity and position became NaN, findpts couldn't place the particle, and ppiclF dropped it without a record.
- **Fix:**

```fortran
     >       wrx_grad(ly1,lz1,lely,lelz), wlx_grad(ly1,lz1,lely,lelz),
```

- **Scope:** applied to all three particle cases and confirmed by the rerun (section 2). The bug was latent in the original `room5x5_particles` too; its earlier test escaped only because the flow was nearly at rest. The fluid-only cases have the same declaration but don't use the result.

## 5. What didn't work, minor

- **Script permissions:** the committed scripts had no execute bit, so `./makenek` failed with "Permission denied". The new folders are fixed; `room5x5_particles` still needs `bash ./makenek`.
- **hpg-dev queue:** the first test sat pending under `--qos=bala1s`. It was resubmitted with `bala1s-b`, which hpg-dev accepted.

## 6. `room5x5_periodic`: fluid-only spin-up of the periodic room

- **Why:** the periodic particle case started from the walled v2 field, so its flow is not yet periodic-developed.
- **Setup:** a copy of `room5x5_particles_periodic` (same mesh, `P` faces in x and z) with particles off (`userParam05 = 0`), restarting from the v2 field at t = 100 s and running another 100 s, field files every 2 s.
- **Smoke test (200 steps):** start-up reported periodic in x and z, fluid-only, 60° / 1.3254 m/s inlet; max CFL 0.110, no NaNs.
- **Spin-up:** 100 s submitted on bala1s-b (64 ranks, ~7 h expected). Its last field becomes `room0.ini` for `room5x5_particles_periodic`.

## Open decisions and next steps

- **Production seeding run:** batch size, rank count (≥ 128 planned) and par output interval. At 1000 particles every 0.1 s for 1440 s, the par files alone come to about 1–2 TB.
- **Periodic flow:** spin-up running (section 6). When it finishes, check CFL/NaNs and slices for a settled flow, then copy the last field to `room5x5_particles_periodic/room0.ini`.
- **Housekeeping:**
  - Done: production `room.par` restored in the v2 and periodic folders; `tools/par_vtu.py` committed.
  - Still open: set the execute bits in the older folders.
- **Upstream ppiclF:** report the suspected `y1` wrap bug in `ppiclf_solve_RemoveParticle`, or patch it locally if we ever switch to the built-in periodicity.
- **Still waiting:** time-averaging (`room5x5_v3`), the ACH choice, and inlet injection.
