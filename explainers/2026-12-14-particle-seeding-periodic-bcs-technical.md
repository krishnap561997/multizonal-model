# 2026-12-14 — Technical record: periodic particle seeding, periodic 5×5 room, wall-damping array bug

The summary is in `2026-12-14-particle-seeding-periodic-bcs.md`. This document records every change, the evidence for it and the reasoning behind it.

---

## 1. Status catch-up and doc corrections

**What we found.**
- **The v2 spin-up had run.** CLAUDE.md said `room5x5_v2` had no output. In fact, after the first long run was cancelled, a second one completed: 64 ranks, t = 0 → 100 s, 125,000 steps at dt = 8e-4, about 7 h wall time.
  - Final CFL 0.103, no NaNs.
  - Some pmix/UCX "connection reset" warnings partway through; they had no effect.
  - 52 field files (`room0.f00001`–`f00052`, every 2 s, about 4.5 GB).
- **Inlet speed at 60°:** the start-up line reads `vane angle 60.0 deg -> inlet speed 1.3254 m/s`. Since 1.3254·sin 60° = 1.7857·sin 40°, ACH fixes the *vertical* inlet velocity component. CLAUDE.md had ≈ 1.55 m/s.
- **Uncommitted batch change:** `room5x5_v2/room.batch` had been switched to `--qos=bala1s` with a 1-day limit.

**Changes.**
- CLAUDE.md: the cases table and the Current status section.
- `room5x5_v2/README.md`: a new status section at the top.
- The batch change, committed along with these.
- The averaging question (v3) now lists the option of restarting from the v2 t = 100 s field and averaging from there.

---

## 2. `room5x5_particles_v2`: periodic uniform seeding

### Design

**Goal:** replace the one-off t = 0 seeding with a batch every 0.1 s for the whole run.

**What stays the same:**
- Inlet injection (`my_place_particle`, v36 style) is still commented out and untouched.
- The old top-up re-seeding (`reseed_particles`) keeps the per-size count at its t = 0 value. It's kept, but switched off (`userParam09 = 0`).

| userParam | meaning | value |
|---|---|---|
| 08 `NPARTTOT` | particles in the t = 0 batch, all sizes | 1000 |
| 09 `REINJ_DT` | top-up interval (s), 0 = off | 0 |
| 11 `SEED_DT` | periodic seeding interval (s), 0 = off | 0.1 (= 125 steps) |
| 12 `NSEED` | particles per periodic batch, all sizes | 1000 |

**Other run settings:**
- Vane angle 60°, ACH 5.
- `room0.ini` is a copy of `room5x5_v2/room0.f00052`.
- `endTime = 1440`, which is 2 × 3600/ACH.

**Batch identity:** each particle's birth cycle is already stored in tag 2 (iprop 6), so a particle's batch is recoverable as birth time = cycle × dt. No extra property is needed.

### Code (`room.usr`)

**`place_batch(nbatch, ybuf, rbuf, kmax, k)`** fills this rank's share of a batch:
- nbatch/10 particles per size; any remainder goes to the smallest sizes.
- Each size is split over ranks as `nsize/np`, with one extra on ranks with `nid < mod(nsize,np)`.
- Positions and properties are set exactly as in the old t = 0 loop: uniform in the room, 2 dp from the walls, at rest, Stokes settling velocity in `JVS`.

The t = 0 seeding in `usrdat2` now calls it too:

```fortran
      npart   = nint(NPARTTOT)
      if (IFPRESTART .gt. 0.5) npart = 0  ! particles come from parRST.vtu
      call place_batch(npart,y,rprop,PPICLF_LPART,k)
      if (k .gt. PPICLF_LPART/2)
     >  call exitti('room5x5: raise PPICLF_LPART or ranks, k=$',k)
```

The old code used `npart = int(NPARTTOT/(ndiam*np))` per rank per size. At 1000 particles on 32 ranks that gives 3 × 10 × 32 = 960, so 40 particles were lost to integer division. `ntarget_size`, used only by the top-up re-seeding, is now `nint(NPARTTOT)/ndiam`.

**`seed_batch(rbatch)`** is collective:
- It calls `place_batch` into the existing `/reseedbuf/` buffers (LPART/4 per rank).
- It checks `iglmax(ppiclf_npart + k)` against 0.9·LPART and aborts if it's exceeded.
- It calls `ppiclf_solve_AddParticles`, then logs the batch size and the global total.

It's called from `userchk` after integration and after the top-up block:

```fortran
      if (SEED_DT .gt. 0.0 .and. istep.gt.0) then
        nseedst = max(1,nint(SEED_DT/abs(param(12))))
        if (mod(istep+icyc0,nseedst).eq.0) call seed_batch(NSEED)
      endif
```

Because the schedule uses the global cycle count `istep + icyc0`, a restart stays in phase.

### Capacity note

Batches accumulate, so the run seeds about 10·NSEED particles per second, minus losses. The mean residence time at 5 ACH is about 720 s, so losses are small over the run.
- **Seeded in total:** 1000 per 0.1 s for 1440 s is about 14.4 M.
- **Current limit:** 0.9·LPART = 144k per rank. That's about 4.6 M on 32 ranks, or about 18 M on the planned ≥ 128 ranks, if the particles spread evenly over the ranks.
- **Disk:** par files hold about 0.12 GB per million particles. Written every 1 s, that's about 1–2 TB over the run.

### Test results

300 steps on hpg-dev, 32 ranks, particle output every 125 steps:

| | t = 0 | t = 0.1 | t = 0.2 |
|---|---|---|---|
| before the fix (total in room) | 1000 | 1889 | 2761 |
| after the fix (total in room) | 1000 | 2000 | 2999 |
| after the fix, parout exits | 0 | 0 | 1 |

After the fix the books balance: every missing particle is a recorded exit. CFL about 0.10, no NaNs.

---

## 3. `room5x5_particles_periodic`: periodic x/z room with crossing counters

### Decisions taken

- **What is periodic:** both the flow and the particles, in x and z.
- **Counters:** signed, per particle.
- **Starting point:** 60° vanes, from the v2 field at t = 100 s.
- **Seeding:** once at t = 0, with no top-up re-seeding.
- **Smoke test:** 100k particles.
- **Base case:** `room5x5_particles`, not v2, so the periodic seeding isn't included.

### Mesh

In `room.box`, the room box's west/east (x) and bottom/top (z, in genbox's naming) faces are now `P`, for both fields. The outlet box is unchanged.

```
P  ,P  ,W  ,v  ,P  ,P  ,     bc's  ! west,east,south,north,bottom,top
P  ,P  ,I  ,t  ,P  ,P  ,     bc's  ! west,east,south,north,bottom,top
```

genmap reports 19,295 vertices before periodic merging and **18,075** after. That's 30 × 20 × 30 for the room plus 75 for the outlet, which confirms the x and z planes paired up correctly.

### Flow side (`room.usr`)

**Detecting periodicity.** `usrdat2` reads the periodic directions from the mesh and broadcasts them through `common /perflags/`. Faces 4 and 5 are the x⁻ and z⁻ faces in Nek's preprocessor ordering.

```fortran
      do iel=1,nelv
        if (cbc(4,iel,1).eq.'P  ') ifperx = 1
        if (cbc(5,iel,1).eq.'P  ') ifperz = 1
      enddo
      ifperx = iglmax(ifperx,1)
      ifperz = iglmax(ifperz,1)
```

**Wall damping.** The Langevin wall-damping functions should see no x/z walls. Forcing x⁺ and z⁺ above the cutoff of 100 sends the existing branch logic down its y-only path:

```fortran
              if (ifperx.eq.1) xp = 1.e3   ! periodic: no x walls
              if (ifperz.eq.1) zp = 1.e3   ! periodic: no z walls
```

### Particle side

**`PPICLF_USER.h`:** `PPICLF_LRP` goes from 17 to 19, with `PPICLF_R_JNCX = 18` and `PPICLF_R_JNCZ = 19`. Both are zeroed in the t = 0 seeding loop. Because they are ordinary rprop entries, they're written to the par and parout files and carried through restarts.

**`ppiclf_user.f`:** the wall-removal test in `ppiclf_user_SetYdot` skips the periodic directions:

```fortran
         if(ppiclf_y(PPICLF_JY,i).gt. rry-rp .or.
     >      ppiclf_y(PPICLF_JY,i).lt. rly+rp .or.
     >      (ifperx.eq.0 .and.
     >       (ppiclf_y(PPICLF_JX,i).gt. rrx-rp .or.
     >        ppiclf_y(PPICLF_JX,i).lt. rlx+rp)) .or.
     >      (ifperz.eq.0 .and.
     >       (ppiclf_y(PPICLF_JZ,i).gt. rrz-rp .or.
     >        ppiclf_y(PPICLF_JZ,i).lt. rlz+rp))     )then
```

`ppiclf_solve_SaveRemoved` sets the exit codes 2/4 (x walls) and 5/6 (z walls) only in non-periodic directions. Otherwise a ceiling or floor exit close to x = 5 could be mislabelled.

**`wrap_particles(ifprt)`** in `room.usr` is called right after `ppiclf_solve_IntegrateParticle`:

```fortran
          if (ppiclf_y(PPICLF_JX,i) .ge. rrx) then
            ppiclf_y(PPICLF_JX,i) = ppiclf_y(PPICLF_JX,i) - xlen
            ppiclf_rprop(PPICLF_R_JNCX,i) =
     >        ppiclf_rprop(PPICLF_R_JNCX,i) + 1.0
            ncrs(1) = ncrs(1) + 1
          elseif (ppiclf_y(PPICLF_JX,i) .lt. rlx) then
            ppiclf_y(PPICLF_JX,i) = ppiclf_y(PPICLF_JX,i) + xlen
            ppiclf_rprop(PPICLF_R_JNCX,i) =
     >        ppiclf_rprop(PPICLF_R_JNCX,i) - 1.0
            ncrs(2) = ncrs(2) + 1
          endif
```

z is handled the same way. Every `IOPART` steps the running local totals are summed with `igop` and printed:

```
room5x5: crossings +x -x +z -z  n1 n2 n3 n4  particles N  t = ...
```

**`ncrs(4)`: per-rank event tallies, for checking only.** A local `integer ncrs(4)` with `save` (zeroed by `data ncrs /4*0/`) counts wrap events on each rank: `ncrs(1)` +x (left at x = 5, re-entered at 0), `ncrs(2)` −x, `ncrs(3)` +z, `ncrs(4)` −z. These are the numbers in the log line above and in the smoke-test table. They differ from the per-particle counters:

| | `rprop(JNCX/JNCZ, i)` | `ncrs(1:4)` |
|---|---|---|
| Belongs to | one particle | one rank (all its particles) |
| Sign | signed net count (+x adds 1, −x subtracts 1) | four separate non-negative counts |
| Moves with the particle between ranks | yes | no, stays on the rank where the wrap happened |
| Written to par/parout VTU | yes | no, log only |
| Survives a restart | yes (read back from the par file) | no, restarts at 0 |

`ncrs` counts events, not particles: a particle that crosses +x and then −x adds 1 to each of `ncrs(1)` and `ncrs(2)` while its own counter returns to 0. Crossings by particles that later exit through the floor or outlet stay in the tally. Use it as a sanity check (wrapping happens, signs roughly balanced); use the rprop counters for physics.

**Sign convention:** +1 means the particle left through x = rrx and re-entered at rlx. The unwrapped coordinate is x + n<sub>x</sub>·L<sub>x</sub>, so (n<sub>x</sub>, n<sub>z</sub>) labels the periodic copy of the room a particle is in. That is what the multizonal source–sink bookkeeping needs.

### Why not ppiclF's built-in periodicity

ppiclF (commit 72483db) has `ppiclf_solve_InitPeriodicX/Z`. With these set, `ppiclf_solve_RemoveParticle` wraps `ppiclf_y` and the stage-1 copy `ppiclf_y1` of a particle outside `xdrange`. There are two problems.

1. **The upper-face wrap of `y1` is a reflection, not a shift:**

   ```fortran
                   ppiclf_y1(isl+j)   = ppiclf_xdrange(1,j+1) +
        &                     abs(ppiclf_y1(isl+j) - ppiclf_xdrange(2,j+1))
   ```

   For y1 < xr this gives xl + (xr − y1). The correct value is y1 − L = xl − (xr − y1). The lower-face branch is correct. Since RK3 builds each stage from `y1`, a particle leaving through x = 5 mid-step would land in the wrong place.

2. **Order of operations:** in `ppiclf_solve_InitSolve`, `InterpParticleGrid` (findpts) runs *before* `RemoveParticle` does the wrap. A particle just past the face wouldn't be found in the mesh, and ppiclF removes particles with `iprop(1) = 2` (not found).

Our approach avoids both problems. We wrap only after a complete step, when `y1` is about to be overwritten. Interpolation runs only at stage 1 of each step, because `PPICLF_INT_ICNT` is incremented by `InterpFieldUser` once per step, so it always sees wrapped positions. Within a step a particle moves at most about 1 mm (1.3 m/s × 8e-4 s), far less than an element. It never needs interpolating outside the mesh, because interpolation happens only at stage 1.

**Caveat:** par files are written inside `IntegrateParticle`, before the wrap. A particle can appear up to about 1 mm past x or z = 5 with its counter not yet incremented. x + n·L is still correct.

### Smoke test

Conditions: 1000 steps (0.8 s), 100k particles requested (99,840 seeded, because of the per-rank integer division in the old seeding code), 32 ranks, output every 250 steps.

| t (s) | +x | −x | +z | −z | particles |
|---|---|---|---|---|---|
| 0.0 | 0 | 0 | 0 | 0 | 99,840 |
| 0.2 | 2 | 3 | 2 | 1 | 99,699 |
| 0.4 | 8 | 8 | 5 | 6 | 99,570 |
| 0.6 | 14 | 15 | 23 | 13 | 99,415 |
| 0.8 | 29 | 28 | 35 | 27 | 99,286 |

- **Accounting:** the 554 particles lost match the 554 exits in the parout files exactly, all through the floor, ceiling and outlet.
- **Behaviour:** crossings are roughly balanced in sign, as expected for a symmetric cassette.
- **Health:** start-up printed `periodic in x, z: 1 1`. CFL about 0.104–0.106, no NaNs.

---

## 4. Bug: out-of-bounds x-wall friction-velocity arrays

### Symptom

In the first v2 seeding test, 1000 particles became 889 at t = 0.1 s, while `parout00002.vtu` had **0 points**. Particles were disappearing without going through `SaveRemoved`.

### Diagnosis

- **Tool:** `tools/par_vtu.py` reads ppiclF's raw-appended VTU files and matches particles between two files on (tag01, tag02, tag03).
- **What the lost particles had in common:**
  - All 10 sizes and all 32 birth ranks were represented, so neither size nor rank was the cause.
  - Their median distance to the nearest wall was 0.51 m, so most were nowhere near a wall.
  - Their positions formed a sharp block: on a 0.5 m x–z grid, close to 100% of particles were lost for x ∈ [2.5, 4.0] and z ∈ [3.0, 5.0], and 0% everywhere else. The edges were partial, because particles move in and out during the 0.1 s.
- **Ruled out:**
  - ppiclF's 27 bins (3 × 3 × 3, edges at 1.67/3.33 m) don't line up with the block.
  - The periodic test, which uses the old seeding code and has x⁺ forced to 10³, lost nothing silently. That pointed at the x-wall damping in the walled case.

### Cause

In `userchk`:

```fortran
     >       wrx_grad(ly1,lz1,lelz,lely), wlx_grad(ly1,lz1,lelz,lely),
...
              if (ex.eq.lelx.and.i.eq.lx1) then
                wrx_grad(j,k,ey,ez) = sqrt(rnu*sqrt(vyx(i,j,k,e)**2
```

- **The mismatch:** the 4th index is `ez` (up to lelz = 30), but the 4th dimension is `lely` = 19. The linear offset goes past the 20,520-element array once ez ≥ 20.
- **Consequences:** those writes go to unrelated memory. The `gop` sum over `myz` entries never touches them, and the reads in Part 3 pick up garbage.
- **Why the block has those edges:**
  - z: element column ez = 20 starts at z = 3.138 m (from `room.box`). The lowest z among the lost particles was 3.159 m.
  - x: `xl_f` selects `wrx_grad` (the right wall) for x > 2.5 m. The lowest x among the lost particles was 2.502 m.
- **How a particle gets deleted:** a negative or garbage x⁺ produces NaN in `xp**1.4` and in the f1–f3 expressions. `f*_diss`, the Langevin velocity and the position become NaN. The wall test in `SetYdot` is false for NaN, so `SaveRemoved` is never called. findpts returns code 2 (not found), and `ppiclf_solve_RemoveParticle` drops the particle without a record.

### Fix

```fortran
     >       wrx_grad(ly1,lz1,lely,lelz), wlx_grad(ly1,lz1,lely,lelz),
```

- **Size and `gop`:** the size is unchanged, so the `gop` length is still correct.
- **The other arrays:** `wry_grad(lz1,lx1,lelz,lelx)` is indexed `(k,i,ez,ex)` and `wrz_grad(lx1,ly1,lelx,lely)` is indexed `(i,j,ex,ey)`. Both are consistent.
- **Where it's applied:** `room5x5_particles`, `room5x5_particles_v2` and `room5x5_particles_periodic`, and all three are rebuilt.
- **Where it isn't:** `room5x5` and `room5x5_v2` keep the old declaration. They run without particles, so it does no harm there.
- **Confirmation:** the rerun gives 1000 → 2000 → 2999, with the one difference recorded in parout (table in section 2).

**Why the earlier `room5x5_particles` test passed:** it restarted from a t = 0.16 s field that was nearly at rest. Velocity gradients and the stray values were small, so the garbage happened to be harmless. The bug was latent there.

**Where it came from:** the 2022 code had the same declaration pattern. With the 10×10 room's element counts the mismatch may not have been exercised; this wasn't checked.

---

## 5. Smaller issues

- **Script permissions:** all the committed case scripts (`build_ppiclf.sh`, `makenek`, `make_mesh.sh`, …) had mode 644, so `./makenek` exited with 126. The new folders were `chmod +x`'d and committed as 755. `room5x5_particles` and the older folders still need `bash ./script` or a chmod.
- **hpg-dev QOS:** a test submitted with `--qos=bala1s` sat pending. Resubmitted with `--qos=bala1s-b` on the hpg-dev partition, it was accepted and ran. CLAUDE.md's warning that "hpg-dev may not accept the burst QOS" didn't hold today.
- **Test settings vs git:** in the v2 and periodic folders the working `room.par` holds the test settings, while `room.par.prod` holds production. git has the production version (committed from `room.par.prod`), so `git status` shows `room.par` modified until it's restored.

---

## 6. `room5x5_periodic`: fluid-only spin-up of the periodic room

### Setup

- **Copied from** `room5x5_particles_periodic`: `room.box` (`P` faces in x and z), `SIZE`, `room.usr`, `ppiclf_user.f`, `PPICLF_USER.h`, scripts, and the already generated `room.re2`/`room.ma2` (18,075 vertices after the periodic merge).
- **`room.par` changes:**

```ini
startFrom = room0.ini time=0   # room5x5_v2 field at t = 100 s (60 deg, walled)
endTime = 100                  # s of physical time
writeInterval = 2500           # steps -> every 2 s at dt = 8e-4
userParam05 = 0                # particles off: ppiclF is never initialised
```

- **Build:** ppiclF is still linked (the same `room.usr` is used), so `./build_ppiclf.sh` then `./makenek room`; both succeeded.
- **Batch:** bala1s-b, 64 ranks, 1-day limit; test.batch on hpg-dev.
- **Restart from a walled field:** the walled velocity field is a valid initial condition on the periodic mesh (same elements). Values on the former x/z walls (zero velocity) are simply overwritten by the dynamics; the first ~seconds are a transient.

### Smoke test

200 steps on hpg-dev, 32 ranks, about 70 s wall time:

```
room5x5: ACH   5.00  vane angle  60.0 deg  ->  inlet speed   1.3254 m/s
room5x5: periodic in x, z:           1           1
room5x5: fluid-only run (no ppiclF)
Step    200, t= 1.6000000E-01, DT= 8.0000000E-04, C=  0.101
```

Max CFL 0.110, no NaNs, no errors.

### Spin-up

Submitted for 100 s (125,000 steps), about 7 h expected from the v2 spin-up timing.

**After it finishes:** check CFL and NaNs in the log; compare early and late slices with `tools/nek_slices.py` to see whether the periodic flow has settled; copy the last field to `../room5x5_particles_periodic/room0.ini`. Without time-averaging, settling can only be judged by eye from slices (or from a probe history, which is not written yet).

---

## Open decisions and next steps

1. **Production seeding run (v2):**
   - NSEED and the run length (decided: ≥ 2 × 3600/ACH = 1440 s).
   - The rank count (≥ 128 planned; LPART headroom is about 18 M at 128 ranks).
   - The node count for about 1.9 GB per rank.
   - The par output interval: about 1–2 TB at 1 s. Check `blue_quota`.
2. **Periodic flow spin-up:** running (section 6). Open: is 100 s enough? Decide after looking at the slices; a probe or volume-averaged kinetic-energy history in `userchk` would make this quantitative.
3. **Multi-room stages:** the crossing counters carry over directly. Stage 2 (periodic in x only) needs only the `P` faces in x; the detection and the wall-damping switch are already per direction.
4. **ppiclF upstream bug:** report the `y1` reflection in `RemoveParticle`, or patch it locally if the built-in periodicity is ever used.
5. **Housekeeping:**
   - Done: production `room.par` restored in the v2 and periodic folders; `tools/par_vtu.py` and this folder committed.
   - Fix the execute bits in the older folders.
   - Decide whether to apply the array fix to the fluid-only cases for consistency.
6. **Still waiting:** time-averaging (`room5x5_v3`), the ACH for the 5×5 room, inlet injection, and 40° vs 60° for production.
