# Plan: deformable soil under both track models

Status: stage 1 is built (`src/contact/heightfield.h`, `src/contact/soil_test.c`,
`models/courses/rolling.ground`). Stages 2 to 5 are not started.

## Goal

`m113_ale` drives over a game engine's terrain in real time, sinks into it,
leaves ruts that a later pass feels, and gets its traction from soil shear.
`m113` (the shoe band) runs on the same soil code and is the reference the belt
is checked against.

Done means all five stages below pass their gates, and `m113_ale` on soil at
5 cm cells costs less than its 187 us step.

**Not in this plan:** berms and bulldozing, slip sinkage (digging in by
spinning), rate-dependent soil, hull belly contact, and rigid mesh obstacles
mixed into soft ground. Each is listed at the end with what it would need.

## What exists, and what changes

| | today | after |
| --- | --- | --- |
| contact points | samples on the vehicle query the terrain | soil cells query the track |
| ground state | friction anchors per shoe pad sample (opt-in); none for the belt | sinkage per cell, kept; shear per cell, only while loaded |
| belt width | one line of samples at the belt's centre | real 0.36 m width, so cross-slope and turning loads exist |
| belt parked on a slope | creeps (regularized friction only) | holds, through the cells' shear state |
| `plane` and `profile` terrain | exact signed distance | unchanged, same code path, same gates |

The signed-distance path stays for steps, half-rounds and every existing
course. A heightfield cannot have a vertical face, and those courses are
vertical faces. The new path is for `heightfield` terrain only.

## The design

### 1. Cells are the contact points

The soil is a world-aligned square grid. Each step, every lower-run belt chord
or shoe pad is projected onto the grid, and each covered cell gets the height
of the lowest track surface above it. A cell then evaluates one vertical soil
column and returns a force.

- **Two passes per step.** Pass 1 records the lowest track surface per cell.
  Pass 2 evaluates each touched cell exactly once. The state update has to
  happen once per cell, and neighbouring shoes can cover the same cell.
- **Fractional width.** A cell straddling the track's side edge counts by the
  fraction covered. Counting whole cells is not good enough: at 5 cm the
  0.36 m track covers 8 rows, and the prototype carried 11% too much load.
- **Pad depth.** The cell's surface is raised by `hPad * sqrt(1 + |grad h|^2)`
  and compared with the pin line. That is linear in the station positions, so
  it stays an exact potential, and it equals today's law on level ground. (On a
  slope the vertical gap makes it slightly stiffer: 3.5% at 15 degrees.)
- **Shoe pads cover the full pitch** (0.154 m) on this path, not the 0.12 m
  plate, so adjacent pads tile and both models put the same area on the soil.

### 2. Where the force goes

For a track surface of height `zt(x, y)` over a column of area `A`, with
pressure `p` and shear stress `(tx, ty)`:

```
normal   F = p A (-dzt/dx, -dzt/dy, 1)
shear    F = A ( tx, ty, tx dzt/dx + ty dzt/dy )
slip     s = ( ux + uz dzt/dx,  uy + uz dzt/dy )      u = material velocity
```

`F_normal` is the gradient of the column's work at fixed `(x, y)`, along the
*track's* normal. That is what produces compaction resistance on the nose with
no separate term. The shear force and the slip use the same map, so the shear
power is exactly `A (t . s)`.

- **Belt:** split between the chord's two stations by position along the
  chord. All of the normal force goes in the conservative slot `[0..2]`,
  because it depends on shape alone. Shear goes in `[3..5]`.
- **Belt width:** a force at lateral offset `e` is the station force plus a
  pure couple `(e * yhat) x F` on the hull. Both belt models' hulls need
  `fext 1`; `m113_ale`'s has it. The loader should reject a model without it.
- **Shoes:** an ordinary wrench on the shoe body.

### 3. Normal law

```
loading past the deepest sinkage zm:   p = min( B z^n, ku z ),  B = kc/b + kphi
otherwise:                             p = max( 0, p(zm) - ku (zm - z) )
```

with `b` the track width. `zm` is the only persistent state.

- **Passive if** `ku` is at least the loading curve's slope. The `ku z` cap
  guarantees that near zero for `n < 1`, where Bekker's slope is infinite. For
  `n > 1` the slope grows with depth, so the loader must check it at the
  deepest sinkage allowed.
- **`ku` defaults to 4e7 Pa/m.** Matching today's ground stiffness (7.9e6) is
  wrong for firm soil: clay would stay purely elastic up to 67 kPa, above the
  vehicle's 58 kPa mean pressure, and leave almost no rut. At 4e7 that limit is
  13 kPa. The step still comes from the road wheels (ground 1.99e-4 s, wheels
  1.87e-4 s).
- **The damper sits inside the yield surface.** Elastic force plus damper is
  the trial value, clamped to the Bekker curve. Adding a damper on top of the
  yield pressure would contribute tens of kPa as each wheel presses in, which
  is as large as the soil pressure itself.

### 4. Shear law

Janosi-Hanamoto as hardening plasticity, with `J` the total shear displacement
on the loading curve and `j` the elastic part:

```
trial   t = Kt (j + s dt)
limit   Y(J) = (c + p tan phi) (1 - exp(-J/K))
if |t| > Y:   J += (|t| - Y)/Kt,   t scaled back to Y(J)
```

The `J` update is closed form, with no iteration. `Kt` defaults to `ku`.

- **Shear state resets when the cell unloads to zero pressure.** This corrects
  the earlier proposal to store shear in the rut. Each pass has to build its
  shear from zero, so only sinkage persists.
- **That includes lift-off between road wheels.** On firm ground the belt does
  lift: the settled `m113_ale` has five separate patches per track, at up to
  about 125 kPa, not one uniform patch. Each wheel then restarts the curve.
  This is a modelling choice, and stage 4 measures how much traction depends
  on it.
- **Known limit:** after a slip reversal the shear returns at full strength
  instead of building up again.
- **Rigid heightfield ground is the same law** with `B` infinite and `K` zero:
  an elastic column with a Coulomb anchor. One kernel covers both.

### 5. Terrain source and ruts

The engine supplies heights and a material index in blocks of posts:

```c
typedef struct {
    void  *user;
    double x0, y0, dx;                     // post spacing dx
    int  (*posts)( void *user, int i0, int j0, int ni, int nj,
                   float *h, unsigned char *mat );
} TerrainSource;
```

- **Smooth surface.** Heights between posts are bicubic (Catmull-Rom), so the
  slope is continuous. Engines draw flat triangles, so our surface differs
  from the drawn one by roughly `curvature * dx^2 / 8`: about 12 mm for 1 m
  posts on a 10 m radius. Stage 5 hands our heights back for drawing.
- **Tiles of 32 x 32 cells**, made when first touched and found by hash. A
  tile caches height, slope, material and `zm`, so the engine is called once
  per tile, never in the inner loop.
- **Memory.** `zm` at 16 bits is 2 KB per tile, or about 33 MB of ruts per
  10 km driven. Full tiles come from a fixed pool near the vehicle; tiles
  leaving it shrink to the compact form.
- **Ownership.** The caller owns the soil, as with `GroundAnchors`, and it
  stays out of `Model`, which is copied by value and already strains the
  validator's stack. Exactly one soil evaluation per step.

## Evidence so far

A throwaway prototype (about 100 lines of C) pushed one rigid track, 2.67 m
flat with 23-degree ramps, over a soil grid at fixed sinkage and 2 m/s. The
reference is a direct integral of the textbook pressure and shear formulas
along the same profile.

| soil, slip | Fz cells / integral (N) | Fx cells / integral (N) |
| --- | --- | --- |
| sandy loam, 20% | 55 863 / 55 863 | 31 510 / 31 508 |
| clay, 20% | 55 799 / 55 799 | 16 617 / 16 616 |
| dry sand, 20% | 57 027 / 57 026 | 30 669 / 30 668 |
| sandy loam, 0% | 55 862 / 55 862 | 2 232 / 2 245 |
| dry sand, 0% | 56 909 / 56 909 | 19 186 / 19 215 |

- 5 cm and 2.5 cm cells give the same mean forces. So does a 17-degree yaw.
- Ripple at 5 cm is at most 0.8% of Fz. At 20% slip it is 0.9 to 1.3% of Fx.
- Over 2000 random paths per soil with varying pressure, no step created
  energy beyond round-off.
- **Positive thrust at zero slip is real, not a leak.** Belt on the sloped
  nose moves backward relative to the soil it presses on. Wong's wheel formula
  has the same term, and his uniform-pressure track formula leaves it out, so
  the gates below use the integral and not that formula.

**Not tested by the prototype:** the real belt's dynamics, moving side edges
in a turn, the damper, slopes, and the tile lookup.

## Cost

`m113_ale` measured 79 us per step today on this machine (the README says 68),
which leaves 108 us of the 187 us step. The prototype cost 25 to 40 ns per cell
when slipping, on one thread.

| cells | loaded cells, both tracks | soil cost | fits? |
| --- | ---: | ---: | --- |
| 5 cm | ~880 | 22 to 36 us | yes |
| 2.5 cm | ~3 450 | 86 to 138 us | not reliably |

**5 cm is the default.** 2.5 cm needs SIMD or a thread per track, and the
prototype shows no accuracy reason for it on smooth ground. Tile lookup and
scattering forces to stations are extra and unmeasured. The current ground
sampling, about 9 us, goes away on this path. The shoe band has no headroom
(1.07x) and will run slower than real time on soil, which is fine for a
reference.

## Stages

Each stage is a commit or a few on master, with its gates in `build.bat` and
its section in the README. Every existing gate keeps passing throughout, and
`plane` and `profile` results do not change.

### Stage 1: terrain source

Files: `src/contact/heightfield.h`, a `heightfield` key in `src/model/model.h`,
a model-free test `src/contact/soil_test.c`.

- The bicubic surface, tiles, hash, and a file-backed source for courses.
- Gates: slope matches finite differences, height and slope are continuous
  across post and tile edges, a plane is reproduced exactly, a sinusoid
  converges as posts are refined, and touching tiles in any order gives
  identical results.

### Stage 2: cell contact on rigid ground

Files: `src/contact/soil.h` (the column law), `src/contact/soil_contact.h`
(projection and force mapping for both models), hooks in `belt_sim.c` and
`sim/main.c`.

This stage carries the most risk: it replaces how contact is sampled, before
any soil is involved.

- Gates on force mapping: the elastic force matches a finite difference of the
  potential for both models, hull couple included, and the total wrench equals
  an independent sum over cells.
- Gates on a flat heightfield against `plane`, at the same stiffness per area:
  settled load within 1% of weight, ride height within 1 mm, ledger closed to
  1%, unpowered hull still.
- A 15-degree parked hold for the belt, which it cannot do today.
- A belt driven in a turn, so cells enter and leave through the side edges,
  with that energy as its own ledger line.

**Decision point:** if the ledger does not close in the turn, fix the edge
treatment before stage 3.

### Stage 3: sinkage and ruts

- The Bekker column, `zm` in tiles, `soil` blocks in ground files, and plastic
  work as a ledger line summed per cell.
- Soil runs start from first touch at full stiffness. Ramping stiffness while
  settling would stamp a false rut.
- Gates on one column: the Bekker curve, the unload slope, and the
  random-path passivity test.
- Gates on a pushed rigid track: the integral above for Fz, and for Fx with
  shear off, which is compaction resistance alone.
- Gates on the vehicle: ledger to 1%, and a second pass in the same rut doing
  under 10% of the first pass's plastic work.
- Belt and shoe band agree on mean rut depth within 10% on sandy loam and clay.

### Stage 4: shear

- The shear law replaces the Coulomb limit on soil cells.
- Gates on one column: the Janosi-Hanamoto curve to round-off, and passivity
  with pressure varying.
- Gates on a pushed rigid track: the Fx integral at 0, 5, 20 and 40% slip,
  within 1%.
- Gates on the vehicle: drawbar pull against slip, compared with the same
  integral fed the *measured* pressure profile, within 5%.
- Belt and shoe band agree on drawbar pull within 10% at 20% slip.
- Report, not a gate: traction with and without the reset between road wheels.

### Stage 5: engine adapter and real-time check

- A small C API: create from a `TerrainSource`, step, read changed tiles for
  drawing, invalidate a tile when the engine edits terrain, save and restore.
- Gate: `m113_ale` at 5 cm on rolling soil, under 187 us per step on average,
  with the worst step reported.
- Gate: save, run, restore, run again gives bit-identical results. The save
  therefore keeps full-precision tiles as they are and does not shrink them.

The 10% and 5% agreement bounds in stages 3 and 4 are my starting guesses.
Revisit them once the first numbers are in, and record why if they change.

## Risks

| risk | what would show it | response |
| --- | --- | --- |
| A cell entering under the track's side starts with elastic energy nobody paid for, up to `p^2/2ku` (125 J per m^2 swept at 100 kPa) | stage 2 turn, ledger line | start such cells unloaded and let them yield up, or fade by coverage |
| `ku` at 4e7 makes the belt chatter between stiff wheels and stiff soil, since the step rule treats the two springs separately | wheel and ground load ripple in stage 2 | use the combined stiffness in the step rule, or lower `ku` and accept shallower ruts on clay |
| Very soft soil buries the track (snow at mean pressure gives 0.45 m) | sinkage past ground clearance | report it as out of range; hull contact is not modelled |
| Steep belt near the end rollers has no single height per column | rut edges, climbing out | skip chords steeper than about 60 degrees and report any load lost |

## Soil parameters

The prototype used the values below **from memory**. A web search did not
confirm them. Check them against the soil tables in Wong's *Theory of Ground
Vehicles* before they go in a course file.

| soil | n | kc (kN/m^(n+1)) | kphi (kN/m^(n+2)) | c (kPa) | phi (deg) | K (mm) | sinkage at 58 kPa |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dry sand | 1.1 | 0.99 | 1528.43 | 1.04 | 28 | 10 | 51 mm |
| sandy loam | 0.7 | 5.27 | 1515.04 | 1.72 | 29 | 25 | 9 mm |
| clayey soil | 0.5 | 13.19 | 692.15 | 4.14 | 13 | 10 | 6 mm |
| snow | 1.6 | 4.37 | 196.72 | 1.03 | 19.7 | 40 | 448 mm |

`ku` is not a table value here. Wong gives a depth-dependent unloading
stiffness; a constant is the simplification this plan starts with.

## Left for later

- **Berms and bulldozing:** moving displaced volume to neighbouring cells, and
  a wall force on the track's sides and nose.
- **Slip sinkage:** a term growing `zm` with `J`. It matters for getting stuck.
- **Mesh obstacles:** closest point on the mesh with a radius `r`, which rounds
  every convex edge the way `fillet` does, through the existing signed-distance
  path alongside soil.
- **2.5 cm cells:** SIMD over cells, or one thread per track.
