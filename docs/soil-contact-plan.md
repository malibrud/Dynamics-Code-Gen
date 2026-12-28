# Plan: deformable soil under both track models

Status: all five stages are built (`src/contact/heightfield.h`, `soil.h`,
`soil_contact.h`, `soil_engine.h`, `soil_test.c`, `src/sim/drawbar.h`,
`src/engine`; README, "Soil cells"). Soil sinks, keeps its ruts, resists shear by
Janosi and Hanamoto's curve, and is reached from a game engine through a C interface
that holds real time. One gate of stage 4 is not met: the belt pulls 12 to 13% more
than the shoe band on loam and clay and 18% on sand, where 10% was asked. The shear
modulus `K` comes from published tables, and for loam from a measurement too ("Soil
parameters"). The interface has not been run inside a real engine yet.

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
edge     F = A u w'(e) grad e                         u = energy held per area
```

`F_normal` is the gradient of the column's work at fixed `(x, y)`, along the
*track's* normal. That is what produces compaction resistance on the nose with
no separate term. The shear force and the slip use the same map, so the shear
power is exactly `A (t . s)`.

*Changed in stage 2, and back in stage 4.* Slip and shear follow the track's
slope, as in the prototype. Stage 2 had them follow the ground's, and stage 4
found that this cost the nose its thrust: a pushed track's pull was off by up to
28% at 5% slip and had the wrong sign at none. The edge force is new in stage 2: as a cell's covered fraction `w` changes, so does the energy
it holds, and this is what charges for it.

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

with `b` the track width. `zm` is the only persistent state. (As built, each cell
also keeps the fraction of it that has been pressed, for the side edges.)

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

*As built*, the limit is the one at the `J` a step ends with, which takes one
Newton step and one `exp`, and is right to 2e-8 of the strength. `J` counts
distance along the track's face. `Kt` defaults to `ku`.

- **Shear state resets when the cell unloads to zero pressure.** This corrects
  the earlier proposal to store shear in the rut. Each pass has to build its
  shear from zero, so only sinkage persists.
- **That includes lift-off between road wheels.** On firm ground the belt does
  lift: the settled `m113_ale` has five separate patches per track, at up to
  about 125 kPa, not one uniform patch. Each wheel then restarts the curve.
  This is a modelling choice, and traction depends on it a great deal: see
  stage 4's result.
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

*Measured in stage 2, rigid ground:* `m113_ale` takes 77 to 84 us per step on
5 cm cells against 62 on pads, so 2.2 to 2.4x real time. *Since the belt got 15
nodes and bending stiffness (stage 3):* 117 to 124 on rigid cells against 97 on
pads, and 125 to 137 on soil, so 1.4 to 1.5x real time there. *With shear
(stage 4):* 147 to 151 on soil against 132 to 135 before, measured in turn, so
1.25x real time; 152 to 155, or 1.2x, with every cell sliding.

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

**Result (2026-12-22): it closes, go on to stage 3.** `m113_ale` turned 42
degrees in 4 s, 3.1 kJ passed in and out through the side edges, and 0.07% of
the energy that moved was unaccounted for. The other gates pass, two of them
restated:

- *Unpowered hull still* became "ranges over less than one cell". `m113_ale`
  ranges over 1.5 mm, but `track_min_ale` rocks through 32 mm on 5 cm cells and
  4 mm on 2.5 cm ones: the energy held ripples as the belt's ends pass over cell
  centres.
- *Ride height within 1 mm* holds for both belts and for `m113`. For the small
  shoe bands it is 1 mm or a tenth of the sinkage, because sampling
  `track_demo`'s pads more finely moves its hull 3.5 mm by itself.

Two things the plan did not foresee, both only in the shoe band: slip has to
come from shoe positions and not velocities, and the band's last chord has to
end on the first shoe's pin. The README says why.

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

**Result (2026-12-23).** The column, pushed-track, ledger and conservation gates
pass. Two expectations in this plan were wrong:

- *Ruts are far deeper than mean pressure says*: about 40 mm in loam,
  where 58 kPa gives 9. On rigid ground a road wheel stands on both halves of its
  patch. In soil that stays down it stands on the leading half, so peaks are 110
  to 190 kPa. Halving the cells changes the rut 1%, halving the step 0.2%.
- *A second pass is not nearly free*, for the same reason. It adds 24% of the
  first pass's compaction work on loam, 36% on clay and 31% on sand, and a third
  adds 11, 20 and 18%. `tools/track_strip.py` expects 25 to 35% of a belt and 23
  to 31% of shoes. The gate is now under 40%, and falling from pass to pass.

*(These ruts are from before stage 4. Shear as soil has it, not mu 0.8, makes them
43.5, 51.7 and 127.8 mm for the shoes, and the belt 0, 3 and 5% shallower.)*

**Belt against shoe band: within 10%, after three changes to the belt.** As first
built it cut 23, 26 and 11% too deep, and its rut did not settle as nodes were
added.

| rut, mm | shoe band | belt, first | belt now | |
| --- | ---: | ---: | ---: | ---: |
| sandy loam | 38.5 | 47.3 | 40.5 | +5% |
| clayey soil | 43.8 | 55.1 | 45.2 | +3% |
| dry sand | 118.7 | 131.5 | 115.0 | -3% |

- *Bending stiffness*, 75 N m^2, for the shoes being straight from pin to pin.
- *Nodes at the road wheels.* Spread evenly they gave anything from 12 to 32 mm
  in the same soil by where they happened to fall.
- *The shear's lever arm.* Friction on the pad face, 3 cm below the pins, resists
  a shoe's tipping. The shoe band had it and the belt did not: without it the
  shoe band's rut in loam is 46.4 mm, not 39.5 (both over 6 s).

The first two numbers come from `tools/track_strip.py`, which rolls five loaded
wheels over a chain of rigid shoes and over a beam, with no vehicle in it. Neither
was adjusted to the vehicle's ruts. README, "Bending stiffness", has the rest.

One difference is left in: the belt runs a third tighter (its tensioner carries
47 kN, the shoe band's 36), because shoes sink into the sprocket and idler and the
belt cannot. More tension makes shallower ruts, so this hides some depth. With
the tensions matched the belt was 8, 4 and 2% too deep, still inside the gate.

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

**Result (2026-12-23).** The column and pushed-track gates pass. The vehicle gate
against the integral passes with one change to it. The belt against the shoe band
**passes the 10% on loam alone**. (Figures from here to the end of stage 4 were taken
again on 2026-12-27, when the ground began to let go at 10 kPa: "Letting go" below.)

*Column:* the curve to 2e-8, energy to round-off with pressure varying.
*Pushed track:* 0.34% at worst at 5, 20 and 40% slip. At none, 0.50% against an
integral that includes the soil's elastic give, and 3.1% against one without.
Getting there took two fixes: the track's slope (section 2 above), and a shear
damper that takes only the room its spring leaves under the limit. Before, a
column starting to slide carried its load on the damper, and the nose lost 60% of
its pull in loam.

*Vehicle.* The sprockets are held at 2.5 m/s of track and the hull is held back to
the slip asked for; the force that takes is the drawbar pull.

| pull, kN, at slip | 0% | 5% | 20% | 40% |
| --- | ---: | ---: | ---: | ---: |
| loam, shoes | 0.7 | 12.7 | 35.4 | 46.3 |
| loam, belt | 0.2 | 13.2 | 38.2 | 48.8 |
| clay, shoes | 0.1 | 9.9 | 19.8 | 21.6 |
| clay, belt | -0.5 | 11.1 | 21.9 | 24.2 |
| sand, shoes | 0.0 | 10.8 | 30.3 | 39.4 |
| sand, belt | -1.1 | 11.5 | 34.4 | 44.0 |

- **Against the integral.** The textbook gives the whole track one speed over the
  ground. A real pad face, 3 cm outside the pins, swings back as it comes down
  under a wheel and forward as it leaves. From 20% slip up the textbook integral is
  within 5% of the belt and 7% of the shoes, so it misses the 5% asked for on the
  shoes in three cases of six. With each piece of track's own speed it is within 2.7% for both. The
  gate is now 5% on that one and 10% on the textbook's, from 20% slip up, and 2% of
  the vehicle's weight on the first at any slip. Near none the textbook's says
  nothing: the swing is all the slip there is.
- **Belt against shoes at 20% slip: +8% on loam, +11% on clay, +14% on sand.** The
  belt's pull is too high. Shoes are flat plates and leave a washboard 2 to 3 mm
  high; the next pads meet its crests first, so their ground starts over about
  seven times a pass, and the smooth belt's five times. The shoes also sink 7 to
  14% deeper. It is not the grid: on sand, halving the cells moves the shoes' pull by
  0.5% and the belt's by 0.3%. The build prints a miss and fails only past 15% (kept,
  2026-12-24).
- **Letting go (2026-12-27).** Ground starts over once it is pressed by less than
  10 kPa. Until then it was at nothing, and on sand at 5% slip the belt pulled 12.8 kN
  on 5 cm cells and 14.8 on 3.5 or 2.5. The cells were not to blame: between its
  first two road wheels the belt hovered within some 0.2 mm of the rut, and a cell let
  go of for one step started over, while one touched by a few kPa kept all its shear.
  A ripple of 3 to 24 um at the wheels, at the rate cells pass, decided which. No cell
  got across on 5 cm, 29% did on 3.5 and 36% on 2.5, and it all showed under the second
  wheel: 5.8, 7.9 and 8.1 kN of shear, against 0.2 of difference at most elsewhere.

| belt on sand, 5% slip, kN; cells | 2.5 cm | 3.5 cm | 5 cm | 6 cm |
| --- | ---: | ---: | ---: | ---: |
| let go of at nothing | 14.8 | 14.8 | 12.8 | 12.3 |
| at 4 kPa | 12.4 | 12.4 | 12.4 | 11.9 |
| **at 10 kPa** | 11.6 | 11.6 | 11.5 | 11.1 |

  At 20% slip 5 and 2.5 cm differ by 2.7% with 4 kPa and 0.3% with 10. **The 10 has no
  source**: Mark chose it for that, and it costs the belt 5% of its pull on loam and
  sand at 20% slip, 2% on clay, and the shoes 1 to 2%. Under a vehicle that presses
  with less than 50 kPa in the mean it is a fifth of that, or a light one would find
  nothing to pull on.
- **The reset decides a lot.** With the shear kept between wheels:

| pull at 20% slip, kN | loam | clay | sand |
| --- | ---: | ---: | ---: |
| shoes, starting over / kept | 35.4 / 54.2 | 19.8 / 23.8 | 30.3 / 45.8 |
| belt, starting over / kept | 38.2 / 54.2 | 21.9 / 24.7 | 34.4 / 48.3 |

  Kept, belt and shoes agree to 0, 4 and 5%.
- **So does `K`.** Loam at 5, 10 and 25 mm gives the shoes 50.8, 46.7 and 35.4 kN,
  and the belt 2, 3 and 8% more. 25 is the one with a source: "Soil parameters".

Of 17 deliberate breaks in the law, the map and the belt's harness, all were
caught. Of three in the shoe band's harness one was not: the tow's work left out of
its energy sum, which that one-sided gate reads as a loss. The belt's ledger does
catch it.

### Stage 5: engine adapter and real-time check

- A small C API: create from a `TerrainSource`, step, read changed tiles for
  drawing, invalidate a tile when the engine edits terrain, save and restore.
- Gate: `m113_ale` at 5 cm on rolling soil, under 187 us per step on average,
  with the worst step reported.
- Gate: save, run, restore, run again gives bit-identical results. The save
  therefore keeps full-precision tiles as they are and does not shrink them.

**Result (2026-12-25).** Both gates pass. The interface (`src/engine/track_engine.h`)
wraps a whole vehicle on its ground, not the soil alone: "step" means nothing to an
engine without the vehicle.

*Time*, 30 m over rolling loam at 5 cm: 138 to 146 us a step on average against
187.4. The worst step is 187 to 205 us of its own work, at most 6 in 42 682 over 187.4;
filling several tiles at once did not turn out to need spreading. The worst 60 Hz
frame is 15.3 to 15.8 of 16.7 ms by itself. Windows interrupting took it to 24 ms on this
desktop, so an engine should let the vehicle run a frame behind.

*Restore* is exact to the last byte of the state, in the same vehicle or another, with
tiles being recycled. Keeping full-precision tiles was not enough for that: the pool's
slots, ages and free list have to come along, since they decide which rut is rounded
next.

Not foreseen by this plan:

- *The stack.* The generated dynamics needs 1 MB of it, all a Windows thread has by
  default, and running out ends the process silently. `trkStep` looks first and refuses.
- *The parking brake* was sized for the sprocket, 0.9 kg m^2, and not for the belt it
  drives, 82. It wound up 15 mm on a 12% grade and the vehicle rocked for 6 s. Fixed
  for `belt_sim` too.
- *Edits reach two posts past what was edited*, because the surface is smooth, and
  cells under a track there have to be met afresh, or the damper takes the jump for a
  speed.

Of 19 deliberate breaks 18 were caught at once. The other, an edit that forgot those
two posts, is caught since the test looks at the tile beside.

The 10% and 5% agreement bounds in stages 3 and 4 were starting guesses. The two
results above say what became of them.

## Risks

| risk | what would show it | response |
| --- | --- | --- |
| A cell entering under the track's side starts with elastic energy nobody paid for, up to `p^2/2ku` (125 J per m^2 swept at 100 kPa) | stage 2 turn, ledger line | **settled in stage 2** for elastic ground: fade by coverage, and charge for it. Stage 3 does the same for compaction work, which is not paid back |
| `ku` at 4e7 makes the belt chatter between stiff wheels and stiff soil, since the step rule treats the two springs separately | wheel and ground load ripple in stage 2 | use the combined stiffness in the step rule, or lower `ku` and accept shallower ruts on clay |
| Very soft soil buries the track (snow at mean pressure gives 0.45 m) | sinkage past ground clearance | report it as out of range; hull contact is not modelled |
| Steep belt near the end rollers has no single height per column | rut edges, climbing out | skip chords steeper than about 60 degrees and report any load lost |

## Soil parameters

`n`, `kc`, `kphi`, `c` and `phi` below match table 1 of
[NASA/TM-20250006958](https://ntrs.nasa.gov/api/citations/20250006958/downloads/TM-20250006958.pdf)
("Dry Sand", "Sandy Loam" at 15% moisture, "Clayey Soil" at 38%, the first "Snow
(US)"). That table has no `K`. The table has other rows for the same soil names that
differ by up to a factor of 35 in `kphi`, so these describe four samples, not four
kinds of ground.

**Where `K` comes from** (searched 2026-12-26):

| | dry sand | sandy loam | clayey soil |
| --- | ---: | ---: | ---: |
| used here, mm | 25 | 25 | 10 |
| [Chamorro Coneo et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12246062/), table 4, beside these rows | 25 | 25 | 10 |
| [Loya and Tallapragada 2026](https://arxiv.org/abs/2603.28965), table 2, beside these rows | | 25 | 10 |
| [Yu 2006](https://repository.up.ac.za/server/api/core/bitstreams/618346d0-fe04-4a36-b96d-7d6a442c08dd/content), table 6.4, measured | | 28.5, 28.8, 27.8 | |
| Wong's ranges, as [Altair](https://help.altair.com/hwdesktop/hwx/topics/motionview/soft_soil_tire_r.htm) quotes them | 10 firm, 25 loose | | about 6 at most compact |

- *Loam is supported by measurement.* Yu pulled a piece of rubber track over a sandy
  loam at 7.8, 13.3 and 21% moisture and 48 to 111 kPa, and fitted Janosi and
  Hanamoto's curve. Ours is at 15% and 58 kPa mean. It is rubber on soil, as an M113's
  pads are. At 28.5 mm loam's pull at 20% slip is 5% lower for the belt and 6 for the shoes.
- *Clay rests on tables only.* The first credits Wong's "Theory of Ground Vehicles"
  and Yong's "Vehicle Traction Mechanics", the second nobody. Neither book was opened.
- *Snow's 40 is inside* the 25 to 50 mm that Altair quotes from Wong for fresh snow.
- *Sand was at 10 until 2026-12-26*, which is firm sand's. This one is loose: the
  M113 sinks 13 cm. Its 25 rests on one table and Wong's range. What that changed:

| sand | 5% slip | 20% slip |
| --- | ---: | ---: |
| shoes, kN (at 10 mm) | 10.8 (21.3) | 30.3 (39.2) |
| belt, kN (at 10 mm) | 11.5 (23.0) | 34.4 (42.6) |
| belt over shoes, 5 cm cells | +7% | +14% |
| belt over shoes, 2.5 cm cells | +12% | +14% |

  *The gap between belt and shoes* grows with `K`, as loam's does: the slower shear
  builds, the more each start over costs, and the shoes start over more often. Loam
  has the same `K` and 8%; sand has 5% even with the shear kept.

| soil | n | kc (kN/m^(n+1)) | kphi (kN/m^(n+2)) | c (kPa) | phi (deg) | K (mm) | sinkage at 58 kPa |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dry sand | 1.1 | 0.99 | 1528.43 | 1.04 | 28 | 25 | 51 mm |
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
