// Mechanism definition file: parser and in-memory model.
//
// Shared by the code generator (src/codegen), the dense validator
// (src/validate), and the benchmark (src/bench), so there is exactly one
// definition of the mechanism and one parser.
//
// File format: line-based, '#' starts a comment, blank lines ignored.
//
//   gravity <gx> <gy> <gz>       physical gravity vector (e.g. 0 0 -9.81)
//
//   body                         starts body i (bodies are numbered in file order)
//   parent <p>                   parent body index; -1 = fixed base. Must be < i.
//   joint <type> [axis]          type: revolute | prismatic | cylindrical |
//                                spherical | floating
//                                axis: x | y | z (required for revolute,
//                                prismatic, cylindrical)
//
// Joint coordinate conventions
// ----------------------------
// A joint coordinate q is the ordinary physical coordinate, and qd is its
// honest time derivative:
//
//   revolute:  q is a right-handed rotation of the child frame by +q about
//              the +axis, qd = dq/dt, and tau is a couple about the +axis.
//   prismatic: q is the displacement along the +axis, qd = dq/dt, and tau is
//              a force along the +axis.
//
// So a single-DOF joint integrates with plain q += qd*dt. This is worth
// stating because it is NOT what falls out of Featherstone's formulation for
// free: the Plucker E block is a coordinate transform (child-from-parent), so
// a child physically rotated by R has E = R^T. spatial_v2 folds that
// transpose into rotx/roty/rotz; this project instead writes the ordinary R
// and transposes it explicitly where the transform is built (see
// Xform::setJointRot in src/codegen/xform.h and jointXS in
// src/validate/dense.h). Using R directly as E -- which this project did
// until the Chrono cross-check caught it -- silently makes q and qd
// opposite-handed: forward dynamics stays self-consistent, but any
// integrator stepping q += qd*dt drives the mechanism backwards.
// src/chrono/main.cpp asserts qd == dq/dt on every model to keep this fixed.
//
// A 'floating' joint gives the body all six DOF relative to the fixed base:
// a genuine free-flying body (RBDA sec 9.4), with the orientation carried as
// a unit quaternion so there is no gimbal lock anywhere. It must be attached
// to the base (parent -1). Because a quaternion has four components, the
// position and velocity coordinate counts differ (nq != nv):
//
//   q  slots (7): [ qw qx qy qz ] unit quaternion (normalized on input, so
//                 any nonzero quaternion is accepted) giving the body's
//                 ordinary attitude, i.e. it rotates BODY coordinates into
//                 BASE coordinates; then [ x y z ], the position of the body
//                 frame in base coordinates
//   qd slots (6): the body's spatial velocity IN ITS OWN FRAME,
//                 [ wx wy wz vx vy vz ]
//
// out_qdd gets the corresponding 6 spatial-acceleration slots. Because q and
// qd are in different frames here, a floating body does NOT integrate with
// q += qd*dt; the rates are
//
//   Qdot = 0.5 * Q x (0, w)      (quaternion product, w = qd[0..2], body frame)
//   rdot = R(Q) * v              (v = qd[3..5], body frame)
//
// which is the integrator's job, not this function's. integrateQ() in
// src/chrono/main.cpp is a worked reference implementation. Use
// modelNq()/modelNv() (m->nq, m->nv) and the per-body offsets m->qidx[i],
// m->vidx[i] to address the packed q/qd vectors.
//   tree <x> <y> <z>             translation from the parent's frame to this
//                                joint's frame (no fixed rotation yet)
//   mass <m>
//   cg <x> <y> <z>               CG location in this body's frame
//   inertia <xx> <yy> <zz> <xy> <yz> <zx>
//                                rotational inertia about the CG; actual matrix
//                                entries (off-diagonal minus signs absorbed)
//   fext <0|1>                   1 = generate support for an external spatial
//                                force on this body
//
// Kinematic loops (RBDA ch. 8)
// ----------------------------
// After the bodies, a mechanism may declare loop-closing joints. The bodies
// always form a spanning tree; a loop joint adds CONSTRAINTS between two
// existing bodies, never coordinates, so nq/nv are untouched (method 2 of
// RBDA sec 8.5: solve for the constraint forces lambda first).
//
//   stab <Tstab>                 global: Baumgarte stabilization time constant
//                                in seconds (RBDA sec 8.3, alpha = beta =
//                                1/Tstab). Default 0.1.
//
//   loop                         starts a loop joint
//   predecessor <p>              body index, or -1 for the fixed base
//   successor <s>                body index, or -1 for the fixed base
//   joint <type> [axis]          type: revolute | prismatic | cylindrical |
//                                spherical | point-on-line | distance
//                                axis: x | y | z (all types except spherical
//                                and distance)
//   ptree <x> <y> <z>            translation, predecessor body frame -> loop
//                                joint frame (RBDA's XP)
//   stree <x> <y> <z>            translation, successor body frame -> loop
//                                joint frame (RBDA's XS)
//   length <d>                   distance joints only: the imposed distance
//                                between the ptree and stree anchor points
//                                (must be positive)
//
// A loop joint imposes nc constraints: revolute/prismatic 5, cylindrical 4,
// spherical 3, point-on-line 2, distance 1. point-on-line is RBDA sec 8.10's
// sphere-in-cylinder: it constrains only the two translations perpendicular
// to the axis, and exists so planar loops can be closed WITHOUT redundant
// constraints -- a planar loop closed by a revolute has rank(K) = 2 < nc = 5,
// which this pipeline rejects (the validator checks rank(K) = nc and fails
// the build; see README). Close planar loops with point-on-line.
//
// distance is a rigid massless rod of length d between the ptree point on
// the predecessor and the stree point on the successor (ball joints at both
// ends): the single scalar constraint |p_s - p_p| = d. Its position error is
// carried in the squared form delta = (|rho|^2 - d^2)/2, rho = p_s - p_p,
// which is polynomial in the state (no square roots anywhere) and whose
// gradient is exactly the K row, so closure projection works unchanged.
//
// Points of interest and force elements
// --------------------------------------
// After the bodies (interleaving with loop blocks is fine; a 'poi', 'tsda',
// or 'rsda' keyword ends any open body/loop block, exactly as 'body' and
// 'loop' end each other):
//
//   poi <name> <body> <x> <y> <z>   one line; named point at (x y z) in
//                                   <body>'s frame; body -1 = fixed base
//
//   tsda <name>                     translational spring-damper-actuator
//     from <poi-name>               anchor 1 (order defines rho = p_to - p_from)
//     to <poi-name>                 anchor 2
//     k <k>                         spring rate, N/m       (default 0)
//     c <c>                         damping, N/(m/s)       (default 0)
//     l0 <l0>                       free length, m         (default 0)
//     input                         optional: reserve an act[] slot
//
//   rsda <name>                     rotational spring-damper-actuator
//     joint <body>                  acts on the tree joint of body <body>
//     k <k>                         Nm/rad (or N/m on a prismatic joint)
//     c <c>
//     q0 <q0>                       rest coordinate        (default 0)
//     input
//
// Force law (part of the contract):
//
//   TSDA: scalar tension f = k*(l - l0) + c*ldot + act[slot], positive f
//         pulls the two anchors together. l = |rho|, rho = p_to - p_from,
//         ldot = (rho . rhodot) / l.
//   RSDA: generalized force on the joint coordinate
//         tau_e = -k*(q - q0) - c*qd + act[slot], positive act drives +q.
//
// A TSDA anchor pair coincident on the same body at the identical local
// point is a model error: l = 0 for all time and f/l divides by zero.
//
// Validation: POI names must be unique; TSDA names unique among TSDAs and
// RSDA names unique among RSDAs (names are length-limited to
// MODEL_NAME_LEN - 1 and counts to MODEL_MAX_POI / MODEL_MAX_ELEM). A poi's
// body must be -1 or a declared body index. A tsda's anchors must resolve
// to distinct, already-declared POIs. An rsda's joint must be a single-DOF
// tree joint (revolute or prismatic) -- floating/spherical/cylindrical are
// rejected. act[] slots are assigned in declaration order across both
// element kinds.
//
// Track bands
// -----------
// A closed band of identical shoes riding on a set of rollers -- tens of
// bodies per side, so it is declared once and EXPANDED by modelLoad rather
// than hand-written:
//
//   track <name>                  starts a track block
//     root <b>                    body whose frame the band geometry is in
//                                 (the hull); the band lies in its x-z plane
//     plane xz                    the only supported plane (pin axis y)
//     shoes <N>                   N >= 3
//     pitch <p>                   declared pin-to-pin. ADVISORY: the length
//                                 actually used is perimeter/N (linkLen), so
//                                 the shoes close on the path exactly
//     mass <m>                    per shoe
//     cg <x> <y> <z>              per shoe; the shoe frame is at its own pin,
//                                 the next pin is at +linkLen on x
//     inertia <xx> ... <zx>       per shoe, about the CG
//     fext <0|1>                  per shoe
//     roller <b> <r> [end] [drive] [teeth <n>]
//                                 a cylinder of radius r on body b (declared
//                                 before the track). Exactly TWO must be
//                                 'end': the sprocket and idler, whose centers
//                                 define the belt path. 'drive'/'teeth' mark
//                                 positive tooth engagement. Both ends must be
//                                 rigidly located in the root frame at the
//                                 design pose
//     pad <z> <lx> <ly> [nx ny]   the shoe's ground-contact plate: shoe-local z
//                                 of the pad face, then its footprint along x
//                                 (link direction) and y (pin axis). The ground
//                                 engine samples the face on an nx x ny grid,
//                                 ends included (default 2 x 2: the four
//                                 corners), and a band without it has no path
//                                 to the ground. The pad's total stiffness is
//                                 the same at any grid; a finer one only sees
//                                 a narrower terrain feature, such as a step's
//                                 lip under the middle of the pad
//     thickness <t>               pad face to inner running face. The shoe is a
//                                 plate: its outer surface is the pad and its
//                                 inner surface, at padZ + t, is what the ROAD
//                                 WHEELS roll on. Required if the band carries
//                                 any non-'end' roller
//     kn/kt/mu <v>                roller contact material
//     ale wheels <d> [<fwd>]      an ALE belt (next entry) with its nodes where the
//                                 load is instead of evenly spaced: one at every
//                                 road wheel, one d before and one d after it.
//                                 Evenly spaced nodes hold a wheel's load well or
//                                 badly by where they happen to fall. Nodes do
//                                 not move with the wheels, so <fwd> says how far
//                                 along +x a wheel rides from its design place once
//                                 the vehicle's weight is on it (trailing arms
//                                 swing it by centimetres; default 0)
//     bend <EI>                   an ALE belt's bending stiffness, N m^2 (default
//                                 0): what the shoes' length does for a track, as
//                                 belt_geom.hpp explains and tools/track_strip.py
//                                 works out
//     ale <nodes>                 a planar ALE BELT instead of shoes (see
//                                 src/model/belt_desc.h and src/belt/): no shoe
//                                 bodies and no closure loop, but <nodes>
//                                 (2..BELT_MAX_NODES) lower-run nodes, each a
//                                 z-deflection coordinate appended after every
//                                 body's coordinates. 'shoes' is ignored;
//                                 'pitch', 'mass' and 'inertia' give the belt's
//                                 mass (mass/pitch) and rotary inertia
//                                 (Iyy/pitch) per length. Exactly one 'end'
//                                 roller must be 'drive': the no-slip sprocket,
//                                 a revolute-y body directly on the root. The
//                                 other end may ride a chain (a sliding idler
//                                 carrier), which then moves the wrap. The root
//                                 must be a floating body on the base. The
//                                 block becomes m->belt[], never m->track[], so
//                                 nothing that walks the shoe bands sees it
//     stations <n>                ale only: contact stations along the lower
//                                 run, evenly in node-span parameter from end
//                                 to end (default 4 per span)
//     wrap <n>                    ale only: contact stations around EACH end
//                                 roller's wrap, evenly in angle (default:
//                                 about the lower run's spacing). The front
//                                 wrap is what meets a step face first; 0
//                                 leaves the wraps without contact
//
// Which surface a roller touches is NOT the same for all of them, and the
// 'end' flag is what decides it:
//
//   sprocket, idler ('end')   the PINS. Tooth pockets on the sprocket; the
//                             belt path is built through pin centres, so
//                             pin-against-circle is what that geometry means.
//   road wheels (not 'end')   the shoe's inner RUNNING FACE, a flat between
//                             consecutive pins. A wheel rolling on pin points
//                             instead would sit R - sqrt(R^2 - ds^2/4) deep
//                             inside the surface it is supposed to roll on
//                             (9.4 mm on m113) and could fall between two pins
//                             whenever the pitch reached 2R -- neither of which
//                             is a real vehicle's behaviour.
//
// Ground
// ------
// At most one top-level 'ground' block. Top-level and not a 'track' key: there
// is one ground and (typically) two bands, and a per-band copy of the terrain
// is simply wrong once terrain stops being a constant. ('ground <axis>
// <offset>' inside a track block was the old spelling; it was never read, and
// modelLoad now rejects it rather than ignoring it.)
//
//   ground
//     plane <nx> <ny> <nz> <d>    the terrain, as the plane n.x = d with the
//                                 solid on the -n side. The normal is
//                                 normalized at load. Flat ground is
//                                 'plane 0 0 1 <z>'
//     profile                     OR a 2D section in world x-z, extruded along
//       pt <x> <z>                y: vertices walked from x = -inf to +inf with
//       arc <x> <z> <r>           the solid on the right (below), each reached
//       fillet <r>                by a segment ('pt') or an arc of radius |r|
//                                 ('arc'; r > 0 bulges up into the air, r < 0
//                                 down into the solid). Level rays run out to
//                                 infinity from both ends. Vertical faces and
//                                 overhangs are allowed; 'fillet' rounds every
//                                 line-line corner. A half-round of radius R
//                                 is 'pt x0-R z' then 'arc x0+R z R'
//     heightfield <file> <x0> <y0> <dx> [z0]
//                                 OR height posts on a square grid, read from
//                                 <file> (relative to this file; no spaces),
//                                 with post (0, 0) at world (x0, y0), posts dx
//                                 apart and z0 added to every height. The file
//                                 format and the smooth surface through the
//                                 posts are src/contact/heightfield.h's. Soil
//                                 contact terrain (docs/soil-contact-plan.md):
//                                 the pad engines refuse it
//     kn <v>                      normal stiffness PER CONTACT POINT, i.e. per
//                                 pad corner-equivalent (see 'pad')
//     mu <v>                      Coulomb friction, default 0.8
//     soil <material> n <v> kc <v> kphi <v> [ku <v>] [c <v> phi <v> K <v>]
//                                 ground of that material index yields (one
//                                 line per material; a 'plane' is all material
//                                 0, and one without a line is rigid). Bekker's
//                                 p = ( kc/b + kphi ) z^n with b the track's
//                                 width, IN THE TABLES' UNITS, kN and m:
//                                 kc kN/m^(n+1), kphi kN/m^(n+2). ku is the
//                                 unloading stiffness, kN/m^3, default 40000.
//                                 c (kPa), phi (degrees) and K (m) are its shear
//                                 strength, ( c + p tan phi )( 1 - exp( -J/K ) )
//                                 after shearing it by J: all three or none, and
//                                 none leaves it with friction 'mu'. (mu 0 turns
//                                 all shear off, soil's too.)
//                                 Needs soil cells (src/contact/soil_contact.h);
//                                 the pad engines refuse it
//
// A file holding only a ground block can replace a model's own: see
// modelLoadGround, and --ground in src/sim/main.c.
//
// The damping fraction is deliberately absent: it is ramped while a model
// settles, so it belongs to the run and lives in the force engine's runtime
// params, exactly as the track band's does.
//
// Expansion, done before coordinate layout so the shoes are counted into
// nq/nv: N shoe BODIES -- a floating anchor shoe parented to the base (it is
// held by contact, not by a mount) plus N-1 revolute-y pins -- and ONE
// point-on-line closure loop from the last shoe's trailing pin back to the
// anchor's leading pin. point-on-line, not revolute, for the same reason
// fourbar uses it: a planar loop closed by a revolute is overconstrained.
//
// The path is the taut band around the two END pulleys: two tangent runs plus
// the two outer wrap arcs, shoes laid evenly by arc length. Other rollers are
// kept for the contact force engine (which this loader does not implement)
// and do NOT shape the path, so a roller lying outside that two-pulley belt
// -- a tracked vehicle's road wheels, which really do push the lower run down
// onto themselves -- will intersect it at the design pose.
//
// A closed band cannot sit at q = 0, so the design pose goes into m->q0
// (quaternion + position for the anchor shoe, a turn angle per pin) and
// consumers seed their initial q from there. Every other body's design pose
// is 0, with quaternion identity for floating bodies.
//
// All joint types parse; which ones a given consumer implements is up to it
// (see modelUnsupported below for the current single-DOF pipeline).

#pragma once
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "belt_desc.h"

// Bumped from 32 so a generated track band (tens of shoes per side, two sides)
// fits. A ModelBody is small and Model is heap/stack-friendly at this size.
#define MODEL_MAX_BODIES 256
#define MODEL_MAX_Q  ( MODEL_MAX_BODIES * 7 ) // worst case: every body floating
#define MODEL_MAX_V  ( MODEL_MAX_BODIES * 6 )

#define MODEL_NAME_LEN 32
#define MODEL_MAX_POI 24
#define MODEL_MAX_ELEM 24

#define MODEL_MAX_TRACKS  4    // track bands (typically 2: left + right)
#define MODEL_MAX_ROLLERS 24   // rollers/wheels a single band may ride on
#define MODEL_MAX_PAD_SAMPLES 32   // padNx * padNy; sizes the anchor state per shoe

typedef enum {
    JOINT_REVOLUTE,
    JOINT_PRISMATIC,
    JOINT_CYLINDRICAL,
    JOINT_SPHERICAL,
    JOINT_FLOATING,    // genuine 6-DOF joint, quaternion orientation
    JOINT_POINTONLINE, // sphere-in-cylinder; loop joints only
    JOINT_DISTANCE,    // rigid rod between two anchor points; loop joints only
} ModelJointType;

typedef struct {
    int parent;            // -1 = base
    ModelJointType jtype;
    char axis;             // 'x' | 'y' | 'z'; 0 for spherical
    double tree[3];        // translation, parent frame -> joint frame
    double mass;
    double cg[3];
    double inertia[6];     // xx yy zz xy yz zx, about the CG
    int hasFext;
} ModelBody;

#define MODEL_MAX_LOOPS 40 // a 4-corner car needs 16 (4/corner); track bands add 1 closure each
#define MODEL_MAX_NC ( MODEL_MAX_LOOPS * 5 ) // worst case: every loop revolute/prismatic

typedef struct {
    int pred;              // predecessor body index; -1 = base
    int succ;              // successor body index; -1 = base
    ModelJointType jtype;  // constraint pattern only; a loop joint has no q/qd
    char axis;             // 'x' | 'y' | 'z'; 0 for spherical and distance
    double ptree[3];       // translation, predecessor body frame -> loop joint frame (XP)
    double stree[3];       // translation, successor body frame -> loop joint frame (XS)
    double length;         // distance joints: the imposed anchor-to-anchor distance
} ModelLoop;

// A named point fixed to a body's frame ("body" -1 = fixed base). A TSDA
// anchor *is* a poi, so anchors and observation points share one
// declaration; see the header comment above for the grammar.
typedef struct {
    char name[ MODEL_NAME_LEN ];
    int body;               // -1 = fixed base
    double p[3];             // local coordinates in body's frame
    int obsIdx;              // offset into out_obs (6 doubles: px py pz vx vy vz)
} ModelPoi;

typedef enum { ELEM_TSDA, ELEM_RSDA } ModelElemType;

// A force element: either a TSDA between two POIs or an RSDA on a tree
// joint. See the header comment above for the force-law signs.
typedef struct {
    char name[ MODEL_NAME_LEN ];
    ModelElemType type;
    int poi1, poi2;          // TSDA: 'from'/'to' indices into Model::poi[]
    int joint;                // RSDA: body index owning the tree joint
    double k, c, ref;         // ref = l0 (TSDA) or q0 (RSDA)
    int hasInput;
    int actIdx;                // slot in act[], -1 if !hasInput
    int obsIdx;                 // offset into out_obs (2 doubles)
} ModelElem;

// A cylinder the band rides on / contacts. 'isEnd' marks the two path-defining
// end pulleys (sprocket + idler) whose centers set the belt geometry; 'isDrive'
// marks the sprocket's positive tooth engagement. Body centers are read at the
// design pose from the referenced body's tree offsets (see trkBodyPosInRoot).
typedef struct {
    int body;                // roller/wheel body index (declared before the track)
    double radius;
    int isEnd;               // 1 = path-defining end pulley
    int isDrive;             // 1 = sprocket, positive tooth engagement
    int teeth;               // tooth count when isDrive
} ModelTrackRoller;

// A 'track' block: a closed planar band of identical shoes riding on the listed
// rollers. modelLoad expands it into shoe BODIES (a floating anchor shoe + a
// chain of revolute-y pins) plus one point-on-line closure loop; the contact
// data below is parsed and kept for the (separate) contact force engine, which
// this loader does not implement. The band lies in the root body's x-z plane at
// the end pulleys' lateral offset; every pin spins about y.
typedef struct {
    char name[ MODEL_NAME_LEN ];
    int root;                // hull body: geometry reference frame for the band
    int shoes;               // N
    double pitch;            // declared pin-to-pin (advisory; see linkLen)
    double mass;             // per shoe
    double cg[3];
    double inertia[6];
    int hasFext;
    double kn, kt, mu;       // roller contact material (for the force engine)
    int nroller;
    ModelTrackRoller roller[ MODEL_MAX_ROLLERS ];
    // Ground pad: the flat plate on the outside of a shoe that actually touches
    // the terrain, given as a plane at shoe-local z and a footprint. The ground
    // engine takes its four corners as contact points. Without it a band has no
    // path to the ground at all.
    int hasPad;
    double padZ;             // shoe-local z of the pad face (outward is -z)
    double padLen, padWid;   // footprint along x (link direction) and y (pin axis)
    int padNx, padNy;        // sample grid over the pad face, ends included;
                             // 2 x 2 is the four corners

    // Shoe thickness, pad face to inner running face. The road wheels roll on
    // that inner face -- NOT on the pins, which only engage the sprocket and
    // idler -- so the shoe is modelled as a plate and its two surfaces are
    // declared together rather than independently: runZ = padZ + thickness.
    double thickness;
    // 'ale <nodes>' / 'stations <n>': an ALE belt instead of shoes (moved to
    // m->belt[] during expansion).
    int ale;
    int aleNodes;            // evenly spaced nodes; 0 = placed at the road wheels
    double aleWheels;        // 'ale wheels <d> [<fwd>]': d
    double aleFwd;           //                           fwd
    double bend;             // 'bend <EI>'
    int aleStations;
    int aleWrap;             // stations per wrap; -1 = default
    // filled during expansion:
    int shoe0;               // body index of the floating anchor shoe
    double linkLen;          // actual shoe length used = perimeter / N
} ModelTrack;

// An ALE belt: the geometry and mass the generator and the belt reference
// need (BeltDesc), plus the contact data its force engine needs. Built from a
// 'track ... ale' block; see the grammar above.
typedef struct {
    BeltDesc d;
    double kn, kt, mu;       // wheel-belt contact material, from the track block
    int    hasPad;
    double padZ, padWid;     // ground face: offset from the pin line (outward
                             // is -z, as for a shoe) and width across y
    double thickness;        // pad face to inner running face (road wheels)
    double pitch;            // the shoe pitch the per-length data was quoted over
    double mass;             // the whole belt: rho times the taut length
    int    nwheel;           // non-end rollers: contact only, never the path
    int    wheel[ MODEL_MAX_ROLLERS ];
    double wheelR[ MODEL_MAX_ROLLERS ];
    // Scratch between expansion and layout: the body whose joint each shape
    // slot is (-1 for a node deflection), and the sprocket body.
    int    slotBody[ BELT_MAX_SHAPE ];
    int    sprBody;
} ModelBelt;

// Terrain: a solid whose surface the contact law sees only through its SIGNED
// DISTANCE d(p) (> 0 in the air) and the gradient of that, the unit outward
// normal. Every kind runs through one evaluator, src/contact/terrain.h, which
// is what makes new terrain a new evaluator rather than a new force law -- see
// the note there on why an exact distance is conservative where an
// approximate one is not.
typedef enum {
    TERRAIN_NONE = 0,
    TERRAIN_PLANE,           // d = n.p - d
    TERRAIN_PROFILE,         // a 2D section in world x-z, extruded along world y
    TERRAIN_HEIGHTFIELD,     // z = h(x, y) through a grid of posts. NOT a signed
                             // distance: src/contact/heightfield.h evaluates it,
                             // and terrainSdf has nothing to say about it
} ModelTerrainKind;

// A PROFILE is authored as a vertex list in world (x, z), walked from x = -inf
// to x = +inf with the solid on the RIGHT (below, on a level stretch). Each
// vertex after the first is reached by a straight segment or a circular arc,
// and both ends continue as semi-infinite rays. It is extruded along world y
// without limit, which is what a test course of half-rounds, steps and ditches
// is: obstacles that span the vehicle's width.
//
// What the evaluator walks is not that list but the PRIMITIVES built from it
// by modelTerrainBuild: rays, segments and arcs, with every line-line corner
// rounded by the block's 'fillet' radius. The authored list is kept as well so
// a rotated copy (src/sim/main.c tilts the terrain for its slope run) can be
// rebuilt rather than having its derived data rotated piece by piece.
#define MODEL_MAX_PROFILE 24     // authored vertices
#define MODEL_MAX_SOILS   8      // materials that yield
#define MODEL_MAX_PRIM    64     // 2 rays + segments/arcs + one fillet per corner

typedef enum { PRIM_RAY = 0, PRIM_LINE, PRIM_ARC } ModelPrimKind;

typedef struct {
    ModelPrimKind kind;
    int    rayEnd;           // ray: 0 = the start ray (it ENDS at a), 1 = the end ray (it starts at a)
    double a[2], b[2];       // start and end, (x, z); a ray's b is unused
    double t[2];             // line/ray: unit tangent in the walking direction
    double nrm[2];           // line/ray: unit outward normal, (-t.z, t.x)
    double len;              // line: length; ray: unused (unbounded)
    double c[2], r;          // arc: centre and radius > 0
    int    convex;           // arc: 1 = solid inside the circle (a bump, a lip)
    double dth;              // arc: signed sweep from a to b, |dth| <= pi
    // Outward normals at the two ends. At a junction the vertex pseudo-normal
    // is nEnd of one primitive plus nStart of the next, which is what signs a
    // point whose closest boundary point is that vertex.
    double nStart[2], nEnd[2];
} ModelTerrainPrim;

typedef struct {
    ModelTerrainKind kind;
    // plane
    double n[3];             // unit normal, normalized at load
    double d;                // plane offset: n . x = d
    // profile, as authored
    int    nsrc;
    double sx[ MODEL_MAX_PROFILE ], sz[ MODEL_MAX_PROFILE ];
    double sr[ MODEL_MAX_PROFILE ];   // reaching vertex i: 0 = segment, else arc radius
                                      // (> 0 bulges into the air, < 0 into the solid)
    double e0[2], e1[2];     // directions of the two end rays, away from the profile
    double fillet;           // radius rounding every line-line corner; 0 = sharp
    // profile, as built
    int    nprim;
    ModelTerrainPrim prim[ MODEL_MAX_PRIM ];
    // heightfield: where the posts are, not the posts. A Model is copied by
    // value and lives on stacks; a map does neither.
    char   hfPath[ 260 ];    // the ground file's directory already prefixed
    double hfX0, hfY0, hfDx, hfZ;
} ModelTerrain;

// The 'ground' block: at most one per model, and top-level rather than inside a
// 'track' -- there is one ground and (typically) two bands, and the moment
// terrain stops being a constant a per-band copy is simply wrong.
//
// kn and mu only, mirroring the track block's contact material. The damping
// fraction lives in the runtime params struct instead, for the same reason the
// track's does: it is RAMPED while the model settles, so it is a property of
// the run and not of the terrain.
typedef struct {
    int    mat;              // the material index this describes
    double n;                // Bekker's exponent
    double kc, kphi;         // SI: N/m^(n+1), N/m^(n+2)
    double ku;               // unloading stiffness, N/m^3
    double c, phi, K;        // shear: cohesion, Pa; friction angle, rad; displacement scale, m (0: none given)
} ModelSoil;

typedef struct {
    int has;
    ModelTerrain terrain;
    double kn;               // per contact point
    double mu;
    int nsoil;
    ModelSoil soil[ MODEL_MAX_SOILS ];
    // filled during expansion: total ground contact WEIGHT in the model, in
    // corner-equivalents -- four per pad however finely it is sampled (see
    // gndPadSample). The ground engine derives its damping against
    // M_total/npoint -- the mean static load share -- and NOT against a single
    // shoe's mass; see the sizing note in groundContactDefaults.
    int npoint;
    // filled during expansion: actual sample points, for cost reporting.
    int nsample;
} ModelGround;

typedef struct {
    int nbod;
    int nq;                // total position coordinates (7 per floating body, 1 otherwise)
    int nv;                // total velocity coordinates (6 per floating body, 1 otherwise)
    int qidx[ MODEL_MAX_BODIES ]; // body i's first slot in q
    int vidx[ MODEL_MAX_BODIES ]; // body i's first slot in qd / tau / out_qdd
    double gravity[3];     // physical gravity
    ModelBody body[ MODEL_MAX_BODIES ];
    int nloop;
    int nc;                // total loop constraints, sum of modelLoopNc
    int cidx[ MODEL_MAX_LOOPS ];  // loop l's first constraint row in K / lambda
    double stab;           // Baumgarte time constant Tstab (s); alpha = beta = 1/stab
    ModelLoop loop[ MODEL_MAX_LOOPS ];
    int npoi;
    ModelPoi poi[ MODEL_MAX_POI ];
    int nelem;
    ModelElem elem[ MODEL_MAX_ELEM ];
    int nact;               // total act[] slots, sum of elem[].hasInput
    int obsLen;              // fwd_dyn_observe_len = 6*npoi + 2*nelem
    int ntrack;
    ModelTrack track[ MODEL_MAX_TRACKS ];
    // ALE belts. Their node coordinates come after every body's: q slots
    // nqTree .. nq-1 and v slots nvTree .. nv-1 are belt nodes, each one a
    // plain coordinate with qd = dq/dt. Without belts nqTree == nq.
    int nbelt;
    ModelBelt belt[ BELT_MAX_BELTS ];
    int nqTree, nvTree;
    ModelGround ground;
    double q0[ MODEL_MAX_Q ]; // design-pose coordinates: 0 / quaternion-identity
                              // for hand-written bodies, the curved band pose for
                              // generated shoes. Consumers seed initial q from this.
} Model;

static int modelBodyNq( const ModelBody *b ) { return b->jtype == JOINT_FLOATING ? 7 : 1; }
static int modelBodyNv( const ModelBody *b ) { return b->jtype == JOINT_FLOATING ? 6 : 1; }

// Constraints imposed by a loop joint (6 minus its motion freedoms).
static int modelLoopNc( const ModelLoop *l ) {
    switch ( l->jtype ) {
        case JOINT_REVOLUTE:
        case JOINT_PRISMATIC:   return 5;
        case JOINT_CYLINDRICAL: return 4;
        case JOINT_SPHERICAL:   return 3;
        case JOINT_POINTONLINE: return 2;
        case JOINT_DISTANCE:    return 1;
        default:                return 0; // unreachable; floating rejected at parse
    }
}

// Index of a poi by name, or -1 if not found.
static int modelFindPoi( const Model *m, const char *name ) {
    for ( int i = 0 ; i < m->npoi ; i++ )
        if ( !strcmp( m->poi[ i ].name, name ) ) return i;
    return -1;
}

// ---------------------------------------------------------------------------
// Track band geometry: the taut belt around the CONVEX HULL of every roller
// circle -- straight runs tangent to consecutive circles, joined by wrap arcs,
// with shoes laid evenly by arc length. Everything is 2D in the band plane,
// coordinates (x,z) in the root frame. See the note on trkBuildBelt for why
// this is the hull and not just the two end pulleys.
// ---------------------------------------------------------------------------
typedef struct { double x, z; } TrkV2;
typedef struct {
    int arc;                     // 1 = circular arc, 0 = straight run
    TrkV2 p0, dir;               // straight: p(t) = p0 + t*dir (dir unit)
    TrkV2 c; double r, a0, dw;   // arc: center, radius, start angle, signed sweep
    double len;                  // segment arc length
} TrkSeg;

// Build the taut belt around the CONVEX HULL of every roller circle (band on
// the OUTSIDE of all of them); fill seg[] with alternating tangent runs and
// wrap arcs in counter-clockwise circulation order, and return the perimeter.
//
// WHY THE HULL AND NOT JUST THE TWO END PULLEYS, which is what this used to do.
// A two-pulley path is the taut band around the sprocket and idler alone, so
// every other roller pokes through it -- on m113 the five road wheels per side
// hung 0.25 m below the lower run and the perimeter came out 9.474 m against
// the declared 63 x 0.154 = 9.702, i.e. 2.4% short by almost exactly the
// road-wheel wrap that was left out. The band was therefore too SHORT to reach
// its own road wheels, and rigid links cannot stretch, so the shortfall had to
// appear as interpenetration somewhere.
//
// Pin-against-circle contact hid that: the deficit spread over ~40 pins that
// could each slide around a circle, and settled to a few centimetres. Contact
// against the shoe's flat running face cannot hide it -- the overlap
// concentrates on the one or two shoes actually under each wheel, at 2e5 x 0.25
// = 5e4 N on an 18 kg shoe -- and the band was destroyed during settling. Which
// is how the idealization finally had to be paid for.
//
// The algorithm is a gift wrap over circles. From a circle known to be on the
// hull, repeatedly take the outer tangent that turns the least counter-
// clockwise; circles inside the hull are never selected and drop out on their
// own. For an outer tangent from circle i to circle j the outward normal sits
// at angle base - acos( (r_i - r_j) / D ), which reduces to the old two-pulley
// construction exactly when n = 2.
//
// Ties matter here and are not hypothetical: m113's five road wheels are
// collinear with equal radii, so they share one lower tangent line and every
// turn between them is zero. Ties break toward the FARTHEST circle, the same
// rule Jarvis march uses for collinear points, or the walk would stall on the
// nearest one.
static double trkWrap2pi( double a ) {
    while ( a < 0 )        a += 2.0 * M_PI;
    while ( a >= 2.0*M_PI ) a -= 2.0 * M_PI;
    return a;
}

static void trkWalkHull( const TrkV2 *cen, const double *rad, int n,
                         int startIdx, double startAng,
                         TrkSeg *seg, int maxSeg, int *nsegOut, double *perim ) {
    int    cur   = startIdx;
    double ang   = startAng;
    double total = 0;
    int    nseg  = 0, guard = 0;

    for ( ;; ) {
        int    best = -1;
        double bestTurn = 0, bestLen = 0, bestAng = 0;

        for ( int j = 0 ; j < n ; j++ ) {
            if ( j == cur ) continue;
            double dx = cen[j].x - cen[cur].x, dz = cen[j].z - cen[cur].z;
            double D  = sqrt( dx*dx + dz*dz );
            double dr = rad[cur] - rad[j];
            if ( D <= 1e-12 || D <= fabs( dr ) ) continue;   // concentric or nested
            double phi  = atan2( dz, dx ) - acos( dr / D );
            double turn = trkWrap2pi( phi - ang );
            double len  = sqrt( D*D - dr*dr );
            // Farthest wins a tie, or collinear equal-radius circles stall.
            if ( best < 0 || turn < bestTurn - 1e-12
                          || ( turn < bestTurn + 1e-12 && len > bestLen ) ) {
                best = j; bestTurn = turn; bestLen = len; bestAng = phi;
            }
        }
        if ( best < 0 ) break;                                // single circle
        if ( nseg + 2 > maxSeg ) break;

        seg[ nseg ].arc = 1;
        seg[ nseg ].c   = cen[ cur ];
        seg[ nseg ].r   = rad[ cur ];
        seg[ nseg ].a0  = ang;
        seg[ nseg ].dw  = bestTurn;
        seg[ nseg ].len = rad[ cur ] * bestTurn;
        total += seg[ nseg ].len;
        nseg++;

        // Travel is the outward normal turned +90 degrees, which is what makes
        // the circulation counter-clockwise.
        double m[2] = { cos( bestAng ), sin( bestAng ) };
        seg[ nseg ].arc   = 0;
        seg[ nseg ].p0.x  = cen[ cur ].x + rad[ cur ] * m[0];
        seg[ nseg ].p0.z  = cen[ cur ].z + rad[ cur ] * m[1];
        seg[ nseg ].dir.x = -m[1];
        seg[ nseg ].dir.z =  m[0];
        seg[ nseg ].len   = bestLen;
        total += bestLen;
        nseg++;

        ang = bestAng;
        cur = best;
        // Back at the start circle means the loop is closed: a convex hull
        // visits each circle at most once. Do NOT gate this on how far the
        // normal has swept -- two equal circles sweep exactly pi by the time
        // they close, and a "swept > M_PI" test sends the walk round a second
        // time. track_demo did exactly that: 11.14 m for a 5.57 m belt.
        if ( cur == startIdx ) break;
        if ( ++guard > 4 * n + 8 ) break;                     // never spin
    }

    if ( nseg + 1 <= maxSeg ) {
        double closeTurn = trkWrap2pi( startAng - ang );
        seg[ nseg ].arc = 1;
        seg[ nseg ].c   = cen[ cur ];
        seg[ nseg ].r   = rad[ cur ];
        seg[ nseg ].a0  = ang;
        seg[ nseg ].dw  = closeTurn;
        seg[ nseg ].len = rad[ cur ] * closeTurn;
        total += seg[ nseg ].len;
        nseg++;
    }

    *nsegOut = nseg;
    *perim   = total;
}

static double trkBuildBelt( const TrkV2 *cen, const double *rad, int n,
                            TrkSeg *seg, int maxSeg, int *nsegOut ) {
    *nsegOut = 0;
    if ( n < 1 ) return 0;

    // A circle achieving the minimum of (z - r) touches the lowest supporting
    // line, so it is on the hull and its bottom point is a hull point with
    // outward normal pointing straight down.
    int lowest = 0;
    for ( int i = 1 ; i < n ; i++ )
        if ( cen[i].z - rad[i] < cen[lowest].z - rad[lowest] ) lowest = i;

    double perim = 0;
    trkWalkHull( cen, rad, n, lowest, -M_PI/2.0, seg, maxSeg, nsegOut, &perim );
    return perim;
}

// Point at arc length s along the closed path; also its tangent angle.
static TrkV2 trkPoint( const TrkSeg *seg, int nseg, double s, double *phi ) {
    for ( int k = 0 ; k < nseg ; k++ ) {
        if ( s < seg[k].len || k == nseg - 1 ) {
            TrkV2 p;
            if ( !seg[k].arc ) {
                p.x = seg[k].p0.x + s*seg[k].dir.x;
                p.z = seg[k].p0.z + s*seg[k].dir.z;
                *phi = atan2( seg[k].dir.z, seg[k].dir.x );
            } else {
                double sgn = seg[k].dw >= 0 ? 1.0 : -1.0;
                double a = seg[k].a0 + ( seg[k].r > 1e-12 ? sgn*( s / seg[k].r ) : 0 );
                p.x = seg[k].c.x + seg[k].r*cos( a );
                p.z = seg[k].c.z + seg[k].r*sin( a );
                *phi = atan2( sgn*cos( a ), -sgn*sin( a ) );
            }
            return p;
        }
        s -= seg[k].len;
    }
    TrkV2 z; z.x = 0; z.z = 0; *phi = 0; return z;            // nseg == 0
}
// Design-pose position of body b in body 'root's frame. Valid because every
// joint between them is at q=0 (identity rotation) in the design pose, so the
// position is just the sum of tree translations. Returns 0 on success, nonzero
// if root is not an ancestor or a floating body sits in between.
static int trkBodyPosInRoot( const Model *m, int b, int root, double out[3] ) {
    out[0] = out[1] = out[2] = 0;
    int guard = 0;
    while ( b != root ) {
        if ( b < 0 ) return -1;                        // hit base without root
        const ModelBody *bb = &m->body[ b ];
        if ( bb->jtype == JOINT_FLOATING ) return -2;  // breaks the q=0 sum
        out[0] += bb->tree[0]; out[1] += bb->tree[1]; out[2] += bb->tree[2];
        b = bb->parent;
        if ( ++guard > MODEL_MAX_BODIES ) return -1;
    }
    return 0;
}

// ---------------------------------------------------------------------------
// Profile terrain: authored vertex list -> primitives.
// ---------------------------------------------------------------------------
static void tprimLineEnds( ModelTerrainPrim *p ) {
    for ( int k = 0 ; k < 2 ; k++ ) { p->nStart[k] = p->nrm[k]; p->nEnd[k] = p->nrm[k]; }
}

static void tprimSetLine( ModelTerrainPrim *p, const double a[2], const double b[2] ) {
    memset( p, 0, sizeof *p );
    p->kind = PRIM_LINE;
    double dx = b[0] - a[0], dz = b[1] - a[1], L = sqrt( dx*dx + dz*dz );
    p->a[0] = a[0]; p->a[1] = a[1]; p->b[0] = b[0]; p->b[1] = b[1];
    p->len  = L;
    p->t[0] = dx / L; p->t[1] = dz / L;
    p->nrm[0] = -p->t[1]; p->nrm[1] = p->t[0];
    tprimLineEnds( p );
}

// A ray through o. 'away' points from o out to infinity; the walking tangent
// is -away for the start ray and +away for the end ray.
static void tprimSetRay( ModelTerrainPrim *p, const double o[2], const double away[2], int rayEnd ) {
    memset( p, 0, sizeof *p );
    p->kind = PRIM_RAY;
    p->rayEnd = rayEnd;
    double L = sqrt( away[0]*away[0] + away[1]*away[1] );
    double s = rayEnd ? 1.0 : -1.0;
    p->a[0] = o[0]; p->a[1] = o[1];
    p->t[0] = s * away[0] / L; p->t[1] = s * away[1] / L;
    p->nrm[0] = -p->t[1]; p->nrm[1] = p->t[0];
    tprimLineEnds( p );
}

static void tprimArcEnds( ModelTerrainPrim *p ) {
    double sg = p->convex ? 1.0 : -1.0;
    for ( int k = 0 ; k < 2 ; k++ ) {
        p->nStart[k] = sg * ( p->a[k] - p->c[k] ) / p->r;
        p->nEnd[k]   = sg * ( p->b[k] - p->c[k] ) / p->r;
    }
}

// The walking tangent at a primitive's start or end. Lines and rays have one;
// an arc's is its outward normal turned back a quarter (n = rot90(t), so
// t = -rot90(n)).
static void tprimTangent( const ModelTerrainPrim *p, int atEnd, double t[2] ) {
    if ( p->kind != PRIM_ARC ) { t[0] = p->t[0]; t[1] = p->t[1]; return; }
    const double *n = atEnd ? p->nEnd : p->nStart;
    t[0] = n[1]; t[1] = -n[0];
}

// Builds tn->prim from the authored list. Returns 0 on success.
//
// THE FILLET. A sharp CONVEX corner -- a step's lip, where the solid's interior
// angle is under 180 degrees -- puts the medial axis of the solid right at the
// surface: a point pushed into it is equidistant from the two faces along the
// bisector, and the contact normal swings through the corner angle as it
// crosses. The law stays conservative (the distance is still a potential; it
// only loses its derivative there), but the force direction jumps. Rounding
// the corner with radius r moves that ridge to depth r, so any penetration
// shallower than r sees a smooth normal. Real step edges are never sharp
// either. A concave corner (a step's base) has no such ridge on the solid
// side, but it is rounded too, so one radius describes the course.
//
// Only line-line corners are rounded: an arc already says what its ends do.
static int modelTerrainBuild( ModelTerrain *tn, char *err, size_t errSize ) {
    tn->nprim = 0;
    if ( tn->kind != TERRAIN_PROFILE ) return 0;
    if ( tn->nsrc < 1 ) {
        snprintf( err, errSize, "ground profile: needs at least one 'pt'" );
        return 1;
    }
    if ( tn->sr[0] != 0 ) {
        snprintf( err, errSize, "ground profile: the first vertex must be a 'pt' (an 'arc' needs a vertex to start from)" );
        return 1;
    }

    // Raw list: start ray, one segment or arc per later vertex, end ray.
    static ModelTerrainPrim raw[ MODEL_MAX_PROFILE + 2 ];
    int nraw = 0;
    double v0[2] = { tn->sx[0], tn->sz[0] };
    tprimSetRay( &raw[ nraw++ ], v0, tn->e0, 0 );
    for ( int i = 1 ; i < tn->nsrc ; i++ ) {
        double a[2] = { tn->sx[i-1], tn->sz[i-1] }, b[2] = { tn->sx[i], tn->sz[i] };
        double dx = b[0] - a[0], dz = b[1] - a[1], L = sqrt( dx*dx + dz*dz );
        if ( L < 1e-9 ) {
            snprintf( err, errSize, "ground profile: vertices %d and %d coincide", i - 1, i );
            return 1;
        }
        if ( tn->sr[i] == 0 ) { tprimSetLine( &raw[ nraw++ ], a, b ); continue; }

        // Arc of radius |r| from a to b. r > 0 bulges into the AIR, so the
        // centre is on the solid side of the chord and the walk is clockwise.
        double R = fabs( tn->sr[i] ), half = 0.5 * L;
        if ( R < half * ( 1.0 - 1e-12 ) ) {
            snprintf( err, errSize, "ground profile: arc to vertex %d has radius %g, under half its "
                                    "%g chord", i, R, L );
            return 1;
        }
        double h  = R > half ? sqrt( R*R - half*half ) : 0.0;
        double tc[2] = { dx / L, dz / L }, nc[2] = { -tc[1], tc[0] };
        ModelTerrainPrim *p = &raw[ nraw++ ];
        memset( p, 0, sizeof *p );
        p->kind = PRIM_ARC;
        p->a[0] = a[0]; p->a[1] = a[1]; p->b[0] = b[0]; p->b[1] = b[1];
        p->r = R;
        p->convex = tn->sr[i] > 0;
        double sg = p->convex ? -1.0 : 1.0;
        for ( int k = 0 ; k < 2 ; k++ ) p->c[k] = 0.5 * ( a[k] + b[k] ) + sg * h * nc[k];
        double hs = half / R > 1.0 ? 1.0 : half / R;
        p->dth = sg * 2.0 * asin( hs );
        tprimArcEnds( p );
    }
    double vl[2] = { tn->sx[ tn->nsrc - 1 ], tn->sz[ tn->nsrc - 1 ] };
    tprimSetRay( &raw[ nraw++ ], vl, tn->e1, 1 );
    // Lengths as authored: the half-length rule below is about the segment the
    // author wrote, not what an earlier fillet has already left of it.
    static double rawLen[ MODEL_MAX_PROFILE + 2 ];
    for ( int i = 0 ; i < nraw ; i++ ) rawLen[i] = raw[i].len;

    // Fillet pass. Each line can give up at most half its length to the
    // corner at either end, so two fillets can never overlap on it; rays give
    // up as much as they are asked.
    int n = 0;
    for ( int i = 0 ; i < nraw ; i++ ) {
        if ( n >= MODEL_MAX_PRIM ) goto tooMany;
        tn->prim[ n++ ] = raw[ i ];
        if ( i + 1 >= nraw ) break;
        ModelTerrainPrim *A = &tn->prim[ n - 1 ];
        const ModelTerrainPrim *B = &raw[ i + 1 ];
        double t1[2], t2[2];
        tprimTangent( A, 1, t1 );
        tprimTangent( B, 0, t2 );
        double cr = t1[0]*t2[1] - t1[1]*t2[0], dt = t1[0]*t2[0] + t1[1]*t2[1];
        double phi = atan2( cr, dt );
        if ( fabs( phi ) > 3.14159265358979323846 - 1e-6 ) {
            snprintf( err, errSize, "ground profile: the walk doubles back on itself at vertex %d", i );
            return 1;
        }
        if ( tn->fillet <= 0 || A->kind == PRIM_ARC || B->kind == PRIM_ARC || fabs( phi ) < 1e-9 )
            continue;

        double T = tn->fillet * tan( 0.5 * fabs( phi ) );
        if ( ( A->kind == PRIM_LINE && T > 0.5 * rawLen[ i ]     * ( 1.0 + 1e-12 ) )
          || ( B->kind == PRIM_LINE && T > 0.5 * rawLen[ i + 1 ] * ( 1.0 + 1e-12 ) ) ) {
            snprintf( err, errSize, "ground profile: fillet %g needs %g m either side of the corner "
                                    "at vertex %d, more than half an adjacent segment", tn->fillet, T, i );
            return 1;
        }
        double V[2]  = { A->kind == PRIM_RAY ? A->a[0] : A->b[0], A->kind == PRIM_RAY ? A->a[1] : A->b[1] };
        double P1[2] = { V[0] - T * t1[0], V[1] - T * t1[1] };
        double P2[2] = { V[0] + T * t2[0], V[1] + T * t2[1] };

        // Shorten A to end at P1 and B to start at P2.
        double back[2] = { -t1[0], -t1[1] };
        if ( A->kind == PRIM_LINE ) { double a0[2] = { A->a[0], A->a[1] }; tprimSetLine( A, a0, P1 ); }
        else                        tprimSetRay( A, P1, back, 0 );
        // Copies first: tprimSetLine clears its target before reading the ends.
        if ( B->kind == PRIM_LINE ) { double b0[2] = { B->b[0], B->b[1] }; tprimSetLine( &raw[ i + 1 ], P2, b0 ); }
        else                        tprimSetRay( &raw[ i + 1 ], P2, t2, 1 );

        // A left turn (phi > 0) is a CONCAVE corner of the solid -- the base
        // of a step -- with the fillet's centre in the air; a right turn is a
        // lip, centred in the solid. The sweep is the turn itself.
        if ( n >= MODEL_MAX_PRIM ) goto tooMany;
        ModelTerrainPrim *f = &tn->prim[ n++ ];
        memset( f, 0, sizeof *f );
        f->kind = PRIM_ARC;
        f->r = tn->fillet;
        f->convex = phi < 0;
        f->dth = phi;
        double sg = f->convex ? -1.0 : 1.0;
        f->a[0] = P1[0]; f->a[1] = P1[1]; f->b[0] = P2[0]; f->b[1] = P2[1];
        f->c[0] = P1[0] + sg * f->r * ( -t1[1] );
        f->c[1] = P1[1] + sg * f->r * (  t1[0] );
        tprimArcEnds( f );
    }
    tn->nprim = n;
    return 0;

tooMany:
    snprintf( err, errSize, "ground profile: more than %d primitives after filleting", MODEL_MAX_PRIM );
    return 1;
}

// One key of a 'ground' block. Shared between modelLoad and modelLoadGround
// so the two spellings of a ground cannot drift apart. Returns 0 if handled,
// 1 on an error (err written), -1 if the key is not a ground key.
static int modelGroundKey( ModelGround *g, const char *key, const char *rest,
                           const char *path, int lineNo, char *err, size_t errSize ) {
    ModelTerrain *tn = &g->terrain;
    if ( !strcmp( key, "plane" ) ) {
        double n[3], d;
        if ( sscanf( rest, "%lf %lf %lf %lf", &n[0], &n[1], &n[2], &d ) != 4 ) goto badArgs;
        double len = sqrt( n[0]*n[0] + n[1]*n[1] + n[2]*n[2] );
        if ( len < 1e-12 ) {
            snprintf( err, errSize, "%s:%d: ground plane normal is zero", path, lineNo );
            return 1;
        }
        if ( tn->kind != TERRAIN_NONE ) goto twoTerrains;
        for ( int k = 0 ; k < 3 ; k++ ) tn->n[k] = n[k] / len;
        tn->d = d / len;
        tn->kind = TERRAIN_PLANE;
        return 0;
    }
    if ( !strcmp( key, "profile" ) ) {
        if ( tn->kind != TERRAIN_NONE ) goto twoTerrains;
        tn->kind = TERRAIN_PROFILE;
        tn->nsrc = 0;
        tn->e0[0] = -1; tn->e0[1] = 0;            // level run-in and run-out
        tn->e1[0] =  1; tn->e1[1] = 0;
        return 0;
    }
    if ( !strcmp( key, "heightfield" ) ) {
        char file[ 200 ];
        double x0, y0, dx, z0 = 0;
        if ( sscanf( rest, "%199s %lf %lf %lf %lf", file, &x0, &y0, &dx, &z0 ) < 4 || !( dx > 0 ) ) goto badArgs;
        if ( tn->kind != TERRAIN_NONE ) goto twoTerrains;
        // Relative to the file that names it, unless it is rooted.
        int dir = 0;
        if ( file[0] != '/' && file[0] != '\\' && !( file[0] && file[1] == ':' ) )
            for ( int k = 0 ; path[k] ; k++ ) if ( path[k] == '/' || path[k] == '\\' ) dir = k + 1;
        if ( dir + strlen( file ) >= sizeof tn->hfPath ) {
            snprintf( err, errSize, "%s:%d: the path to heightfield '%s' is too long", path, lineNo, file );
            return 1;
        }
        memcpy( tn->hfPath, path, dir );
        memcpy( tn->hfPath + dir, file, strlen( file ) + 1 );
        tn->hfX0 = x0; tn->hfY0 = y0; tn->hfDx = dx; tn->hfZ = z0;
        tn->kind = TERRAIN_HEIGHTFIELD;
        return 0;
    }
    if ( !strcmp( key, "pt" ) || !strcmp( key, "arc" ) ) {
        if ( tn->kind != TERRAIN_PROFILE ) {
            snprintf( err, errSize, "%s:%d: '%s' belongs to a 'profile'", path, lineNo, key );
            return 1;
        }
        if ( tn->nsrc >= MODEL_MAX_PROFILE ) {
            snprintf( err, errSize, "%s:%d: too many profile vertices (max %d)", path, lineNo, MODEL_MAX_PROFILE );
            return 1;
        }
        double x, z, r = 0;
        if ( key[0] == 'p' ) { if ( sscanf( rest, "%lf %lf", &x, &z ) != 2 ) goto badArgs; }
        else {
            if ( sscanf( rest, "%lf %lf %lf", &x, &z, &r ) != 3 || r == 0 ) goto badArgs;
            if ( tn->nsrc == 0 ) {
                snprintf( err, errSize, "%s:%d: an 'arc' needs a 'pt' before it to start from", path, lineNo );
                return 1;
            }
        }
        tn->sx[ tn->nsrc ] = x; tn->sz[ tn->nsrc ] = z; tn->sr[ tn->nsrc ] = r;
        tn->nsrc++;
        return 0;
    }
    if ( !strcmp( key, "fillet" ) ) {
        if ( sscanf( rest, "%lf", &tn->fillet ) != 1 || tn->fillet < 0 ) goto badArgs;
        return 0;
    }
    if ( !strcmp( key, "kn" ) ) { if ( sscanf( rest, "%lf", &g->kn ) != 1 ) goto badArgs; return 0; }
    if ( !strcmp( key, "mu" ) ) { if ( sscanf( rest, "%lf", &g->mu ) != 1 ) goto badArgs; return 0; }
    if ( !strcmp( key, "soil" ) ) {
        ModelSoil s = { -1, 0, 0, 0, 4e7, 0, 0, 0 };
        int used, have = 0;
        if ( sscanf( rest, "%d%n", &s.mat, &used ) != 1 || s.mat < 0 || s.mat > 255 ) goto badArgs;
        for ( rest += used ; ; rest += used ) {
            char name[ 16 ];
            double v;
            int got = sscanf( rest, " %15s %lf%n", name, &v, &used );
            if ( got == EOF || got == 0 ) break;
            if ( got != 2 || !isfinite( v ) ) goto badArgs;
            if      ( !strcmp( name, "n" ) )    { s.n = v;          have |= 1; }
            else if ( !strcmp( name, "kc" ) )   { s.kc = 1e3 * v;   have |= 2; }
            else if ( !strcmp( name, "kphi" ) ) { s.kphi = 1e3 * v; have |= 4; }
            else if ( !strcmp( name, "ku" ) )   { s.ku = 1e3 * v; }
            else if ( !strcmp( name, "c" ) )    { s.c = 1e3 * v;    have |= 8; }
            else if ( !strcmp( name, "phi" ) )  { s.phi = v * 3.14159265358979323846 / 180.0; have |= 16; }
            else if ( !strcmp( name, "K" ) )    { s.K = v;          have |= 32; }
            else goto badArgs;
        }
        if ( have > 7 && ( have != 63 || s.c < 0 || s.phi < 0 || s.phi > 1.2 || !( s.K > 0 ) || !( s.c + s.phi > 0 ) ) ) goto badArgs;
        if ( ( have & 7 ) != 7 || !( s.n > 0 ) || s.n > 3 || !( s.ku > 0 ) ) goto badArgs;
        for ( int k = 0 ; k < g->nsoil ; k++ ) if ( g->soil[k].mat == s.mat ) {
            snprintf( err, errSize, "%s:%d: material %d already has a soil", path, lineNo, s.mat );
            return 1;
        }
        if ( g->nsoil >= MODEL_MAX_SOILS ) {
            snprintf( err, errSize, "%s:%d: too many soils (max %d)", path, lineNo, MODEL_MAX_SOILS );
            return 1;
        }
        g->soil[ g->nsoil++ ] = s;
        return 0;
    }
    return -1;

badArgs:
    snprintf( err, errSize, "%s:%d: bad arguments for '%s'", path, lineNo, key );
    return 1;
twoTerrains:
    snprintf( err, errSize, "%s:%d: the ground block already has a terrain; give one of "
                            "'plane', 'profile' and 'heightfield'", path, lineNo );
    return 1;
}

// Loads a file holding nothing but a 'ground' block, in the same grammar as
// the block inside a .mech. This is how a vehicle is put on a test course
// without copying the vehicle: src/sim/main.c's --ground replaces the model's
// own ground with one of these. kn and mu are left at 0 and -1 when the file
// does not give them, so the caller can keep the vehicle's own: a course is
// geometry, and the pad stiffness is usually a property of the vehicle.
// Returns 0 on success.
static int modelLoadGround( const char *path, ModelGround *g, char *err, size_t errSize ) {
    FILE *f = fopen( path, "r" );
    if ( !f ) {
        snprintf( err, errSize, "%s: cannot open file", path );
        return 1;
    }
    memset( g, 0, sizeof *g );
    char line[ 512 ];
    int lineNo = 0, opened = 0;
    while ( fgets( line, sizeof line, f ) ) {
        lineNo++;
        char *hash = strchr( line, '#' );
        if ( hash ) *hash = 0;
        char key[ 64 ];
        int pos = 0;
        if ( sscanf( line, " %63s%n", key, &pos ) != 1 ) continue;
        if ( !opened ) {
            if ( strcmp( key, "ground" ) ) {
                snprintf( err, errSize, "%s:%d: a ground file starts with 'ground', not '%s'", path, lineNo, key );
                fclose( f );
                return 1;
            }
            opened = 1;
            g->has = 1;
            g->mu  = -1;
            continue;
        }
        int r = modelGroundKey( g, key, line + pos, path, lineNo, err, errSize );
        if ( r < 0 ) snprintf( err, errSize, "%s:%d: unknown keyword '%s' in ground block", path, lineNo, key );
        if ( r ) { fclose( f ); return 1; }
    }
    fclose( f );
    if ( !opened ) {
        snprintf( err, errSize, "%s: no 'ground' block", path );
        return 1;
    }
    if ( modelTerrainBuild( &g->terrain, err, errSize ) ) return 1;
    return 0;
}

// Puts a model on a loaded ground: its terrain and soils, and its kn and mu
// where the file gave them. 'path' is the ground's, for the message. Returns 0
// on success.
static int modelUseGround( Model *m, const ModelGround *g, const char *path, char *err, size_t errSize ) {
    m->ground.has     = 1;
    m->ground.terrain = g->terrain;
    m->ground.nsoil   = g->nsoil;
    memcpy( m->ground.soil, g->soil, sizeof g->soil );
    if ( g->kn > 0 ) m->ground.kn = g->kn;
    if ( g->mu >= 0 ) m->ground.mu = g->mu;
    else if ( m->ground.mu <= 0 ) m->ground.mu = 0.8;
    if ( m->ground.kn > 0 ) return 0;
    snprintf( err, errSize, "%s gives no 'kn' and the model has no ground of its own to keep it from", path );
    return 1;
}

// Loads a mechanism file. Returns 0 on success; on failure returns nonzero
// and writes a message (with file/line context) into err.
// Turns a 'track ... ale' block into an ALE belt (belt_desc.h). Everything
// here is at the design pose, where every tree joint is at q = 0; the
// indices into q/qd are filled after coordinate layout (see modelLoad), and
// the branch choices and design length by beltFinish() in the C++ consumers.
static int modelAleBelt( Model *m, const ModelTrack *tr, ModelBelt *mb, const char *path, char *err, size_t errSize ) {
    memset( mb, 0, sizeof *mb );
    BeltDesc *d = &mb->d;
    snprintf( d->name, sizeof d->name, "%s", tr->name );

    if ( tr->root < 0 || tr->root >= m->nbod || m->body[ tr->root ].jtype != JOINT_FLOATING
      || m->body[ tr->root ].parent != -1 ) {
        snprintf( err, errSize, "%s: track '%s': an ale belt's root must be a floating body on the base", path, tr->name );
        return 1;
    }
    if ( tr->mass <= 0 || tr->pitch <= 0 ) {
        snprintf( err, errSize, "%s: track '%s': an ale belt needs positive 'mass' and 'pitch' (its mass per length)", path, tr->name );
        return 1;
    }
    d->root = tr->root;
    d->rho  = tr->mass / tr->pitch;
    d->jrho = tr->inertia[ 1 ] / tr->pitch;
    d->EI   = tr->bend;
    for ( int k = 0 ; k < 3 ; k++ ) d->g[ k ] = m->gravity[ k ];

    // Rollers: two path-defining ends, one of them the drive; the rest are
    // road wheels, which only ever touch the belt through contact.
    int endR[ 2 ], nend = 0, drive = -1;
    TrkV2 cen[ MODEL_MAX_ROLLERS ];
    double rad[ MODEL_MAX_ROLLERS ], ys[ MODEL_MAX_ROLLERS ];
    for ( int r = 0 ; r < tr->nroller ; r++ ) {
        const ModelTrackRoller *rr = &tr->roller[ r ];
        double pp[ 3 ];
        if ( rr->body < 0 || rr->body >= m->nbod || rr->radius <= 0 ) {
            snprintf( err, errSize, "%s: track '%s': roller %d needs a declared body and a positive radius", path, tr->name, r );
            return 1;
        }
        if ( trkBodyPosInRoot( m, rr->body, tr->root, pp ) ) {
            snprintf( err, errSize, "%s: track '%s': roller body %d is not rigidly located in the root frame", path, tr->name, rr->body );
            return 1;
        }
        cen[ r ].x = pp[ 0 ];
        cen[ r ].z = pp[ 2 ];
        ys[ r ] = pp[ 1 ];
        rad[ r ] = rr->radius;
        if ( rr->isEnd ) {
            if ( nend < 2 ) endR[ nend ] = r;
            nend++;
            if ( rr->isDrive ) drive = r;
        } else {
            mb->wheel[ mb->nwheel ] = rr->body;
            mb->wheelR[ mb->nwheel ] = rr->radius;
            mb->nwheel++;
        }
    }
    if ( nend != 2 || drive < 0 ) {
        snprintf( err, errSize, "%s: track '%s': an ale belt needs exactly 2 'end' rollers, one of them 'drive'", path, tr->name );
        return 1;
    }
    if ( cen[ endR[ 1 ] ].x < cen[ endR[ 0 ] ].x ) { int t = endR[ 0 ]; endR[ 0 ] = endR[ 1 ]; endR[ 1 ] = t; }
    if ( fabs( ys[ endR[ 0 ] ] - ys[ endR[ 1 ] ] ) > 1e-9 ) {
        snprintf( err, errSize, "%s: track '%s': the two end rollers are not in one x-z plane (y %g vs %g)",
                  path, tr->name, ys[ endR[ 0 ] ], ys[ endR[ 1 ] ] );
        return 1;
    }
    d->spr = drive == endR[ 0 ] ? 0 : 1;
    mb->sprBody = tr->roller[ drive ].body;

    // Each end's joint chain from the root. A joint is a SHAPE SLOT when it
    // can move the roller's center: any prismatic, and any revolute but the
    // roller's own spin. Planar only: slots slide along x or z or turn about y.
    int nslot = 0;
    for ( int e = 0 ; e < 2 ; e++ ) {
        int body = tr->roller[ endR[ e ] ].body;
        int chain[ BELT_MAX_CHAIN ], nc = 0;
        for ( int b = body ; b != tr->root ; b = m->body[ b ].parent ) {
            if ( nc >= BELT_MAX_CHAIN ) {
                snprintf( err, errSize, "%s: track '%s': end roller %d is more than %d joints from the root", path, tr->name, body, BELT_MAX_CHAIN );
                return 1;
            }
            chain[ nc++ ] = b;
        }
        BeltEnd *be = &d->end[ e ];
        be->body = body;
        be->r = tr->roller[ endR[ e ] ].radius;
        be->nj = nc;
        for ( int k = 0 ; k < nc ; k++ ) {
            const ModelBody *mbd = &m->body[ chain[ nc - 1 - k ] ];
            BeltJoint *j = &be->j[ k ];
            j->type = mbd->jtype == JOINT_PRISMATIC ? 'P' : 'R';
            j->axis = mbd->axis;
            for ( int c = 0 ; c < 3 ; c++ ) j->tree[ c ] = mbd->tree[ c ];
            if ( mbd->jtype != JOINT_PRISMATIC && mbd->jtype != JOINT_REVOLUTE ) {
                snprintf( err, errSize, "%s: track '%s': end roller chain joints must be revolute or prismatic", path, tr->name );
                return 1;
            }
            int last = k == nc - 1;
            if ( j->type == 'R' && last ) {
                if ( j->axis != 'y' ) {
                    snprintf( err, errSize, "%s: track '%s': end roller %d must spin about y", path, tr->name, body );
                    return 1;
                }
                j->slot = -1;
                continue;
            }
            if ( ( j->type == 'R' && j->axis != 'y' ) || ( j->type == 'P' && j->axis == 'y' ) ) {
                snprintf( err, errSize, "%s: track '%s': end roller chain joint on body %d leaves the x-z plane",
                          path, tr->name, chain[ nc - 1 - k ] );
                return 1;
            }
            j->slot = nslot;
            mb->slotBody[ nslot ] = chain[ nc - 1 - k ];
            nslot++;
        }
    }
    {
        const BeltEnd *se = &d->end[ d->spr ];
        if ( se->nj != 1 || se->j[ 0 ].type != 'R' ) {
            snprintf( err, errSize, "%s: track '%s': the drive sprocket must be a revolute-y body directly on the root", path, tr->name );
            return 1;
        }
    }

    // Nodes: evenly between the end centers or at the road wheels ('ale
    // wheels'), on the taut belt around every roller -- so the road wheels start
    // on the lower run, as the shoe band's do. trkBuildBelt walks
    // counter-clockwise from the bottom, so the lower run is where the path
    // heads +x.
    double at[ 3 * MODEL_MAX_ROLLERS ];
    int n = tr->aleNodes;
    if ( tr->aleWheels > 0 ) {
        n = 0;
        for ( int r = 0 ; r < tr->nroller ; r++ )
            if ( !tr->roller[ r ].isEnd )
                for ( int s = -1 ; s <= 1 ; s++ ) at[ n++ ] = cen[ r ].x + tr->aleFwd + s * tr->aleWheels;
        for ( int i = 1 ; i < n ; i++ )
            for ( int j = i ; j > 0 && at[ j ] < at[ j - 1 ] ; j-- ) { double t = at[ j ]; at[ j ] = at[ j - 1 ]; at[ j - 1 ] = t; }
        const double xL = cen[ endR[ 0 ] ].x, xR = cen[ endR[ 1 ] ].x;
        for ( int i = 0 ; i <= n ; i++ )
            if ( n == 0 || ( i < n ? at[ i ] : xR ) - ( i > 0 ? at[ i - 1 ] : xL ) < 0.25 * tr->aleWheels ) {
                snprintf( err, errSize, "%s: track '%s': 'ale wheels %g' needs road wheels between the end rollers, "
                                        "further apart than twice that", path, tr->name, tr->aleWheels );
                return 1;
            }
    }
    if ( n < 2 || n > BELT_MAX_NODES ) {
        snprintf( err, errSize, "%s: track '%s': ale needs 2..%d nodes (got %d)", path, tr->name, BELT_MAX_NODES, n );
        return 1;
    }
    d->n = n;
    d->wSlot0 = nslot;
    d->nshape = nslot + n;
    for ( int k = 0 ; k < n ; k++ ) mb->slotBody[ nslot + k ] = -1;
    for ( int j = 0 ; j < d->nshape ; j++ ) d->shape0[ j ] = 0.0;
    {
        TrkSeg seg[ 2 * MODEL_MAX_ROLLERS + 2 ];
        int nseg = 0;
        double P = trkBuildBelt( cen, rad, tr->nroller, seg, (int)( sizeof seg / sizeof seg[0] ), &nseg );
        double xL = cen[ endR[ 0 ] ].x, xR = cen[ endR[ 1 ] ].x;
        // Ground bookkeeping in the shoe band's own units -- four corner-
        // equivalents per pitch of belt -- so the ground engine's damping
        // derivation (groundContactDefaults) sees the same vehicle either way.
        if ( tr->hasPad ) m->ground.npoint += 4 * (int)( P / tr->pitch + 0.5 );
        mb->mass = d->rho * P;
        const int NS = 20000;
        for ( int k = 0 ; k < n ; k++ ) {
            double x = tr->aleWheels > 0 ? at[ k ] : xL + ( k + 1 ) * ( xR - xL ) / ( n + 1 );
            int found = 0;
            double ph;
            TrkV2 prev = trkPoint( seg, nseg, 0.0, &ph );
            double prevPh = ph;
            for ( int i = 1 ; i <= NS && !found ; i++ ) {
                TrkV2 cur = trkPoint( seg, nseg, P * i / NS, &ph );
                if ( cos( prevPh ) > 0 && cos( ph ) > 0 && prev.x <= x && cur.x >= x && cur.x > prev.x ) {
                    d->xs[ k ] = x;
                    d->zbar[ k ] = prev.z + ( cur.z - prev.z ) * ( x - prev.x ) / ( cur.x - prev.x );
                    found = 1;
                }
                prev = cur;
                prevPh = ph;
            }
            if ( !found ) {
                snprintf( err, errSize, "%s: track '%s': could not place ale node %d on the lower run", path, tr->name, k );
                return 1;
            }
        }
    }

    // Contact stations (belt_desc.h): end[0]'s wrap, the lower run evenly in
    // span parameter over [-1, n], end[1]'s wrap -- in that order, which is
    // the order along the belt. A wrap gets about the lower run's spacing
    // unless 'wrap' says otherwise; beltFinish() places its stations on arcs.
    {
        int nLow = tr->aleStations > 0 ? tr->aleStations : 4 * ( n + 1 );
        if ( nLow < 2 ) {
            snprintf( err, errSize, "%s: track '%s': need at least 2 lower-run stations", path, tr->name );
            return 1;
        }
        double ds = ( cen[ endR[ 1 ] ].x - cen[ endR[ 0 ] ].x ) / ( nLow - 1 );
        int nw[ 2 ];
        for ( int e = 0 ; e < 2 ; e++ ) {
            int def = (int)( M_PI * d->end[ e ].r / ds + 0.5 );
            nw[ e ] = tr->aleWrap >= 0 ? tr->aleWrap : ( def < 2 ? 2 : def );
        }
        d->nsta = nw[ 0 ] + nLow + nw[ 1 ];
        if ( d->nsta > 4 * BELT_MAX_NODES ) {
            snprintf( err, errSize, "%s: track '%s': %d stations (%d + %d lower + %d wrap) exceed %d",
                      path, tr->name, d->nsta, nw[ 0 ], nLow, nw[ 1 ], 4 * BELT_MAX_NODES );
            return 1;
        }
        int s = 0;
        for ( int i = 0 ; i < nw[ 0 ] ; i++ ) d->sta[ s++ ] = -2.0 + (double)i / nw[ 0 ];
        for ( int i = 0 ; i < nLow ; i++ )    d->sta[ s++ ] = -1.0 + ( n + 1 ) * (double)i / ( nLow - 1 );
        for ( int i = 1 ; i <= nw[ 1 ] ; i++ ) d->sta[ s++ ] = n + (double)i / nw[ 1 ];
        for ( int i = 0 ; i < d->nsta ; i++ ) d->staPiece[ i ] = -1;
    }

    mb->kn = tr->kn;
    mb->kt = tr->kt;
    mb->mu = tr->mu;
    mb->hasPad = tr->hasPad;
    mb->padZ = tr->padZ;
    mb->padWid = tr->padWid;
    mb->thickness = tr->thickness;
    mb->pitch = tr->pitch;
    if ( tr->hasPad ) m->ground.nsample += d->nsta;
    return 0;
}

static int modelLoad( const char *path, Model *m, char *err, size_t errSize ) {
    FILE *f = fopen( path, "r" );
    if ( !f ) {
        snprintf( err, errSize, "%s: cannot open file", path );
        return 1;
    }

    memset( m, 0, sizeof *m );
    m->stab = 0.1;
    ModelBody *cur = NULL;
    ModelLoop *curLoop = NULL;
    ModelElem *curElem = NULL;
    ModelTrack *curTrack = NULL;
    ModelGround *curGround = NULL;
    char line[ 512 ];
    int lineNo = 0;

    while ( fgets( line, sizeof line, f ) ) {
        lineNo++;
        char *hash = strchr( line, '#' );
        if ( hash ) *hash = 0;

        char key[ 64 ];
        int pos = 0;
        if ( sscanf( line, " %63s%n", key, &pos ) != 1 ) continue; // blank line
        const char *rest = line + pos;

        if ( !strcmp( key, "gravity" ) ) {
            if ( sscanf( rest, "%lf %lf %lf", &m->gravity[0], &m->gravity[1], &m->gravity[2] ) != 3 ) goto badArgs;
            continue;
        }
        if ( !strcmp( key, "stab" ) ) {
            if ( sscanf( rest, "%lf", &m->stab ) != 1 ) goto badArgs;
            continue;
        }
        if ( !strcmp( key, "body" ) ) {
            if ( m->nbod >= MODEL_MAX_BODIES ) {
                snprintf( err, errSize, "%s:%d: too many bodies (max %d)", path, lineNo, MODEL_MAX_BODIES );
                goto fail;
            }
            cur = &m->body[ m->nbod++ ];
            curLoop = NULL;
            curElem = NULL;
            curTrack = NULL;
            curGround = NULL;
            memset( cur, 0, sizeof *cur );
            cur->parent = -1;
            cur->jtype = JOINT_REVOLUTE;
            cur->axis = 'z';
            continue;
        }
        if ( !strcmp( key, "loop" ) ) {
            if ( m->nloop >= MODEL_MAX_LOOPS ) {
                snprintf( err, errSize, "%s:%d: too many loops (max %d)", path, lineNo, MODEL_MAX_LOOPS );
                goto fail;
            }
            curLoop = &m->loop[ m->nloop++ ];
            cur = NULL;
            curElem = NULL;
            curTrack = NULL;
            curGround = NULL;
            memset( curLoop, 0, sizeof *curLoop );
            curLoop->pred = -2; // "unset" so validation can insist both ends are given
            curLoop->succ = -2;
            curLoop->jtype = JOINT_REVOLUTE;
            curLoop->axis = 'z';
            continue;
        }
        if ( !strcmp( key, "poi" ) ) {
            cur = NULL;
            curLoop = NULL;
            curElem = NULL;
            curTrack = NULL;
            curGround = NULL;
            if ( m->npoi >= MODEL_MAX_POI ) {
                snprintf( err, errSize, "%s:%d: too many pois (max %d)", path, lineNo, MODEL_MAX_POI );
                goto fail;
            }
            char name[ 64 ] = "";
            int body;
            double x, y, z;
            if ( sscanf( rest, "%63s %d %lf %lf %lf", name, &body, &x, &y, &z ) != 5 ) goto badArgs;
            if ( strlen( name ) >= MODEL_NAME_LEN ) {
                snprintf( err, errSize, "%s:%d: poi name '%s' too long (max %d chars)", path, lineNo, name, MODEL_NAME_LEN - 1 );
                goto fail;
            }
            ModelPoi *poi = &m->poi[ m->npoi++ ];
            memset( poi, 0, sizeof *poi );
            strcpy( poi->name, name );
            poi->body = body;
            poi->p[0] = x; poi->p[1] = y; poi->p[2] = z;
            continue;
        }
        if ( !strcmp( key, "tsda" ) || !strcmp( key, "rsda" ) ) {
            cur = NULL;
            curLoop = NULL;
            curTrack = NULL;
            curGround = NULL;
            if ( m->nelem >= MODEL_MAX_ELEM ) {
                snprintf( err, errSize, "%s:%d: too many elements (max %d)", path, lineNo, MODEL_MAX_ELEM );
                goto fail;
            }
            char name[ 64 ] = "";
            if ( sscanf( rest, "%63s", name ) != 1 ) goto badArgs;
            if ( strlen( name ) >= MODEL_NAME_LEN ) {
                snprintf( err, errSize, "%s:%d: element name '%s' too long (max %d chars)", path, lineNo, name, MODEL_NAME_LEN - 1 );
                goto fail;
            }
            curElem = &m->elem[ m->nelem++ ];
            memset( curElem, 0, sizeof *curElem );
            strcpy( curElem->name, name );
            curElem->type = !strcmp( key, "tsda" ) ? ELEM_TSDA : ELEM_RSDA;
            curElem->poi1 = curElem->poi2 = -1;
            curElem->joint = -1;
            curElem->actIdx = -1;
            continue;
        }
        if ( !strcmp( key, "track" ) ) {
            cur = NULL;
            curLoop = NULL;
            curElem = NULL;
            if ( m->ntrack >= MODEL_MAX_TRACKS ) {
                snprintf( err, errSize, "%s:%d: too many tracks (max %d)", path, lineNo, MODEL_MAX_TRACKS );
                goto fail;
            }
            curGround = NULL;
            curTrack = &m->track[ m->ntrack++ ];
            memset( curTrack, 0, sizeof *curTrack );
            curTrack->root = -1;
            curTrack->mu = 0.8;             // sensible contact defaults
            curTrack->shoe0 = -1;
            curTrack->aleWrap = -1;         // stations per wrap: the default spacing
            char name[ 64 ] = "";
            if ( sscanf( rest, "%63s", name ) == 1 ) {
                if ( strlen( name ) >= MODEL_NAME_LEN ) {
                    snprintf( err, errSize, "%s:%d: track name '%s' too long (max %d chars)", path, lineNo, name, MODEL_NAME_LEN - 1 );
                    goto fail;
                }
                strcpy( curTrack->name, name );
            }
            continue;
        }

        if ( !strcmp( key, "ground" ) ) {
            // 'ground' used to be a track key carrying an axis and an offset.
            // It was never read by anything, so promoting it costs no
            // behaviour -- but a silently ignored line would, so say what to
            // write instead. Blocks here have no terminator, so a track is
            // still "current" when a legitimate top-level ground follows it;
            // the two forms are told apart by their ARGUMENTS, since the new
            // block opener takes none.
            char tail[ 8 ];
            if ( sscanf( rest, " %7s", tail ) == 1 ) {
                snprintf( err, errSize, "%s:%d: 'ground' is now an argument-less top-level block, "
                                        "not a track key. Replace 'ground %s ...' with a 'ground' "
                                        "block carrying 'plane <nx> <ny> <nz> <d>' plus 'kn'/'mu'",
                          path, lineNo, tail );
                goto fail;
            }
            if ( m->ground.has ) {
                snprintf( err, errSize, "%s:%d: only one 'ground' block per model", path, lineNo );
                goto fail;
            }
            cur = NULL;
            curLoop = NULL;
            curElem = NULL;
            curTrack = NULL;
            memset( &m->ground, 0, sizeof m->ground );
            m->ground.has = 1;
            m->ground.mu = 0.8;             // same default as the track material
            curGround = &m->ground;
            continue;
        }

        // Ground-block keys. Every block opener clears the others, so at most
        // one of curGround/curTrack is live and 'plane' is unambiguous even
        // though the track block has a 'plane' of its own.
        if ( curGround ) {
            int r = modelGroundKey( curGround, key, rest, path, lineNo, err, errSize );
            if ( r < 0 ) {
                snprintf( err, errSize, "%s:%d: unknown keyword '%s' in ground block", path, lineNo, key );
                goto fail;
            }
            if ( r ) goto fail;
            continue;
        }

        // Track-block keys.
        if ( curTrack ) {
            if ( !strcmp( key, "root" ) ) {
                if ( sscanf( rest, "%d", &curTrack->root ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "plane" ) ) {
                char pl[ 8 ] = "";
                if ( sscanf( rest, "%7s", pl ) != 1 ) goto badArgs;
                if ( strcmp( pl, "xz" ) ) {
                    snprintf( err, errSize, "%s:%d: track: only 'plane xz' is supported (pin axis y)", path, lineNo );
                    goto fail;
                }
            } else if ( !strcmp( key, "pin" ) ) {
                char type[ 16 ] = "", ax[ 8 ] = "";
                if ( sscanf( rest, "%15s %7s", type, ax ) != 2 || strcmp( type, "revolute" ) || strcmp( ax, "y" ) ) {
                    snprintf( err, errSize, "%s:%d: track: pin must be 'revolute y'", path, lineNo );
                    goto fail;
                }
            } else if ( !strcmp( key, "shoes" ) ) {
                if ( sscanf( rest, "%d", &curTrack->shoes ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "pitch" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->pitch ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "mass" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->mass ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "cg" ) ) {
                if ( sscanf( rest, "%lf %lf %lf", &curTrack->cg[0], &curTrack->cg[1], &curTrack->cg[2] ) != 3 ) goto badArgs;
            } else if ( !strcmp( key, "inertia" ) ) {
                if ( sscanf( rest, "%lf %lf %lf %lf %lf %lf",
                             &curTrack->inertia[0], &curTrack->inertia[1], &curTrack->inertia[2],
                             &curTrack->inertia[3], &curTrack->inertia[4], &curTrack->inertia[5] ) != 6 ) goto badArgs;
            } else if ( !strcmp( key, "fext" ) ) {
                if ( sscanf( rest, "%d", &curTrack->hasFext ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "kn" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->kn ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "kt" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->kt ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "mu" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->mu ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "roller" ) ) {
                if ( curTrack->nroller >= MODEL_MAX_ROLLERS ) {
                    snprintf( err, errSize, "%s:%d: track '%s': too many rollers (max %d)", path, lineNo, curTrack->name, MODEL_MAX_ROLLERS );
                    goto fail;
                }
                ModelTrackRoller *rr = &curTrack->roller[ curTrack->nroller++ ];
                memset( rr, 0, sizeof *rr );
                if ( sscanf( rest, "%d %lf", &rr->body, &rr->radius ) != 2 ) goto badArgs;
                if ( strstr( rest, "end" ) )   rr->isEnd = 1;
                if ( strstr( rest, "drive" ) ) rr->isDrive = 1;
                const char *tp = strstr( rest, "teeth" );
                if ( tp ) sscanf( tp, "teeth %d", &rr->teeth );
            } else if ( !strcmp( key, "pad" ) ) {
                curTrack->padNx = curTrack->padNy = 2;
                int np = sscanf( rest, "%lf %lf %lf %d %d", &curTrack->padZ, &curTrack->padLen,
                                 &curTrack->padWid, &curTrack->padNx, &curTrack->padNy );
                if ( np != 3 && np != 5 ) goto badArgs;
                if ( curTrack->padNx < 2 || curTrack->padNy < 2
                  || curTrack->padNx * curTrack->padNy > MODEL_MAX_PAD_SAMPLES ) {
                    snprintf( err, errSize, "%s:%d: pad samples %d x %d: each count must be at least 2 "
                                            "(the ends are always sampled) and the product at most %d",
                              path, lineNo, curTrack->padNx, curTrack->padNy, MODEL_MAX_PAD_SAMPLES );
                    goto fail;
                }
                curTrack->hasPad = 1;
            } else if ( !strcmp( key, "thickness" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->thickness ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "ale" ) ) {
                if ( sscanf( rest, " wheels %lf %lf", &curTrack->aleWheels, &curTrack->aleFwd ) >= 1 ) {
                    if ( !( curTrack->aleWheels > 0 ) ) goto badArgs;
                } else if ( sscanf( rest, "%d", &curTrack->aleNodes ) != 1 ) goto badArgs;
                curTrack->ale = 1;
            } else if ( !strcmp( key, "bend" ) ) {
                if ( sscanf( rest, "%lf", &curTrack->bend ) != 1 || !( curTrack->bend >= 0 ) ) goto badArgs;
            } else if ( !strcmp( key, "stations" ) ) {
                if ( sscanf( rest, "%d", &curTrack->aleStations ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "wrap" ) ) {
                if ( sscanf( rest, "%d", &curTrack->aleWrap ) != 1 || curTrack->aleWrap < 0 ) goto badArgs;
            } else {
                snprintf( err, errSize, "%s:%d: unknown keyword '%s' in track block", path, lineNo, key );
                goto fail;
            }
            continue;
        }

        // Element-block keys (tsda/rsda).
        if ( curElem ) {
            if ( !strcmp( key, "from" ) || !strcmp( key, "to" ) ) {
                if ( curElem->type != ELEM_TSDA ) {
                    snprintf( err, errSize, "%s:%d: '%s' is only valid in a tsda block", path, lineNo, key );
                    goto fail;
                }
                char name[ 64 ];
                if ( sscanf( rest, "%63s", name ) != 1 ) goto badArgs;
                int idx = modelFindPoi( m, name );
                if ( idx < 0 ) {
                    snprintf( err, errSize, "%s:%d: tsda '%s': unknown poi '%s'", path, lineNo, curElem->name, name );
                    goto fail;
                }
                if ( !strcmp( key, "from" ) ) curElem->poi1 = idx;
                else                          curElem->poi2 = idx;
            } else if ( !strcmp( key, "joint" ) ) {
                if ( curElem->type != ELEM_RSDA ) {
                    snprintf( err, errSize, "%s:%d: 'joint' is only valid in an rsda block", path, lineNo );
                    goto fail;
                }
                if ( sscanf( rest, "%d", &curElem->joint ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "k" ) ) {
                if ( sscanf( rest, "%lf", &curElem->k ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "c" ) ) {
                if ( sscanf( rest, "%lf", &curElem->c ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "l0" ) ) {
                if ( curElem->type != ELEM_TSDA ) {
                    snprintf( err, errSize, "%s:%d: 'l0' is only valid in a tsda block", path, lineNo );
                    goto fail;
                }
                if ( sscanf( rest, "%lf", &curElem->ref ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "q0" ) ) {
                if ( curElem->type != ELEM_RSDA ) {
                    snprintf( err, errSize, "%s:%d: 'q0' is only valid in an rsda block", path, lineNo );
                    goto fail;
                }
                if ( sscanf( rest, "%lf", &curElem->ref ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "input" ) ) {
                curElem->hasInput = 1;
            } else {
                snprintf( err, errSize, "%s:%d: unknown keyword '%s' in %s block", path, lineNo, key,
                          curElem->type == ELEM_TSDA ? "tsda" : "rsda" );
                goto fail;
            }
            continue;
        }

        // Loop-block keys.
        if ( curLoop ) {
            if ( !strcmp( key, "predecessor" ) ) {
                if ( sscanf( rest, "%d", &curLoop->pred ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "successor" ) ) {
                if ( sscanf( rest, "%d", &curLoop->succ ) != 1 ) goto badArgs;
            } else if ( !strcmp( key, "joint" ) ) {
                char type[ 32 ] = "", axis[ 8 ] = "";
                int n = sscanf( rest, "%31s %7s", type, axis );
                if ( n < 1 ) goto badArgs;
                if      ( !strcmp( type, "revolute" ) )      curLoop->jtype = JOINT_REVOLUTE;
                else if ( !strcmp( type, "prismatic" ) )     curLoop->jtype = JOINT_PRISMATIC;
                else if ( !strcmp( type, "cylindrical" ) )   curLoop->jtype = JOINT_CYLINDRICAL;
                else if ( !strcmp( type, "spherical" ) )     curLoop->jtype = JOINT_SPHERICAL;
                else if ( !strcmp( type, "point-on-line" ) ) curLoop->jtype = JOINT_POINTONLINE;
                else if ( !strcmp( type, "distance" ) )      curLoop->jtype = JOINT_DISTANCE;
                else {
                    snprintf( err, errSize, "%s:%d: unknown loop joint type '%s'", path, lineNo, type );
                    goto fail;
                }
                if ( curLoop->jtype == JOINT_SPHERICAL || curLoop->jtype == JOINT_DISTANCE ) {
                    curLoop->axis = 0;
                } else {
                    if ( n < 2 || axis[1] != 0 || ( axis[0] != 'x' && axis[0] != 'y' && axis[0] != 'z' ) ) {
                        snprintf( err, errSize, "%s:%d: loop joint '%s' needs an axis of x, y, or z", path, lineNo, type );
                        goto fail;
                    }
                    curLoop->axis = axis[0];
                }
            } else if ( !strcmp( key, "ptree" ) ) {
                if ( sscanf( rest, "%lf %lf %lf", &curLoop->ptree[0], &curLoop->ptree[1], &curLoop->ptree[2] ) != 3 ) goto badArgs;
            } else if ( !strcmp( key, "stree" ) ) {
                if ( sscanf( rest, "%lf %lf %lf", &curLoop->stree[0], &curLoop->stree[1], &curLoop->stree[2] ) != 3 ) goto badArgs;
            } else if ( !strcmp( key, "length" ) ) {
                if ( sscanf( rest, "%lf", &curLoop->length ) != 1 ) goto badArgs;
            } else {
                snprintf( err, errSize, "%s:%d: unknown keyword '%s' in loop block", path, lineNo, key );
                goto fail;
            }
            continue;
        }

        // Everything below applies to the current body.
        if ( !cur ) {
            snprintf( err, errSize, "%s:%d: '%s' before any 'body'", path, lineNo, key );
            goto fail;
        }
        if ( !strcmp( key, "parent" ) ) {
            if ( sscanf( rest, "%d", &cur->parent ) != 1 ) goto badArgs;
        } else if ( !strcmp( key, "joint" ) ) {
            char type[ 32 ] = "", axis[ 8 ] = "";
            int n = sscanf( rest, "%31s %7s", type, axis );
            if ( n < 1 ) goto badArgs;
            if      ( !strcmp( type, "revolute" ) )    cur->jtype = JOINT_REVOLUTE;
            else if ( !strcmp( type, "prismatic" ) )   cur->jtype = JOINT_PRISMATIC;
            else if ( !strcmp( type, "cylindrical" ) ) cur->jtype = JOINT_CYLINDRICAL;
            else if ( !strcmp( type, "spherical" ) )   cur->jtype = JOINT_SPHERICAL;
            else if ( !strcmp( type, "floating" ) )    cur->jtype = JOINT_FLOATING;
            else {
                snprintf( err, errSize, "%s:%d: unknown joint type '%s'", path, lineNo, type );
                goto fail;
            }
            if ( cur->jtype == JOINT_SPHERICAL || cur->jtype == JOINT_FLOATING ) {
                cur->axis = 0;
            } else {
                if ( n < 2 || axis[1] != 0 || ( axis[0] != 'x' && axis[0] != 'y' && axis[0] != 'z' ) ) {
                    snprintf( err, errSize, "%s:%d: joint '%s' needs an axis of x, y, or z", path, lineNo, type );
                    goto fail;
                }
                cur->axis = axis[0];
            }
        } else if ( !strcmp( key, "tree" ) ) {
            if ( sscanf( rest, "%lf %lf %lf", &cur->tree[0], &cur->tree[1], &cur->tree[2] ) != 3 ) goto badArgs;
        } else if ( !strcmp( key, "mass" ) ) {
            if ( sscanf( rest, "%lf", &cur->mass ) != 1 ) goto badArgs;
        } else if ( !strcmp( key, "cg" ) ) {
            if ( sscanf( rest, "%lf %lf %lf", &cur->cg[0], &cur->cg[1], &cur->cg[2] ) != 3 ) goto badArgs;
        } else if ( !strcmp( key, "inertia" ) ) {
            if ( sscanf( rest, "%lf %lf %lf %lf %lf %lf",
                         &cur->inertia[0], &cur->inertia[1], &cur->inertia[2],
                         &cur->inertia[3], &cur->inertia[4], &cur->inertia[5] ) != 6 ) goto badArgs;
        } else if ( !strcmp( key, "fext" ) ) {
            if ( sscanf( rest, "%d", &cur->hasFext ) != 1 ) goto badArgs;
        } else {
            snprintf( err, errSize, "%s:%d: unknown keyword '%s'", path, lineNo, key );
            goto fail;
        }
        continue;

    badArgs:
        snprintf( err, errSize, "%s:%d: bad arguments for '%s'", path, lineNo, key );
        goto fail;
    }
    fclose( f );

    if ( m->ground.has && modelTerrainBuild( &m->ground.terrain, err, errSize ) ) {
        char inner[ 200 ];
        snprintf( inner, sizeof inner, "%s", err );
        snprintf( err, errSize, "%s: %s", path, inner );
        return 1;
    }
    if ( m->nbod == 0 ) {
        snprintf( err, errSize, "%s: no bodies defined", path );
        return 1;
    }
    for ( int i = 0 ; i < m->nbod ; i++ ) {
        ModelBody *b = &m->body[ i ];
        if ( b->parent < -1 || b->parent >= i ) {
            snprintf( err, errSize, "%s: body %d: parent %d out of range (must be -1..%d, i.e. defined earlier)",
                      path, i, b->parent, i - 1 );
            return 1;
        }
        if ( b->mass <= 0 ) {
            snprintf( err, errSize, "%s: body %d: mass must be positive", path, i );
            return 1;
        }
        if ( b->jtype == JOINT_FLOATING && b->parent != -1 ) {
            snprintf( err, errSize, "%s: body %d: a floating joint must attach to the base (parent -1)",
                      path, i );
            return 1;
        }
        if ( b->jtype == JOINT_POINTONLINE || b->jtype == JOINT_DISTANCE ) {
            snprintf( err, errSize, "%s: body %d: %s is a loop joint type, not a tree joint",
                      path, i, b->jtype == JOINT_POINTONLINE ? "point-on-line" : "distance" );
            return 1;
        }
    }
    for ( int l = 0 ; l < m->nloop ; l++ ) {
        ModelLoop *lp = &m->loop[ l ];
        if ( lp->pred < -1 || lp->pred >= m->nbod || lp->succ < -1 || lp->succ >= m->nbod ) {
            snprintf( err, errSize, "%s: loop %d: predecessor/successor must both be set, to -1 (base) or a body index 0..%d",
                      path, l, m->nbod - 1 );
            return 1;
        }
        if ( lp->pred == lp->succ ) {
            snprintf( err, errSize, "%s: loop %d: predecessor and successor must differ", path, l );
            return 1;
        }
        if ( lp->jtype == JOINT_DISTANCE && lp->length <= 0 ) {
            snprintf( err, errSize, "%s: loop %d: a distance joint needs 'length <d>' with d > 0", path, l );
            return 1;
        }
    }
    if ( m->stab <= 0 ) {
        snprintf( err, errSize, "%s: stab must be positive", path );
        return 1;
    }
    for ( int p = 0 ; p < m->npoi ; p++ ) {
        ModelPoi *poi = &m->poi[ p ];
        if ( poi->body < -1 || poi->body >= m->nbod ) {
            snprintf( err, errSize, "%s: poi '%s': body %d out of range (must be -1..%d)",
                      path, poi->name, poi->body, m->nbod - 1 );
            return 1;
        }
        for ( int q = 0 ; q < p ; q++ )
            if ( !strcmp( m->poi[ q ].name, poi->name ) ) {
                snprintf( err, errSize, "%s: poi name '%s' declared more than once", path, poi->name );
                return 1;
            }
    }
    for ( int e = 0 ; e < m->nelem ; e++ ) {
        ModelElem *el = &m->elem[ e ];
        for ( int q = 0 ; q < e ; q++ )
            if ( m->elem[ q ].type == el->type && !strcmp( m->elem[ q ].name, el->name ) ) {
                snprintf( err, errSize, "%s: %s name '%s' declared more than once", path,
                          el->type == ELEM_TSDA ? "tsda" : "rsda", el->name );
                return 1;
            }
        if ( el->type == ELEM_TSDA ) {
            if ( el->poi1 < 0 || el->poi2 < 0 ) {
                snprintf( err, errSize, "%s: tsda '%s': needs both 'from' and 'to'", path, el->name );
                return 1;
            }
            if ( el->poi1 == el->poi2 ) {
                snprintf( err, errSize, "%s: tsda '%s': 'from' and 'to' must differ", path, el->name );
                return 1;
            }
            ModelPoi *p1 = &m->poi[ el->poi1 ], *p2 = &m->poi[ el->poi2 ];
            if ( p1->body == p2->body && p1->p[0] == p2->p[0] && p1->p[1] == p2->p[1] && p1->p[2] == p2->p[2] ) {
                snprintf( err, errSize, "%s: tsda '%s': anchors are coincident (same body, same point) -- l is always 0",
                          path, el->name );
                return 1;
            }
        } else { // ELEM_RSDA
            if ( el->joint < 0 || el->joint >= m->nbod ) {
                snprintf( err, errSize, "%s: rsda '%s': joint %d out of range (must be 0..%d)",
                          path, el->name, el->joint, m->nbod - 1 );
                return 1;
            }
            ModelJointType jt = m->body[ el->joint ].jtype;
            if ( jt != JOINT_REVOLUTE && jt != JOINT_PRISMATIC ) {
                snprintf( err, errSize, "%s: rsda '%s': joint on body %d must be revolute or prismatic (single-DOF)",
                          path, el->name, el->joint );
                return 1;
            }
        }
    }

    // Expand track bands into shoe bodies + a closure loop. Done after the
    // hand-written bodies/loops are validated and before coordinate layout, so
    // the generated shoes get counted into nq/nv. The curved design pose is
    // recorded here (the band cannot sit at q=0) and written to q0 after layout.
    // Arrays are declared without initializers so the forward goto to fail is
    // legal in C++.
    double trkAngle[ MODEL_MAX_BODIES ];               // pin design turn angle
    double trkShoe0Pose[ MODEL_MAX_TRACKS ][ 7 ];      // floating anchor pose
    TrkV2 trkPin[ MODEL_MAX_BODIES ];                  // scratch: pin positions
    for ( int i = 0 ; i < MODEL_MAX_BODIES ; i++ ) trkAngle[ i ] = 0;

    // ALE belts first: each 'ale' track becomes an m->belt[] entry and leaves
    // m->track[], so the shoe expansion below and every consumer of shoe
    // bands only ever see shoe bands.
    {
        int kept = 0;
        for ( int t = 0 ; t < m->ntrack ; t++ ) {
            if ( !m->track[ t ].ale && m->track[ t ].bend > 0 ) {
                snprintf( err, errSize, "%s: track '%s': 'bend' is for ale belts; shoes are rigid already", path, m->track[ t ].name );
                goto fail;
            }
            if ( !m->track[ t ].ale ) { m->track[ kept++ ] = m->track[ t ]; continue; }
            if ( m->nbelt >= BELT_MAX_BELTS ) {
                snprintf( err, errSize, "%s: too many ale belts (max %d)", path, BELT_MAX_BELTS );
                goto fail;
            }
            if ( modelAleBelt( m, &m->track[ t ], &m->belt[ m->nbelt ], path, err, errSize ) ) goto fail;
            m->nbelt++;
        }
        m->ntrack = kept;
    }

    for ( int t = 0 ; t < m->ntrack ; t++ ) {
        ModelTrack *tr = &m->track[ t ];
        if ( tr->root < 0 || tr->root >= m->nbod ) {
            snprintf( err, errSize, "%s: track '%s': root %d out of range (0..%d)", path, tr->name, tr->root, m->nbod - 1 );
            goto fail;
        }
        if ( tr->shoes < 3 ) {
            snprintf( err, errSize, "%s: track '%s': need at least 3 shoes (got %d)", path, tr->name, tr->shoes );
            goto fail;
        }
        if ( tr->mass <= 0 ) {
            snprintf( err, errSize, "%s: track '%s': shoe mass must be positive", path, tr->name );
            goto fail;
        }
        if ( tr->hasPad && ( tr->padLen <= 0 || tr->padWid <= 0 ) ) {
            snprintf( err, errSize, "%s: track '%s': pad footprint must be positive (got %g x %g)",
                      path, tr->name, tr->padLen, tr->padWid );
            goto fail;
        }
        // Any non-end roller rolls on the shoe's inner running face, which is
        // located as padZ + thickness -- so a band carrying road wheels needs
        // both. Without a thickness the running face would coincide with the
        // pad and the wheels would ride the outside of the track.
        {
            int nRoad = 0;
            for ( int r = 0 ; r < tr->nroller ; r++ ) if ( !tr->roller[r].isEnd ) nRoad++;
            if ( nRoad && ( !tr->hasPad || tr->thickness <= 0 ) ) {
                snprintf( err, errSize, "%s: track '%s': %d road wheel(s) roll on the shoe's inner "
                                        "running face, so the block needs both 'pad' and a positive "
                                        "'thickness' (the face sits at padZ + thickness)",
                          path, tr->name, nRoad );
                goto fail;
            }
        }
        // A band with a pad but no ground has nothing to press against, and a
        // ground with no padded band has nothing pressing on it. Neither is an
        // error -- a model may legitimately be run in free fall, which is what
        // every track model did before ground contact existed -- but a pad
        // declared against no ground is a typo often enough to be worth saying.
        if ( tr->hasPad && !m->ground.has ) {
            fprintf( stderr, "%s: warning: track '%s' declares a ground pad but the model has no "
                             "'ground' block -- the pad will never touch anything\n", path, tr->name );
        }
        if ( tr->hasPad ) {
            m->ground.npoint  += 4 * tr->shoes;
            m->ground.nsample += tr->padNx * tr->padNy * tr->shoes;
        }
        int endIdx[ 2 ], nend = 0;
        for ( int r = 0 ; r < tr->nroller ; r++ ) {
            ModelTrackRoller *rr = &tr->roller[ r ];
            if ( rr->body < 0 || rr->body >= m->nbod ) {
                snprintf( err, errSize, "%s: track '%s': roller body %d out of range (0..%d)", path, tr->name, rr->body, m->nbod - 1 );
                goto fail;
            }
            if ( rr->radius <= 0 ) {
                snprintf( err, errSize, "%s: track '%s': roller on body %d needs a positive radius", path, tr->name, rr->body );
                goto fail;
            }
            if ( rr->isEnd ) { if ( nend < 2 ) endIdx[ nend ] = r; nend++; }
        }
        if ( nend != 2 ) {
            snprintf( err, errSize, "%s: track '%s': need exactly 2 'end' rollers (sprocket + idler), got %d", path, tr->name, nend );
            goto fail;
        }
        // Every roller shapes the path now, not just the two end pulleys, so
        // every one of them has to be locatable in the root frame at the design
        // pose -- road wheels included, which sit at the end of a trailing arm.
        TrkV2 cen[ MODEL_MAX_ROLLERS ];
        double rad[ MODEL_MAX_ROLLERS ];
        double yband = 0;
        for ( int r = 0 ; r < tr->nroller ; r++ ) {
            double p[3];
            if ( trkBodyPosInRoot( m, tr->roller[ r ].body, tr->root, p ) ) {
                snprintf( err, errSize, "%s: track '%s': roller body %d is not rigidly located in the "
                                        "root frame at the design pose", path, tr->name, tr->roller[r].body );
                goto fail;
            }
            cen[ r ].x = p[0]; cen[ r ].z = p[2];
            rad[ r ]   = tr->roller[ r ].radius;
            if ( tr->roller[ r ].isEnd ) yband = p[1];   // the band's lateral offset
        }
        {
            TrkV2 cA = cen[ endIdx[0] ], cB = cen[ endIdx[1] ];
            double rA = rad[ endIdx[0] ], rB = rad[ endIdx[1] ];
            double Dc = sqrt( ( cB.x - cA.x )*( cB.x - cA.x ) + ( cB.z - cA.z )*( cB.z - cA.z ) );
            if ( Dc <= fabs( rA - rB ) ) {
                snprintf( err, errSize, "%s: track '%s': end pulleys overlap (centers too close for the belt)", path, tr->name );
                goto fail;
            }
        }
        int N = tr->shoes;
        if ( m->nbod + N > MODEL_MAX_BODIES ) {
            snprintf( err, errSize, "%s: track '%s': %d shoes overflow MODEL_MAX_BODIES (%d)", path, tr->name, N, MODEL_MAX_BODIES );
            goto fail;
        }
        if ( m->nloop + 1 > MODEL_MAX_LOOPS ) {
            snprintf( err, errSize, "%s: track '%s': closure loop overflows MODEL_MAX_LOOPS (%d)", path, tr->name, MODEL_MAX_LOOPS );
            goto fail;
        }

        TrkSeg seg[ 2 * MODEL_MAX_ROLLERS + 2 ];
        int nseg = 0;
        double P = trkBuildBelt( cen, rad, tr->nroller, seg,
                                 (int)( sizeof seg / sizeof seg[0] ), &nseg );
        if ( nseg < 2 || P <= 0 ) {
            snprintf( err, errSize, "%s: track '%s': could not build a belt around %d roller(s)",
                      path, tr->name, tr->nroller );
            goto fail;
        }
        double ds = P / N;                             // even spacing == shoe length
        tr->linkLen = ds;
        for ( int i = 0 ; i < N ; i++ ) { double ph; trkPin[ i ] = trkPoint( seg, nseg, i*ds, &ph ); }

        // The declared pitch is advisory, but a band built around the full hull
        // should now land close to it -- that is what the hull buys. A large gap
        // means the shoe count and the roller layout disagree about how long the
        // track is, which no contact law can fix.
        if ( tr->pitch > 0 ) {
            double rel = fabs( ds - tr->pitch ) / tr->pitch;
            if ( rel > 0.05 )
                fprintf( stderr, "%s: warning: track '%s': belt perimeter %.5f m over %d shoes gives "
                                 "a %.6f m link, %.0f%% off the declared pitch %.6f -- check the "
                                 "shoe count against the roller layout\n",
                         path, tr->name, P, N, ds, rel*100.0, tr->pitch );
        }

        // An END roller is carried by the PINS either side of it, so for those
        // the shoe pitch has to be small against the roller. Two adjacent pins
        // on a chord of length ds sit sqrt(R^2 - ds^2/4) from the axle, so once
        // ds >= 2R that distance is imaginary: the roller passes clean between
        // consecutive pins and can never carry load, however stiff the contact.
        //
        // This applies to the SPROCKET AND IDLER ONLY. The road wheels roll on
        // the shoe's inner running face, not on the pins, and a face cannot be
        // fallen between at any pitch -- so warning about them would be warning
        // about the old contact primitive rather than about the model. (That
        // mistake was made: track_demo was rebuilt from 12 shoes to 40 to
        // satisfy a constraint its road wheels never had.)
        //
        // Warn rather than fail, like the tooth-pitch check below: the band is
        // dynamically valid either way; it is the vehicle standing up that
        // silently stops working.
        for ( int r = 0 ; r < tr->nroller ; r++ ) {
            const ModelTrackRoller *rr = &tr->roller[ r ];
            if ( !rr->isEnd ) continue;
            if ( ds >= 2.0 * rr->radius )
                fprintf( stderr, "%s: warning: track '%s': shoe pitch %.6f m is at least twice the "
                                 "radius %.4f of the END roller on body %d -- its pins fall between "
                                 "consecutive shoes and it can never carry load\n",
                         path, tr->name, ds, rr->radius, rr->body );
            else if ( ds > rr->radius )
                fprintf( stderr, "%s: warning: track '%s': shoe pitch %.6f m exceeds the radius "
                                 "%.4f of the END roller on body %d -- the pin polygon sags %.1f%% "
                                 "of the radius between pins\n",
                         path, tr->name, ds, rr->radius, rr->body,
                         100.0 * ( 1.0 - sqrt( 1.0 - ds*ds/( 4.0*rr->radius*rr->radius ) ) ) );
        }

        // A drive sprocket's teeth must be spaced like the shoes, or tooth
        // engagement is meaningless: the pockets sit at arc pitch 2*pi*R/teeth
        // and the pins arrive at linkLen. Building the belt around the full
        // roller hull is what finally made these agree on m113 -- 2*pi*0.245/10
        // = 0.153938 against a link that now comes out near the declared 0.154,
        // where the old two-pulley path left it 2.4% short. A gross mismatch
        // means the teeth count and radius were never chosen for the shoe count,
        // and any tooth force computed from them is noise. Warn rather than
        // fail: the band itself is still dynamically valid.
        for ( int r = 0 ; r < tr->nroller ; r++ ) {
            const ModelTrackRoller *rr = &tr->roller[ r ];
            if ( !rr->isDrive || rr->teeth <= 0 ) continue;
            double toothPitch = 2.0 * M_PI * rr->radius / rr->teeth;
            double rel = fabs( toothPitch - ds ) / ds;
            if ( rel > 0.05 )
                fprintf( stderr, "%s: warning: track '%s': sprocket tooth pitch %.6f m "
                                 "(2*pi*%.4f/%d) is %.0f%% off the shoe pitch %.6f m -- "
                                 "tooth engagement will not be physical\n",
                         path, tr->name, toothPitch, rr->radius, rr->teeth, rel*100.0, ds );
        }

        int b0 = m->nbod;
        tr->shoe0 = b0;
        // Anchor shoe: a floating body (held in the plane by contact at runtime,
        // not a rigid mount), parented to the base like the quartercar spindle.
        ModelBody *s0 = &m->body[ m->nbod++ ];
        memset( s0, 0, sizeof *s0 );
        s0->parent = -1; s0->jtype = JOINT_FLOATING; s0->axis = 0;
        s0->mass = tr->mass;
        s0->cg[0] = tr->cg[0]; s0->cg[1] = tr->cg[1]; s0->cg[2] = tr->cg[2];
        for ( int j = 0 ; j < 6 ; j++ ) s0->inertia[ j ] = tr->inertia[ j ];
        s0->hasFext = tr->hasFext;

        // phi = link direction; joint angle about y is q = -phi (right-handed
        // R_y maps +x toward -z; see the joint-convention note at the top).
        TrkV2 l0; l0.x = trkPin[1].x - trkPin[0].x; l0.z = trkPin[1].z - trkPin[0].z;
        double phiPrev = atan2( l0.z, l0.x );
        double q0abs = -phiPrev;
        trkShoe0Pose[ t ][ 0 ] = cos( q0abs / 2 );     // quaternion about y
        trkShoe0Pose[ t ][ 1 ] = 0;
        trkShoe0Pose[ t ][ 2 ] = sin( q0abs / 2 );
        trkShoe0Pose[ t ][ 3 ] = 0;
        trkShoe0Pose[ t ][ 4 ] = trkPin[0].x;          // base-frame position (root
        trkShoe0Pose[ t ][ 5 ] = yband;                // is at identity in design
        trkShoe0Pose[ t ][ 6 ] = trkPin[0].z;          // pose, so base == root)

        for ( int i = 1 ; i < N ; i++ ) {
            ModelBody *sh = &m->body[ m->nbod++ ];
            memset( sh, 0, sizeof *sh );
            sh->parent = b0 + i - 1; sh->jtype = JOINT_REVOLUTE; sh->axis = 'y';
            sh->tree[0] = ds; sh->tree[1] = 0; sh->tree[2] = 0;
            sh->mass = tr->mass;
            sh->cg[0] = tr->cg[0]; sh->cg[1] = tr->cg[1]; sh->cg[2] = tr->cg[2];
            for ( int j = 0 ; j < 6 ; j++ ) sh->inertia[ j ] = tr->inertia[ j ];
            sh->hasFext = tr->hasFext;
            int inext = ( i + 1 ) % N;
            TrkV2 lk; lk.x = trkPin[inext].x - trkPin[i].x; lk.z = trkPin[inext].z - trkPin[i].z;
            double phi = atan2( lk.z, lk.x );
            double turn = -( phi - phiPrev );           // relative turn (q=-phi)
            while ( turn >   M_PI ) turn -= 2*M_PI;      // principal value: chord
            while ( turn <= -M_PI ) turn += 2*M_PI;      // directions wrap at +/-pi
            trkAngle[ b0 + i ] = turn;
            phiPrev = phi;
        }

        // Close the loop: last shoe's trailing pin back to shoe0's leading pin,
        // point-on-line about y (constrains the 2 in-plane translations, leaves
        // the pin rotation free) -- the planar-loop rule, as in fourbar.mech.
        ModelLoop *lp = &m->loop[ m->nloop++ ];
        memset( lp, 0, sizeof *lp );
        lp->pred = b0 + N - 1; lp->succ = b0;
        lp->jtype = JOINT_POINTONLINE; lp->axis = 'y';
        lp->ptree[0] = ds; lp->ptree[1] = 0; lp->ptree[2] = 0;
        lp->stree[0] = 0;  lp->stree[1] = 0; lp->stree[2] = 0;
    }

    // Position/velocity coordinate layout: floating bodies take 7 q slots
    // and 6 qd slots, everything else takes 1 of each. (Declared without
    // initializers so the error-path goto above is legal in C++ too.)
    int qi, vi;
    qi = 0;
    vi = 0;
    for ( int i = 0 ; i < m->nbod ; i++ ) {
        m->qidx[ i ] = qi;
        m->vidx[ i ] = vi;
        qi += modelBodyNq( &m->body[ i ] );
        vi += modelBodyNv( &m->body[ i ] );
    }
    m->nq = qi;
    m->nv = vi;

    // ALE belt coordinates: the shape slots that are tree joints take those
    // joints' indices; the node deflections are appended after every body.
    m->nqTree = qi;
    m->nvTree = vi;
    for ( int b = 0 ; b < m->nbelt ; b++ ) {
        ModelBelt *mb = &m->belt[ b ];
        BeltDesc *bd = &mb->d;
        bd->rootQi = m->qidx[ bd->root ];
        bd->rootVi = m->vidx[ bd->root ];
        bd->sprVi  = m->vidx[ mb->sprBody ];
        for ( int j = 0 ; j < bd->nshape ; j++ ) {
            if ( mb->slotBody[ j ] >= 0 ) {
                bd->shapeQi[ j ] = m->qidx[ mb->slotBody[ j ] ];
                bd->shapeVi[ j ] = m->vidx[ mb->slotBody[ j ] ];
            } else {
                bd->shapeQi[ j ] = qi++;
                bd->shapeVi[ j ] = vi++;
            }
        }
    }
    if ( qi > MODEL_MAX_Q || vi > MODEL_MAX_V ) {
        snprintf( err, errSize, "%s: belt node coordinates overflow MODEL_MAX_Q/V", path );
        goto fail;
    }
    m->nq = qi;
    m->nv = vi;

    // Design-pose coordinates. Hand-written bodies sit at 0 (floating ones at
    // quaternion identity); generated shoes carry the curved band pose computed
    // above. Consumers seed their initial q from m->q0.
    for ( int k = 0 ; k < m->nq ; k++ ) m->q0[ k ] = 0;
    for ( int i = 0 ; i < m->nbod ; i++ )
        if ( m->body[ i ].jtype == JOINT_FLOATING ) m->q0[ m->qidx[ i ] ] = 1.0;
    for ( int t = 0 ; t < m->ntrack ; t++ ) {
        int b0 = m->track[ t ].shoe0, N = m->track[ t ].shoes;
        if ( b0 < 0 ) continue;
        for ( int j = 0 ; j < 7 ; j++ ) m->q0[ m->qidx[ b0 ] + j ] = trkShoe0Pose[ t ][ j ];
        for ( int i = 1 ; i < N ; i++ ) m->q0[ m->qidx[ b0 + i ] ] = trkAngle[ b0 + i ];
    }

    // Constraint-row layout: loop l owns rows cidx[l] .. cidx[l]+nc-1 of K.
    int ci;
    ci = 0;
    for ( int l = 0 ; l < m->nloop ; l++ ) {
        m->cidx[ l ] = ci;
        ci += modelLoopNc( &m->loop[ l ] );
    }
    m->nc = ci;

    // Observation layout: all POIs in declaration order (6 doubles each),
    // then all TSDAs (2 each: l ldot), then all RSDAs (2 each: angle rate) --
    // grouped by kind, not interleaved declaration order, so runtime lookup
    // tables stay contiguous per kind.
    for ( int p = 0 ; p < m->npoi ; p++ ) m->poi[ p ].obsIdx = 6 * p;
    int obsIdx;
    obsIdx = 6 * m->npoi;
    for ( int e = 0 ; e < m->nelem ; e++ )
        if ( m->elem[ e ].type == ELEM_TSDA ) { m->elem[ e ].obsIdx = obsIdx; obsIdx += 2; }
    for ( int e = 0 ; e < m->nelem ; e++ )
        if ( m->elem[ e ].type == ELEM_RSDA ) { m->elem[ e ].obsIdx = obsIdx; obsIdx += 2; }
    m->obsLen = obsIdx;

    // act[] slots: assigned in declaration order across both element kinds.
    int actIdx;
    actIdx = 0;
    for ( int e = 0 ; e < m->nelem ; e++ )
        if ( m->elem[ e ].hasInput ) m->elem[ e ].actIdx = actIdx++;
    m->nact = actIdx;

    return 0;

fail:
    fclose( f );
    return 1;
}

// Returns NULL if every joint is a type the current single-DOF pipeline
// (one q per body) can handle, otherwise a message. Spherical (3 DOF) and
// cylindrical (2 DOF) parse fine but need multi-DOF q indexing that neither
// the generator nor the dense reference implements yet.
static const char *modelUnsupported( const Model *m ) {
    for ( int i = 0 ; i < m->nbod ; i++ ) {
        if ( m->body[i].jtype == JOINT_SPHERICAL || m->body[i].jtype == JOINT_CYLINDRICAL )
            return "spherical/cylindrical joints are parsed but not implemented yet (multi-DOF)";
    }
    return NULL;
}
