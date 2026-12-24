#pragma once

// The planar ALE belt: what a 'track ... ale' block becomes once it is loaded.
// Plain data, C-compatible, so the loader (C), the generator and the numeric
// reference (both C++) all see the same description. The geometry and the
// mechanics built on it are in src/belt/belt_geom.hpp.
//
// WHAT THE BELT IS. A closed, inextensible band in the root body's x-z plane,
// at y = 'y'. Its shape is fixed by:
//   - two END rollers (end[0] at smaller design x, end[1] at larger), whose
//     centers ride the root through short joint chains -- so a tensioned idler
//     on a sliding carrier moves its wrap;
//   - n lower-run NODES at fixed root-frame x stations xs[k], each with a
//     deflection coordinate w_k along root z (z = zbar[k] + w_k). The nodes are
//     Eulerian: they stay at their stations while belt material flows through
//     them, which is what lets a handful of them stand in for 63 shoes.
// The upper run is the straight outer tangent between the end rollers; the
// lower run leaves end[0] tangent toward node 0, passes the nodes on a C1
// cubic Hermite curve, and arrives tangent on end[1].
//
// Material moves along that path at the sprocket's surface speed (no slip):
// the drive end is end[spr], and its own joint (revolute y on the root) gives
// the belt speed. Nothing else about the material is a coordinate.
//
// SHAPE SLOTS are the coordinates that move the path: the chain joints that
// carry an end roller's center (not the roller's own spin), then the n node
// deflections. Each slot has a q index and a v index into the full model.

#define BELT_MAX_NODES   24
#define BELT_MAX_CHAIN   4
#define BELT_MAX_SHAPE   ( BELT_MAX_NODES + 2 * BELT_MAX_CHAIN )
#define BELT_MAX_BELTS   2

typedef struct {
    char   type;          // 'R' revolute, 'P' prismatic
    char   axis;          // 'x', 'y', 'z'
    double tree[ 3 ];     // parent-to-joint translation (the body's 'tree')
    int    slot;          // shape slot carrying this joint's q, or -1 when the
                          // joint cannot move the roller's center (the
                          // roller's own spin, the last joint of its chain)
} BeltJoint;

typedef struct {
    int       body;       // the roller body
    double    r;          // radius
    int       nj;         // joints from the root (exclusive) to the roller (inclusive)
    BeltJoint j[ BELT_MAX_CHAIN ];
} BeltEnd;

typedef struct {
    char   name[ 32 ];
    int    root;          // floating root body: the belt's frame
    int    rootQi, rootVi;
    double rho;           // mass per unit length (shoe mass / pitch)
    double jrho;          // rotary inertia about y per unit length (shoe Iyy / pitch)
    double EI;            // bending stiffness of the lower run between its first and
                          // last nodes, N m^2 (0 = none); what it stands for is
                          // in belt_geom.hpp, beltBendEnergy
    double y;             // band plane, root frame

    BeltEnd end[ 2 ];
    int    spr;           // which end is the drive sprocket (0 or 1)
    int    sprVi;         // v index of the sprocket's own revolute-y joint

    int    nshape;
    int    shapeQi[ BELT_MAX_SHAPE ], shapeVi[ BELT_MAX_SHAPE ];
    double shape0[ BELT_MAX_SHAPE ];      // design-pose value of each slot

    int    n;             // lower-run nodes (>= 2)
    int    wSlot0;        // shape slot of node 0's deflection; nodes are consecutive
    double xs[ BELT_MAX_NODES ], zbar[ BELT_MAX_NODES ];

    // Contact stations: fixed points on the belt, Eulerian like the nodes, by
    // a parameter u that increases along the belt (so neighbours in the list
    // are neighbours on the belt):
    //   [-2, -1)  end[0]'s wrap, from its upper tangent point (-2) around to
    //             the lower run (-1), evenly in wrap angle at the design pose
    //   [-1, n]   the lower run, by node-span parameter: -1 is end[0]'s leave
    //             tangent point, k is node k, n is end[1]'s arrive tangent point
    //   (n, n+1]  end[1]'s wrap, from the lower run around to its upper tangent
    // A wrap station rides one arc piece at a fixed parameter along it, chosen
    // at the design pose by beltFinish() (staPiece/staXi below).
    int    nsta;
    double sta[ 4 * BELT_MAX_NODES ];

    double g[ 3 ];        // gravity, base frame

    // Filled by beltFinish() (src/belt/belt_geom.hpp), never by the loader:
    // design angles that keep every atan2 away from its branch cut, the 2*pi
    // counts that put each wrap sweep in (0, 2*pi) at the design pose, the
    // material origin on the sprocket, and the design length the inextensible
    // constraint holds.
    int    finished;
    double refL, refR, refBase;
    int    kL, kR, kSprA, kSprB;
    double a0;
    double L0;
    // Per station: the arc piece a wrap station rides and its parameter along
    // it; -1 for a lower-run station, which beltStationPt places from u.
    int    staPiece[ 4 * BELT_MAX_NODES ];
    double staXi[ 4 * BELT_MAX_NODES ];
} BeltDesc;
