// Terrain: the ground as a solid, seen through its SIGNED DISTANCE.
//
// This file is the ONLY thing that differs between flat ground, a slope and a
// test course of steps and half-rounds. The force law in ground_contact.h
// reads nothing but d(p) and its gradient, so a new kind of terrain is a new
// case HERE and changes nothing downstream -- not the force law, not the
// wrench bookkeeping, not the energy budget, not the tests.
//
//     d(p) > 0   in the air, the distance to the nearest surface point
//     d(p) < 0   inside the solid, minus that distance
//     n = grad d the unit outward normal, at the nearest surface point
//
// WHY AN EXACT DISTANCE IS CONSERVATIVE. Take delta = -d as the penetration
// and U = 1/2 k delta^2 as the potential. Then -grad U = k delta grad d =
// k delta n: "push out along the normal, in proportion to the depth" IS the
// gradient of a potential, with no planarity assumption, provided d is the
// true distance and n its true gradient. That is what every evaluator below
// computes, exactly, in closed form.
//
// The trap is the approximate distance. "Depth below the tangent plane at the
// point straight above", or any normal that is not the gradient of the depth
// it multiplies, is NOT the gradient of anything on curved terrain, and leaks
// energy around a closed path the way the sprocket tooth law did before it
// grew its g'(delta)*U0 radial completion (track_contact.h) -- a bug that took
// two rounds of trajectory-energy debugging to find. This used to be avoided
// by measuring the VERTICAL gap of a height field h(x,y), which is exact too
// but cannot represent a vertical face; a step is exactly that.
//
// THE PRICE: THE MEDIAL AXIS. Inside the solid, the set of points equidistant
// from two surface features is a ridge where d is continuous but its gradient
// jumps. At a sharp CONVEX corner -- a step's lip -- that ridge reaches the
// surface, so a point pushed into the lip sees the contact normal swing
// through the corner angle as it crosses the bisector. U is still continuous,
// so the law is still conservative; the force direction is what jumps. The
// cure is geometric, not numerical: a convex corner rounded with radius r
// moves the ridge to depth r (modelTerrainBuild's 'fillet'), and any contact
// shallower than that sees a smooth normal. A concave corner has no ridge on
// the solid side at all.
//
// Statelessness is untouched: every evaluation is a closed-form function of p,
// with no broadphase, no manifold and no persistent pair set, which is what
// lets src/contact/main.c exercise the ground engine at random off-trajectory
// states.

#pragma once
#include <math.h>
#include "../model/model.h"

// Signed distance to the profile, in its own (x, z) plane, and the 2D
// gradient. feat, if non-NULL, receives which feature is nearest: 2*i for the
// interior of primitive i, 2*i + 1 for the junction vertex at its end. The
// tests use it to find the medial axis, where the gradient is not defined.
//
// The minimum is taken over the INTERIOR of every primitive (a foot that
// lands strictly on it) and over every junction vertex, which together cover
// the whole boundary. An interior foot is signed by its own geometry -- the
// side of the line, inside or outside the circle -- and a vertex by the
// pseudo-normal, the sum of the outward normals either side of it. That is the
// correct side test for a point whose nearest boundary point is a corner: at a
// convex corner the region nearest it is the wedge between the two normals,
// out in the air, and at a concave one it is the opposite wedge, in the solid.
static void terrainProfileSdf( const ModelTerrain *tn, double x, double z,
                               double *dOut, double nOut[2], int *feat ) {
    double best = HUGE_VAL, bd = 0, bn[2] = { 0, 1 };
    int bf = -1;

    for ( int i = 0 ; i < tn->nprim ; i++ ) {
        const ModelTerrainPrim *p = &tn->prim[ i ];
        double rx = x - p->a[0], rz = z - p->a[1];

        if ( p->kind == PRIM_RAY || p->kind == PRIM_LINE ) {
            double s = rx * p->t[0] + rz * p->t[1];
            int in = p->kind == PRIM_LINE ? ( s >= 0 && s <= p->len )
                                          : ( p->rayEnd ? s >= 0 : s <= 0 );
            if ( in ) {
                double dd = rx * p->nrm[0] + rz * p->nrm[1];
                if ( fabs( dd ) < best ) {
                    best = fabs( dd ); bd = dd; bf = 2 * i;
                    bn[0] = p->nrm[0]; bn[1] = p->nrm[1];
                }
            }
        } else {
            // In the arc's sector, whose bounding rays are centre->a and
            // centre->b. Valid as written for sweeps up to pi, which is all an
            // arc can be (modelTerrainBuild takes the minor arc).
            double qx = x - p->c[0], qz = z - p->c[1];
            double ux = p->a[0] - p->c[0], uz = p->a[1] - p->c[1];
            double vx = p->b[0] - p->c[0], vz = p->b[1] - p->c[1];
            double cu = ux * qz - uz * qx, cv = qx * vz - qz * vx;
            int in = p->dth > 0 ? ( cu >= 0 && cv >= 0 ) : ( cu <= 0 && cv <= 0 );
            if ( in ) {
                double rho = sqrt( qx*qx + qz*qz );
                double dd  = p->convex ? rho - p->r : p->r - rho;
                if ( fabs( dd ) < best ) {
                    best = fabs( dd ); bd = dd; bf = 2 * i;
                    double sg = p->convex ? 1.0 : -1.0;
                    if ( rho > 0 ) { bn[0] = sg * qx / rho; bn[1] = sg * qz / rho; }
                    else {
                        // At the centre itself every direction is nearest;
                        // take the one through the arc's middle.
                        double mx = p->nStart[0] + p->nEnd[0], mz = p->nStart[1] + p->nEnd[1];
                        double ml = sqrt( mx*mx + mz*mz );
                        bn[0] = ml > 0 ? mx / ml : p->nStart[0];
                        bn[1] = ml > 0 ? mz / ml : p->nStart[1];
                    }
                }
            }
        }

        // The junction at this primitive's end, shared with the next.
        if ( i + 1 < tn->nprim ) {
            const ModelTerrainPrim *q = &tn->prim[ i + 1 ];
            double vx = p->kind == PRIM_RAY ? p->a[0] : p->b[0];
            double vz = p->kind == PRIM_RAY ? p->a[1] : p->b[1];
            double wx = x - vx, wz = z - vz;
            double dist = sqrt( wx*wx + wz*wz );
            if ( dist < best ) {
                double px = p->nEnd[0] + q->nStart[0], pz = p->nEnd[1] + q->nStart[1];
                double sg = wx * px + wz * pz >= 0 ? 1.0 : -1.0;
                best = dist; bd = sg * dist; bf = 2 * i + 1;
                if ( dist > 0 ) { bn[0] = sg * wx / dist; bn[1] = sg * wz / dist; }
                else {
                    double pl = sqrt( px*px + pz*pz );
                    bn[0] = pl > 0 ? px / pl : p->nEnd[0];
                    bn[1] = pl > 0 ? pz / pl : p->nEnd[1];
                }
            }
        }
    }
    *dOut = bd;
    nOut[0] = bn[0]; nOut[1] = bn[1];
    if ( feat ) *feat = bf;
}

// Evaluates the terrain at a world point: signed distance and unit outward
// normal (its gradient). Returns 0 if there is no terrain, in which case the
// outputs are zeroed and the caller must not treat d as a surface.
//
// The normal is ANALYTIC, never differenced. src/contact/main.c checks it
// against central differences of d itself, checks |grad d| = 1, and checks d
// against a brute-force distance to a dense sampling of the boundary -- three
// independent statements that d is a true distance, which is what the
// conservativeness argument above rests on.
static int terrainSdf( const ModelTerrain *tn, const double p[3], double *d, double n[3] ) {
    *d = 0; n[0] = n[1] = n[2] = 0;
    switch ( tn->kind ) {
        case TERRAIN_PLANE:
            *d = tn->n[0]*p[0] + tn->n[1]*p[1] + tn->n[2]*p[2] - tn->d;
            n[0] = tn->n[0]; n[1] = tn->n[1]; n[2] = tn->n[2];
            return 1;
        case TERRAIN_PROFILE: {
            double n2[2];
            terrainProfileSdf( tn, p[0], p[2], d, n2, NULL );
            n[0] = n2[0]; n[2] = n2[1];
            return 1;
        }
        case TERRAIN_HEIGHTFIELD:       // not a distance; see heightfield.h
        case TERRAIN_NONE:
        default:
            return 0;
    }
}

// The nearest surface point to p: foot = p - d*n, exact for a true distance.
static int terrainFoot( const ModelTerrain *tn, const double p[3], double foot[3] ) {
    double d, n[3];
    if ( !terrainSdf( tn, p, &d, n ) ) return 0;
    for ( int k = 0 ; k < 3 ; k++ ) foot[k] = p[k] - d * n[k];
    return 1;
}

// Rigidly rotates the terrain by th about the world y axis through c, with
// the same rotation src/sim/main.c applies to the vehicle: x' = cs*x + sn*z,
// z' = -sn*x + cs*z about c. A profile is rotated as AUTHORED and rebuilt, so
// its fillets come out of the same construction as the original's rather than
// out of rotating derived data. Returns 0 on success.
static int terrainRotateY( ModelTerrain *tn, const double c[3], double th, char *err, int errSize ) {
    double cs = cos( th ), sn = sin( th );
    if ( tn->kind == TERRAIN_PLANE ) {
        // n.p = d carried round: n' = Rs n, and a point p on it lands at
        // c + Rs(p - c), so d' = n'.c + d - n.c.
        double n1[3] = { cs*tn->n[0] + sn*tn->n[2], tn->n[1], -sn*tn->n[0] + cs*tn->n[2] };
        double nc = 0, n1c = 0;
        for ( int k = 0 ; k < 3 ; k++ ) { nc += tn->n[k] * c[k]; n1c += n1[k] * c[k]; }
        tn->d = n1c + tn->d - nc;
        for ( int k = 0 ; k < 3 ; k++ ) tn->n[k] = n1[k];
        return 0;
    }
    if ( tn->kind == TERRAIN_PROFILE ) {
        for ( int i = 0 ; i < tn->nsrc ; i++ ) {
            double ox = tn->sx[i] - c[0], oz = tn->sz[i] - c[2];
            tn->sx[i] = c[0] + cs*ox + sn*oz;
            tn->sz[i] = c[2] - sn*ox + cs*oz;
        }
        double *e[2] = { tn->e0, tn->e1 };
        for ( int j = 0 ; j < 2 ; j++ ) {
            double ex = e[j][0], ez = e[j][1];
            e[j][0] = cs*ex + sn*ez;
            e[j][1] = -sn*ex + cs*ez;
        }
        return modelTerrainBuild( tn, err, (size_t)errSize );
    }
    return 0;
}
