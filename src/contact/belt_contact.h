// Contact forces for ALE belts (src/model/belt_desc.h): the belt's lower run
// against the terrain, and the road wheels against the belt.
//
// A caller-side force producer like track_contact.h and ground_contact.h: it
// reads a state and writes fext. What it reads is the generated code's own
// station export, fwd_dyn_belt_stations() -- the world position and velocity
// of the belt MATERIAL passing each contact station -- plus the road wheels'
// kinematics from denseKinematics. What it writes is two world-frame forces
// per station (fext after the bodies' slots): the ELASTIC parts, which the
// generated code maps through the Eulerian station's partial velocities, and
// the dampers and friction, which it maps through the material's -- see
// gen_belt_kane.h for why a contact potential must not see the flow -- plus
// the equal and opposite reaction on each road wheel (its ordinary fext
// slot). The step is
//
//     denseKinematics( mdl, q, qd, Xa, v );
//     fwd_dyn_belt_stations( q, qd, pos, vel );
//     beltContactFext( mdl, bp, gp, Xa, v, pos, vel, fext, &stats );
//     fwd_dyn_crba( q, qd, tau, fext, act, qdd );
//
// STATIONS ARE EULERIAN. They sit at fixed places along the lower run, in the
// hull's frame, while the belt flows through them -- so a road wheel stays
// over the same few stations however far the vehicle drives, and there is no
// shoe joint for it to fall into. That is the per-shoe face law's convex-bend
// hole gone by construction, not by a better partition of unity.
//
// THE LAWS are point laws at each station, weighted by the station's share of
// belt length so that per-length stiffness matches the shoe band's:
//
//   ground  gndPointForceA (ground_contact.h), unchanged, on the PIN LINE
//           against the terrain offset outward by the pad depth -- each point
//           is moved toward the terrain by that depth along the terrain normal
//           first. Four corner-equivalents per pitch of belt, the shoe band's
//           own unit, so the ground's kn, mEff and mImpulse mean what they mean
//           there. Regularized friction only: anchored friction stores where a
//           MATERIAL point stuck, and a station is not one.
//
//           SAMPLED ALONG THE CHORDS BETWEEN STATIONS, not at the stations.
//           A point pushed against an offset terrain is a bead of the pad's
//           depth, and stations are a string of them 8 to 13 cm apart: a
//           step's lip pokes between two beads, the lower one meets the
//           vertical FACE, and its normal force is horizontal -- straight
//           against the drive, with no lift in it. m113_ale stalled on a
//           0.3 m step that way at twice the torque the shoe band needs, one
//           station pressed 2 mm into the face carrying the whole tractive
//           effort. So the ground law runs at samples no more than hSub apart
//           on each chord (position and material velocity interpolated
//           linearly, the force shared between the chord's two stations by
//           the same weights), which makes the belt a capsule chain: the lip
//           rides a straight edge and its normal turns smoothly. The samples
//           are linear in the station positions, so their potential is still
//           a potential in the generated code's coordinates. It is the shoe
//           band's pad grid (--pad 9 2 on the same step) for the same reason.
//   wheel   the pin line against the wheel's circle grown by the running
//           face's offset, in the wheel's plane: penetration delta along the
//           radius, f = k delta + c ramp(delta) delta_dot, k = kn * ds/pitch
//           (the band's face stiffness per shoe, spread per length), and
//           regularized, semi-implicit friction on the slip between belt
//           material and wheel rim -- which is what spins the wheels up.
//
// Both elastic parts are gradients of a potential in the station position and
// both dampers act on the exact rate of their own gap, so the producer is
// passive for any velocity, as the shoe engines are.

#pragma once
#include <math.h>
#include <string.h>
#include "../model/kinematics.h"
#include "ground_contact.h"

#define BELT_MAX_STA ( 4 * BELT_MAX_NODES * BELT_MAX_BELTS )

typedef struct {
    double zeta;           // wheel-belt damping fraction, against the station's mass
    double gain;           // stiffness scale, for ramped settling (not mu)
    double deltaRamp;      // depth over which the wheel damper fades in
    double vEps;           // friction regularization speed
    double dt;             // the caller's step, for semi-implicit friction (0 = explicit)
    int    enableFriction;
    int    wheelsOnly;     // the ground is somebody else's to compute (soil_contact.h)
    // Per station, from the design pose (beltContactSpacing): the length of
    // belt it stands for. Fixed, so the weights cannot make a force
    // non-conservative by changing with the shape.
    double ds[ BELT_MAX_STA ];
    int    nsta;
    // Ground samples: at most hSub apart along each chord from station s to
    // s + 1 (0 = an eighth of the belt's pitch). seg is that chord's design
    // length and nsub its sample count; both 0 on a belt's last station.
    double hSub;
    double seg[ BELT_MAX_STA ];
    int    nsub[ BELT_MAX_STA ];
} BeltContactParams;

typedef struct {
    double fGround[ 3 ];   // total ground force on the belts, world
    double gWorst;         // deepest ground penetration (pad face)
    int    nGround;        // ground samples carrying load
    double fWheel;         // total wheel-belt normal load
    double dWorst;         // deepest wheel-into-belt penetration
    int    nWheel;         // station-wheel pairs in contact
    // Power of the dissipative parts, W, each <= 0: what the ground's damper
    // and friction take from the belt material, and what the wheel dampers
    // and rim friction take from the belt-wheel pair.
    double pGround, pWheel;
    double uSpring;        // elastic energy in the ground and wheel springs, J
} BeltContactStats;

static void beltContactDefaults( const Model *mdl, BeltContactParams *p ) {
    memset( p, 0, sizeof *p );
    p->zeta = 0.2;
    p->gain = 1.0;
    p->deltaRamp = 1.0e-3;
    p->vEps = 1.0e-2;
    p->dt = 0.0;
    p->enableFriction = 1;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) p->nsta += mdl->belt[ b ].d.nsta;
}

// Station spacing from the stations' design positions (fwd_dyn_belt_stations
// at m->q0): half the distance to each neighbour, half a gap at either end.
static void beltContactSpacing( const Model *mdl, BeltContactParams *p, const double *pos ) {
    int s0 = 0;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) {
        int n = mdl->belt[ b ].d.nsta;
        for ( int s = 0 ; s < n ; s++ ) {
            double ds = 0;
            for ( int nb = -1 ; nb <= 1 ; nb += 2 ) {
                int t = s + nb;
                if ( t < 0 || t >= n ) continue;
                const double *a = pos + 3 * ( s0 + s ), *c = pos + 3 * ( s0 + t );
                ds += 0.5 * sqrt( ( a[0]-c[0] )*( a[0]-c[0] ) + ( a[1]-c[1] )*( a[1]-c[1] ) + ( a[2]-c[2] )*( a[2]-c[2] ) );
            }
            p->ds[ s0 + s ] = ds;
            p->seg[ s0 + s ] = 0;
            p->nsub[ s0 + s ] = 0;
            if ( s + 1 < n ) {
                const double *a = pos + 3 * ( s0 + s ), *c = a + 3;
                double L = sqrt( ( a[0]-c[0] )*( a[0]-c[0] ) + ( a[1]-c[1] )*( a[1]-c[1] ) + ( a[2]-c[2] )*( a[2]-c[2] ) );
                double h = p->hSub > 0 ? p->hSub : mdl->belt[ b ].pitch / 8.0;
                int m = (int)ceil( L / h - 1e-9 );
                p->seg[ s0 + s ] = L;
                p->nsub[ s0 + s ] = m < 1 ? 1 : m;
            }
        }
        s0 += n;
    }
}

// A parking brake for belt b's sprocket, a critically damped spring on its joint
// whose period is 180 steps: stiff, and slow enough to integrate. What hangs on
// that joint is the sprocket and, since a belt does not slip on it, all of the
// belt: 82 kg m^2 of it on m113_ale to the sprocket's 0.9. Sized for the sprocket
// alone the brake wound up 15 mm on a 12% grade and let the vehicle rock for 6 s.
static void beltParkingBrake( const Model *mdl, int b, double dt, double *k, double *c ) {
    const ModelBelt *mb = &mdl->belt[ b ];
    const ModelBody *sb = &mdl->body[ mb->sprBody ];
    const double r = mb->d.end[ mb->d.spr ].r, wn = 2.0 * 3.14159265358979323846 / ( 180.0 * dt );
    const double I = sb->inertia[1] + sb->mass * ( sb->cg[0]*sb->cg[0] + sb->cg[2]*sb->cg[2] ) + mb->mass * r * r;
    *k = I * wn * wn;
    *c = 2.0 * I * wn;
}

// Ground sample j of the chord from station s (an index into the whole station
// list) to s + 1: its pin-line point, its material velocity and the fraction
// lam of the way along. Returns its weight in corner-equivalents.
static double beltGroundSample( const BeltContactParams *bp, double pitch, const double *pos, const double *vel,
                                int s, int j, double p[3], double u[3], double *lam ) {
    const int m = bp->nsub[ s ];
    const double l = ( j + 0.5 ) / m;
    for ( int k = 0 ; k < 3 ; k++ ) {
        p[k] = ( 1.0 - l ) * pos[ 3 * s + k ] + l * pos[ 3 * s + 3 + k ];
        u[k] = ( 1.0 - l ) * vel[ 3 * s + k ] + l * vel[ 3 * s + 3 + k ];
    }
    *lam = l;
    return 4.0 * ( bp->seg[ s ] / m ) / pitch;
}

// A body's origin, rotation (E: body from base) and the world velocity of a
// world point p riding on it.
static void beltBodyPointVel( double X[6][6], const double v[6], const double p[3], double u[3] ) {
    double o[3], w[3], vo[3], r[3];
    xformOrigin( X, o );
    for ( int k = 0 ; k < 3 ; k++ ) {
        w[k]  = X[0][k] * v[0] + X[1][k] * v[1] + X[2][k] * v[2];   // E^T w_body
        vo[k] = X[0][k] * v[3] + X[1][k] * v[4] + X[2][k] * v[5];   // E^T v_body (at the origin)
        r[k]  = p[k] - o[k];
    }
    u[0] = vo[0] + w[1] * r[2] - w[2] * r[1];
    u[1] = vo[1] + w[2] * r[0] - w[0] * r[2];
    u[2] = vo[2] + w[0] * r[1] - w[1] * r[0];
}

static void beltAddBodyForce( double *fext, int body, const double p[3], const double f[3] ) {
    double *F = fext + 6 * body;
    F[0] += p[1] * f[2] - p[2] * f[1];
    F[1] += p[2] * f[0] - p[0] * f[2];
    F[2] += p[0] * f[1] - p[1] * f[0];
    F[3] += f[0];
    F[4] += f[1];
    F[5] += f[2];
}

// Adds every belt contact force to fext: station slots (after the bodies')
// and the road wheels' slots. Does not clear fext -- the caller owns it.
static void beltContactFext( const Model *mdl, const BeltContactParams *bp, const GroundContactParams *gp,
                             double Xa[][6][6], double v[][6], const double *pos, const double *vel,
                             double *fext, BeltContactStats *st ) {
    BeltContactStats S;
    memset( &S, 0, sizeof S );
    double *fsta = fext + 6 * mdl->nbod;
    int s0 = 0;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) {
        const ModelBelt *mb = &mdl->belt[ b ];
        const int n = mb->d.nsta;
        const double hPad = -mb->padZ;                      // pad face below the pin line
        const double hRun = mb->padZ + mb->thickness;       // running face above it

        // --- ground: samples along the chords between stations -------------
        // A chord is skipped when neither end is near enough for any point of
        // it to touch: d is 1-Lipschitz, and no sample is more than half the
        // chord from the nearer end.
        if ( mb->hasPad && mdl->ground.has && !bp->wheelsOnly ) {
            double dPrev = 1e30, nrm[3];
            for ( int s = 0 ; s < n ; s++ ) {
                const double *p0 = pos + 3 * ( s0 + s );
                double dHere = 1e30;
                if ( !terrainSdf( &mdl->ground.terrain, p0, &dHere, nrm ) ) dHere = 1e30;
                if ( s > 0 ) {
                    const int sg = s0 + s - 1;
                    const double *pa = p0 - 3;
                    double chord = sqrt( ( p0[0]-pa[0] )*( p0[0]-pa[0] ) + ( p0[1]-pa[1] )*( p0[1]-pa[1] )
                                       + ( p0[2]-pa[2] )*( p0[2]-pa[2] ) );
                    if ( fmin( dPrev, dHere ) - 0.5 * chord < hPad ) {
                        double *f = fsta + 6 * sg;         // this station's two slots, then the next one's
                        for ( int j = 0 ; j < bp->nsub[ sg ] ; j++ ) {
                            double p[3], u[3], lam, d;
                            double w = beltGroundSample( bp, mb->pitch, pos, vel, sg, j, p, u, &lam );
                            if ( !terrainSdf( &mdl->ground.terrain, p, &d, nrm ) || d >= hPad ) continue;
                            GndPointForce g;
                            memset( &g, 0, sizeof g );
                            if ( !gndPointLawA( gp, &mdl->ground, hPad - d, nrm, p, u, w, NULL, &g ) ) continue;
                            for ( int k = 0 ; k < 3 ; k++ ) {
                                double fe = g.fElast[k], fd = g.f[k] - g.fElast[k];
                                f[k]      += ( 1.0 - lam ) * fe;
                                f[3 + k]  += ( 1.0 - lam ) * fd;
                                f[6 + k]  += lam * fe;
                                f[9 + k]  += lam * fd;
                                S.fGround[k] += g.f[k];
                                S.pGround += fd * u[k];
                            }
                            S.uSpring += 0.5 * g.g * ( g.fElast[0]*nrm[0] + g.fElast[1]*nrm[1] + g.fElast[2]*nrm[2] );
                            if ( g.g > S.gWorst ) S.gWorst = g.g;
                            if ( g.fN > 0 ) S.nGround++;
                        }
                    }
                }
                dPrev = dHere;
            }
        }

        for ( int s = 0 ; s < n ; s++ ) {
            const double *p = pos + 3 * ( s0 + s ), *u = vel + 3 * ( s0 + s );
            double *f = fsta + 6 * ( s0 + s );         // [0..2] elastic, [3..5] dissipative
            const double ds = bp->ds[ s0 + s ];
            const double mSta = mb->d.rho * ds;

            // --- road wheels ----------------------------------------------
            for ( int w = 0 ; w < mb->nwheel ; w++ ) {
                int wb = mb->wheel[ w ];
                double c[3], a[3], r[3];
                xformOrigin( Xa[ wb ], c );
                for ( int k = 0 ; k < 3 ; k++ ) { a[k] = Xa[ wb ][1][k]; r[k] = p[k] - c[k]; }   // axle: body y
                double ra = r[0]*a[0] + r[1]*a[1] + r[2]*a[2];
                if ( fabs( ra ) > 0.5 * mb->padWid + 0.1 ) continue;      // not this side's belt
                for ( int k = 0 ; k < 3 ; k++ ) r[k] -= ra * a[k];
                double dist = sqrt( r[0]*r[0] + r[1]*r[1] + r[2]*r[2] );
                double delta = mb->wheelR[ w ] + hRun - dist;
                if ( delta <= 0 || dist < 1e-9 ) continue;
                double nr[3] = { r[0] / dist, r[1] / dist, r[2] / dist };   // outward from the wheel

                // The wheel's rim point under the station, and the slip.
                double uw[3], ur[3];
                beltBodyPointVel( Xa[ wb ], v[ wb ], p, uw );
                for ( int k = 0 ; k < 3 ; k++ ) ur[k] = u[k] - uw[k];
                double urn = ur[0]*nr[0] + ur[1]*nr[1] + ur[2]*nr[2];

                double k_ = bp->gain * mb->kn * ds / mb->pitch;
                double cd = 2.0 * bp->zeta * sqrt( k_ * mSta );
                double ramp = delta < bp->deltaRamp ? delta / bp->deltaRamp : 1.0;
                double fn = k_ * delta - cd * ramp * urn;   // delta_dot = -(u_rel . n)
                if ( fn < 0 ) fn = 0;
                double ff[3];
                for ( int k = 0 ; k < 3 ; k++ ) ff[k] = fn * nr[k];
                if ( bp->enableFriction && mb->mu > 0 && fn > 0 ) {
                    double ut[3];
                    for ( int k = 0 ; k < 3 ; k++ ) ut[k] = ur[k] - urn * nr[k];
                    double sp = sqrt( ut[0]*ut[0] + ut[1]*ut[1] + ut[2]*ut[2] );
                    double kt = gndFricScale( mb->mu * fn, sp, bp->vEps, bp->dt, mSta );
                    for ( int k = 0 ; k < 3 ; k++ ) ff[k] -= kt * ut[k];
                }
                double fr[3] = { -ff[0], -ff[1], -ff[2] };
                for ( int k = 0 ; k < 3 ; k++ ) {
                    double fe = k_ * delta * nr[k];          // the elastic part
                    f[k]     += fe;
                    f[3 + k] += ff[k] - fe;
                    S.pWheel += ( ff[k] - fe ) * ur[k];
                }
                beltAddBodyForce( fext, wb, p, fr );
                S.fWheel += fn;
                S.uSpring += 0.5 * k_ * delta * delta;
                if ( delta > S.dWorst ) S.dWorst = delta;
                S.nWheel++;
            }
        }
        s0 += n;
    }
    if ( st ) *st = S;
}
