// Trajectory harness for models with ALE belts: settle on the model's ground,
// and optionally drive onto a course.
//
//     belt_sim_<model>.exe <model.mech> [--time <s>] [--ground <file>] [--drive <N.m>] [--dt <s>]
//                          [--reach <m>] [--print <s>] [--audit] [--contacts] [--hsub <m>]
//
// With no options it is a GATE (build.bat runs it): 3 s of settling on the
// model's own ground, then the settled ground load must carry the vehicle's
// weight to 1%, nothing may sink through anything, nothing may go NaN, and the
// unpowered hull must STAY PUT -- under 1 cm of travel over the last 2 s. That
// last one is the energy check this harness can make without the belt's kinetic
// energy: a contact force that does work it was never paid for drives the
// vehicle, and the first version of the station mapping did exactly that (see
// gen_belt_kane.h on why a contact potential must not see the flow).
// With --drive it is a run: the torque goes on every belt's sprocket (positive
// drives the vehicle toward +x), and the hull's progress is printed every
// --print seconds. --reach makes a run a gate too: the hull must get that far
// forward. --contacts lists the first belt's ground contacts at the end, and
// --hsub overrides the ground sample spacing (belt_contact.h).
//
// THE ENERGY LEDGER, on every run. What went in -- the drive's work, less what
// the ground, the wheel faces and the model's own dampers took -- against what
// the system holds: the tree's energy (simEnergy), the belts' (estimated from
// the station export, see beltEnergyEstimate) and the contact springs'. The
// difference is printed as 'unaccounted' and must stay under 1% of the energy
// that moved, or the run FAILS. It is the check that found why m113_ale stalled
// on a 0.3 m step: the pad offset was applied by evaluating the terrain at the
// point moved in by the pad depth, which past the lip's fillet is not the
// gradient of anything, and 15 kJ of the drive's 52 kJ went nowhere. --audit
// prints the ledger with every progress line.
//
// Kept apart from src/sim/main.c deliberately. That harness is the shoe band's,
// and most of what it checks -- pin penetration, pad anchors, the 15-degree
// parked hold -- has no meaning for a belt; threading belts through it would
// have meant a belt branch in nearly every one of its runs.
//
// THE STEP is src/sim/main.c's track loop: drift a half step, forces at the
// midpoint position and the current velocity, kick, drift. Second order in
// position, first order in velocity -- the velocity predictor injects energy
// through stiff dissipative contact, see the README's "Second-order stepping".
//
// dt by accuracy, 90 samples per contact period, the band's rule, with a
// shoe's worth of belt (rho * pitch) as the mass against each spring: four
// ground corner-equivalents, and the road-wheel face stiffness.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>
#include "integrate.h"
#include "../contact/belt_contact.h"

void fwd_dyn_crba( double *q, double *qd, double *tau, double *fext, double *act, double *out_qdd );
extern const int fwd_dyn_crba_nbod, fwd_dyn_crba_nq, fwd_dyn_crba_nv, fwd_dyn_crba_nact;
extern const int fwd_dyn_belt_nsta;
void fwd_dyn_belt_stations( double *q, double *qd, double *pos, double *vel );

static Model mdl;
static double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ], qdd[ MODEL_MAX_V ], tau[ MODEL_MAX_V ], act[ MODEL_MAX_ELEM ];
static double fext[ 6 * MODEL_MAX_BODIES + 6 * BELT_MAX_STA ];
static double pos[ 3 * BELT_MAX_STA ], vel[ 3 * BELT_MAX_STA ];
static double Xa[ MODEL_MAX_BODIES ][6][6], vb[ MODEL_MAX_BODIES ][6];

// Hull pitch about y, from its quaternion (positive = nose up toward +x... i.e.
// a rotation about +y lowers +x, so nose-up is negative; reported as the
// physical nose-up angle).
static double hullPitchDeg( const double *Q ) {
    double R[3][3];
    quatToR( Q, R );
    return atan2( R[2][0], R[0][0] ) * 180.0 / M_PI;
}

// The belts' own mechanical energy, ESTIMATED from the station export: the
// material's kinetic energy and gravity potential on the chords between
// stations, and the upper run -- which has no stations -- as the straight line
// from the last station to the first, its material speed the mean of theirs.
// No rotary inertia. Good to a few percent of the belt's share, which is all
// an audit of where the drive's work went needs; the exact T and V live in
// src/belt/belt_ref.hpp, in C++.
static double beltEnergyEstimate( const Model *m, const double *pos, const double *vel ) {
    double e = 0;
    int s0 = 0;
    for ( int b = 0 ; b < m->nbelt ; b++ ) {
        const int n = m->belt[ b ].d.nsta;
        const double rho = m->belt[ b ].d.rho;
        for ( int s = 0 ; s < n ; s++ ) {
            const double *a = pos + 3 * ( s0 + s ), *c = pos + 3 * ( s0 + ( s + 1 ) % n );
            const double *ua = vel + 3 * ( s0 + s ), *uc = vel + 3 * ( s0 + ( s + 1 ) % n );
            double L = 0, v2 = 0, gp = 0;
            for ( int k = 0 ; k < 3 ; k++ ) {
                L  += ( c[k] - a[k] ) * ( c[k] - a[k] );
                v2 += 0.5 * ( ua[k]*ua[k] + uc[k]*uc[k] );
                gp += 0.5 * ( a[k] + c[k] ) * m->gravity[k];
            }
            L = sqrt( L );
            e += rho * L * ( 0.5 * v2 - gp );
        }
        s0 += n;
    }
    return e;
}

// Power the model's own dampers take, W (>= 0): c * rate^2 on every element,
// a TSDA's rate by differencing its length against the last call's.
static double elementDamping( const Model *m, const double *qd_, double Xa_[][6][6], double *lenPrev, double dt, int first ) {
    double pw = 0;
    for ( int e = 0 ; e < m->nelem ; e++ ) {
        const ModelElem *el = &m->elem[ e ];
        if ( el->type == ELEM_TSDA ) {
            double p1[3], p2[3];
            simPoiWorld( &m->poi[ el->poi1 ], Xa_, p1 );
            simPoiWorld( &m->poi[ el->poi2 ], Xa_, p2 );
            double l = sqrt( ( p2[0]-p1[0] )*( p2[0]-p1[0] ) + ( p2[1]-p1[1] )*( p2[1]-p1[1] ) + ( p2[2]-p1[2] )*( p2[2]-p1[2] ) );
            double r = first ? 0 : ( l - lenPrev[ e ] ) / dt;
            lenPrev[ e ] = l;
            pw += el->c * r * r;
        } else {
            double r = qd_[ m->vidx[ el->joint ] ];
            pw += el->c * r * r;
        }
    }
    return pw;
}

int main( int argc, char **argv ) {
    if ( argc < 2 ) {
        fprintf( stderr, "usage: belt_sim <model.mech> [--time <s>] [--ground <file>] [--drive <N.m>] [--dt <s>]\n"
                         "                [--reach <m>] [--print <s>] [--audit] [--contacts] [--hsub <m>]\n" );
        return 1;
    }
    const char *path = argv[ 1 ], *groundPath = 0;
    double tEnd = 3.0, drive = 0.0, dtOverride = 0.0, hSub = 0.0, tPrint = 0.5, reach = -1e30;
    int gate = 1, dumpSta = 0, audit = 0;
    for ( int i = 2 ; i < argc ; i++ ) {
        if      ( !strcmp( argv[i], "--time" )   && i + 1 < argc ) { tEnd = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--ground" ) && i + 1 < argc ) { groundPath = argv[ ++i ]; gate = 0; }
        else if ( !strcmp( argv[i], "--drive" )  && i + 1 < argc ) { drive = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--dt" )     && i + 1 < argc ) { dtOverride = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--contacts" ) ) { dumpSta = 1; }
        else if ( !strcmp( argv[i], "--audit" ) ) { audit = 1; }
        else if ( !strcmp( argv[i], "--reach" )  && i + 1 < argc ) { reach = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--print" )  && i + 1 < argc ) { tPrint = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--hsub" )   && i + 1 < argc ) { hSub = atof( argv[ ++i ] ); }
        else { fprintf( stderr, "belt_sim: unknown option '%s'\n", argv[i] ); return 1; }
    }

    char err[ 256 ];
    if ( modelLoad( path, &mdl, err, sizeof err ) ) {
        fprintf( stderr, "belt_sim: %s\n", err );
        return 1;
    }
    if ( fwd_dyn_crba_nbod != mdl.nbod || fwd_dyn_crba_nq != mdl.nq || fwd_dyn_crba_nv != mdl.nv
      || fwd_dyn_crba_nact != mdl.nact || mdl.nbelt == 0 ) {
        fprintf( stderr, "belt_sim: generated code does not match %s, or it has no ale belt\n", path );
        return 1;
    }
    if ( groundPath ) {
        static ModelGround g;
        if ( modelLoadGround( groundPath, &g, err, sizeof err ) ) {
            fprintf( stderr, "belt_sim: %s\n", err );
            return 1;
        }
        // The same merge as src/sim/main.c: a course's kn and mu where it gives
        // them, the model's own otherwise (a course without 'mu' reads < 0).
        mdl.ground.has = 1;
        mdl.ground.terrain = g.terrain;
        if ( g.kn > 0 ) mdl.ground.kn = g.kn;
        if ( g.mu >= 0 ) mdl.ground.mu = g.mu;
        else if ( mdl.ground.mu <= 0 ) mdl.ground.mu = 0.8;
        if ( mdl.ground.kn <= 0 ) {
            fprintf( stderr, "belt_sim: %s gives no 'kn' and the model has no ground of its own\n", groundPath );
            return 1;
        }
    }

    if ( groundContactCheckModel( &mdl, err, sizeof err ) ) {
        fprintf( stderr, "belt_sim: %s\n", err );
        return 1;
    }

    for ( int k = 0 ; k < mdl.nq ; k++ ) q[k] = mdl.q0[k];
    memset( qd, 0, sizeof qd );
    memset( tau, 0, sizeof tau );
    memset( act, 0, sizeof act );

    GroundContactParams gp;
    groundContactDefaults( &mdl, &gp );
    BeltContactParams bp;
    beltContactDefaults( &mdl, &bp );
    if ( bp.nsta != fwd_dyn_belt_nsta ) {
        fprintf( stderr, "belt_sim: %d stations in the model, %d in the generated code\n", bp.nsta, fwd_dyn_belt_nsta );
        return 1;
    }
    bp.hSub = hSub;
    fwd_dyn_belt_stations( q, qd, pos, vel );
    beltContactSpacing( &mdl, &bp, pos );

    // Weight, and the step.
    double mTotal = 0, gMag = 0;
    for ( int i = 0 ; i < mdl.nbod ; i++ ) mTotal += mdl.body[ i ].mass;
    for ( int b = 0 ; b < mdl.nbelt ; b++ ) mTotal += mdl.belt[ b ].mass;
    for ( int k = 0 ; k < 3 ; k++ ) gMag += mdl.gravity[k] * mdl.gravity[k];
    gMag = sqrt( gMag );
    const double W = mTotal * gMag, N = 90.0;
    double dtG = 1e30, dtW = 1e30;
    for ( int b = 0 ; b < mdl.nbelt ; b++ ) {
        const ModelBelt *mb = &mdl.belt[ b ];
        double mShoe = mb->d.rho * mb->pitch;
        if ( mdl.ground.has && mb->hasPad ) dtG = fmin( dtG, 2.0 * M_PI * sqrt( mShoe / ( 4.0 * mdl.ground.kn ) ) / N );
        if ( mb->nwheel > 0 ) dtW = fmin( dtW, 2.0 * M_PI * sqrt( mShoe / mb->kn ) / N );
    }
    double dt = dtOverride > 0 ? dtOverride : fmin( dtG, dtW );
    gp.dt = bp.dt = dt;
    printf( "belt_sim: %s: %d belt(s), nv %d (%d tree + %d node), %d stations, mass %.1f kg; "
            "dt %.3e s (ground %.2e, wheels %.2e)%s\n", path, mdl.nbelt, mdl.nv, mdl.nvTree,
            mdl.nv - mdl.nvTree, bp.nsta, mTotal, dt, dtG, dtW, dtOverride > 0 ? " [override]" : "" );

    // Drive torque on every sprocket.
    for ( int b = 0 ; b < mdl.nbelt ; b++ ) tau[ mdl.belt[ b ].d.sprVi ] = drive;
    const int hullQi = mdl.belt[ 0 ].d.rootQi;
    const double x0 = q[ hullQi + 4 ], z0 = q[ hullQi + 6 ];

    const int nsteps = (int)( tEnd / dt + 0.5 );
    const int every = (int)( tPrint / dt + 0.5 );
    const int nf = 6 * mdl.nbod + 6 * bp.nsta;
    BeltContactStats st;
    double fzSum = 0, gWorst = 0, dWorst = 0, zMax = -1e30, xMax = -1e30, xLate = 0;
    // The ledger's starting point: the energies at the initial state, with the
    // contact springs' taken from one force evaluation there.
    double wDrive = 0, wGround = 0, wWheel = 0, wElem = 0;
    double eTree = 0, eBelt = 0, eSpring = 0, unacc = 0;
    static double lenPrev[ MODEL_MAX_ELEM ];
    denseKinematics( &mdl, q, qd, Xa, vb );
    fwd_dyn_belt_stations( q, qd, pos, vel );
    memset( fext, 0, nf * sizeof *fext );
    beltContactFext( &mdl, &bp, &gp, Xa, vb, pos, vel, fext, &st );
    const double eTree0 = simEnergy( &mdl, q, qd ), eBelt0 = beltEnergyEstimate( &mdl, pos, vel ), eSpring0 = st.uSpring;
    int fzN = 0, bad = 0;
    LARGE_INTEGER fq, t0, t1;
    QueryPerformanceFrequency( &fq );
    QueryPerformanceCounter( &t0 );
    for ( int s = 1 ; s <= nsteps ; s++ ) {
        simDrift( &mdl, q, qd, 0.5 * dt );
        denseKinematics( &mdl, q, qd, Xa, vb );
        fwd_dyn_belt_stations( q, qd, pos, vel );
        memset( fext, 0, nf * sizeof *fext );
        beltContactFext( &mdl, &bp, &gp, Xa, vb, pos, vel, fext, &st );
        fwd_dyn_crba( q, qd, tau, fext, act, qdd );
        for ( int b = 0 ; b < mdl.nbelt ; b++ ) wDrive += dt * drive * ( qd[ mdl.belt[ b ].d.sprVi ] + 0.5 * dt * qdd[ mdl.belt[ b ].d.sprVi ] );
        wGround += dt * st.pGround;
        wWheel  += dt * st.pWheel;
        wElem   -= dt * elementDamping( &mdl, qd, Xa, lenPrev, dt, s == 1 );
        simKick( &mdl, qd, qdd, dt );
        simDrift( &mdl, q, qd, 0.5 * dt );

        double t = s * dt;
        for ( int k = 0 ; k < mdl.nv ; k++ ) if ( !( qd[k] == qd[k] ) ) bad = 1;
        if ( bad ) { printf( "belt_sim: NaN at t = %.4f s\n", t ); break; }
        if ( st.gWorst > gWorst ) gWorst = st.gWorst;
        if ( st.dWorst > dWorst ) dWorst = st.dWorst;
        if ( q[ hullQi + 6 ] > zMax ) zMax = q[ hullQi + 6 ];
        if ( q[ hullQi + 4 ] > xMax ) xMax = q[ hullQi + 4 ];
        if ( t > tEnd - 1.0 ) { fzSum += st.fGround[ 2 ]; fzN++; }
        if ( s == (int)( ( tEnd - 2.0 ) / dt + 0.5 ) ) xLate = q[ hullQi + 4 ];
        if ( s % every == 0 || s == nsteps ) {
            double wmin = 1e30, wmax = -1e30;
            for ( int k = mdl.nqTree ; k < mdl.nq ; k++ ) { wmin = fmin( wmin, q[k] ); wmax = fmax( wmax, q[k] ); }
            printf( "  t %5.2f  hull x %+8.4f z %+8.4f pitch %+6.2f deg  vx %+6.3f  sprocket %+7.2f rad/s  "
                    "ground %6.4f W on %3d pts  wheels %8.0f N  pad %5.1f mm  wheel %5.1f mm  nodes [%+.3f, %+.3f]\n",
                    t, q[ hullQi + 4 ] - x0, q[ hullQi + 6 ] - z0, hullPitchDeg( q + hullQi ), qd[ mdl.belt[ 0 ].d.rootVi + 3 ],
                    qd[ mdl.belt[ 0 ].d.sprVi ], st.fGround[ 2 ] / W, st.nGround, st.fWheel,
                    1e3 * st.gWorst, 1e3 * st.dWorst, wmin, wmax );
            // The ledger, at the state just reached. The springs' energy is the
            // last force evaluation's, half a step behind.
            fwd_dyn_belt_stations( q, qd, pos, vel );
            eTree   = simEnergy( &mdl, q, qd ) - eTree0;
            eBelt   = beltEnergyEstimate( &mdl, pos, vel ) - eBelt0;
            eSpring = st.uSpring - eSpring0;
            unacc   = wDrive + wGround + wWheel + wElem - eTree - eBelt - eSpring;
            if ( audit )
                printf( "           in: drive %+9.0f ground %+8.0f wheels %+8.0f dampers %+8.0f J   held: tree %+9.0f belts %+8.0f "
                        "springs %+6.0f J   unaccounted %+7.0f J\n",
                        wDrive, wGround, wWheel, wElem, eTree, eBelt, eSpring, unacc );
        }
    }
    QueryPerformanceCounter( &t1 );
    double us = 1e6 * (double)( t1.QuadPart - t0.QuadPart ) / fq.QuadPart / nsteps;
    printf( "belt_sim: %.1f us/step, %.2fx real time (dt %.3e s)\n", us, dt * 1e6 / us, dt );
    printf( "belt_sim: hull rose %.4f m at most, went %.3f m forward at most; deepest pad %.1f mm, deepest wheel %.1f mm\n",
            zMax - z0, xMax - x0, 1e3 * gWorst, 1e3 * dWorst );
    const double moved = fabs( wDrive ) + fabs( wGround ) + fabs( wWheel ) + fabs( wElem );
    printf( "belt_sim: energy: drive %+.0f J, ground %+.0f, wheel faces %+.0f, dampers %+.0f; held by tree %+.0f, belts %+.0f, "
            "contact springs %+.0f; unaccounted %+.0f J (%.2f%% of the %.0f J that moved)\n",
            wDrive, wGround, wWheel, wElem, eTree, eBelt, eSpring, unacc, moved > 0 ? 100.0 * fabs( unacc ) / moved : 0.0, moved );
    const int ledgerOk = fabs( unacc ) <= 0.01 * moved + 1.0;
    const int reachOk = xMax - x0 >= reach;
    if ( dumpSta ) {
        // The last step's ground contacts on the first belt, recomputed without
        // the wheels' share of the station slots.
        const ModelBelt *mb = &mdl.belt[ 0 ];
        const double hPad = -mb->padZ;
        printf( "belt_sim: belt 0 ground contacts at the end (station.sample, x, z, normal, depth mm, elastic fx fz, other fx fz):\n" );
        for ( int s2 = 0 ; s2 + 1 < mb->d.nsta ; s2++ ) {
            for ( int j = 0 ; j < bp.nsub[ s2 ] ; j++ ) {
                double p[3], u[3], lam, d, nrm[3];
                double w = beltGroundSample( &bp, mb->pitch, pos, vel, s2, j, p, u, &lam );
                if ( !terrainSdf( &mdl.ground.terrain, p, &d, nrm ) || d >= hPad ) continue;
                GndPointForce g;
                memset( &g, 0, sizeof g );
                if ( !gndPointLawA( &gp, &mdl.ground, hPad - d, nrm, p, u, w, NULL, &g ) ) continue;
                printf( "    %3d.%02d  x %+8.4f z %+8.4f  n (%+.3f, %+.3f)  %6.2f mm  elastic %+9.0f %+9.0f  other %+9.0f %+9.0f  u (%+.3f, %+.3f)\n",
                        s2, j, p[0], p[2], nrm[0], nrm[2], 1e3 * g.g, g.fElast[0], g.fElast[2],
                        g.f[0] - g.fElast[0], g.f[2] - g.fElast[2], u[0], u[2] );
            }
        }
    }
    if ( !gate ) {
        int ok = !bad && ledgerOk && reachOk;
        if ( !ledgerOk ) printf( "belt_sim: the energy ledger does not close\n" );
        if ( !reachOk ) printf( "belt_sim: the hull was to reach %.2f m\n", reach );
        printf( "belt_sim: %s\n", ok ? "PASS" : "FAIL" );
        return ok ? 0 : 1;
    }

    double fz = fzN ? fzSum / fzN : 0;
    printf( "belt_sim: settled ground load over the last 1 s %.4e N vs weight %.4e N (%.2f%% off)\n",
            fz, W, 100.0 * ( fz / W - 1.0 ) );
    double drift = fabs( q[ hullQi + 4 ] - xLate );
    printf( "belt_sim: unpowered hull travelled %.2f mm over the last 2 s\n", 1e3 * drift );
    int ok = !bad && fabs( fz / W - 1.0 ) < 0.01 && gWorst < 0.05 && dWorst < 0.05 && drift < 0.01 && ledgerOk;
    printf( "belt_sim: %s\n", ok ? "PASS" : "FAIL" );
    return ok ? 0 : 1;
}
