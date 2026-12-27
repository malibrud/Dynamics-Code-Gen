// Trajectory harness for models with ALE belts: settle on the model's ground,
// and optionally drive onto a course.
//
//     belt_sim_<model>.exe <model.mech> [--time <s>] [--ground <file>] [--drive <N.m>] [--dt <s>]
//                          [--reach <m>] [--print <s>] [--audit] [--contacts] [--hsub <m>]
//                          [--cells <m>] [--steer <N.m>] [--slope <deg>] [--brake]
//                          [--passes <n>] [--match-ruts <file>]
//                          [--slip <percent>] [--vt <m/s>] [--match-pull <file>] [--pull-limit <percent>] [--keep-shear]
//                          [--save-path <file>]
//
// With no options it is a GATE (build.bat runs it), of up to four runs. The
// first is 3 s of settling on the model's own ground, then the settled ground
// load must carry the vehicle's weight to 1%, nothing may sink through
// anything, nothing may go NaN, and the unpowered hull must STAY PUT -- under 1 cm of travel over the last 2 s. That
// last one is the energy check this harness can make without the belt's kinetic
// energy: a contact force that does work it was never paid for drives the
// vehicle, and the first version of the station mapping did exactly that (see
// gen_belt_kane.h on why a contact potential must not see the flow).
//
// The other three are on SOIL CELLS (../contact/soil_contact.h), rigid ones, of
// the same plane at the same stiffness per area:
//   - the same settle, held to the same gates, with the ride height within
//     1 mm of the first run's: cells are a different way to sample the ground,
//     not different ground;
//   - parked on 15 degrees with the sprockets braked. Pads under a belt cannot
//     do this at all: their friction has to be stateless, since a belt flows
//     through its stations, and stateless friction creeps. A cell stays put,
//     so it can remember where it was stuck;
//   - with two belts, a turn, which sweeps cells in and out through the belts'
//     side edges: the energy ledger must close through it.
//
// With any of --time, --ground, --drive, --steer, --slope, --brake or --cells it
// is one run instead.
// --cells picks soil cells of that size for the ground (a 'heightfield' ground
// has nothing else, and gets 5 cm ones without being asked).
// --drive puts a torque on every belt's sprocket (positive drives the vehicle
// toward +x), --steer adds that much more on the right and takes it off on the
// left, which turns the hull left, and the hull's progress is printed every
// --print seconds. --reach makes a run a gate too: the hull must get that far
// forward. --contacts lists the first belt's ground contacts at the end, and
// --hsub overrides the ground sample spacing (belt_contact.h).
//
// GROUND WITH 'soil' IN IT yields and keeps its ruts, so such a run starts at
// first touch: the hull is moved vertically until the belts just meet the ground,
// ruts included, since starting any deeper would stamp a rut nothing drove. Three
// more gates apply to it:
//   - the compaction work the vehicle paid for must be what the ground's own
//     account of its ruts adds up to (soil_contact.h), to 2%;
//   - with --passes n it goes again, from the same place over the same ground. On
//     the stretch the first pass covered end to end, the second must do under 40%
//     of its compaction work, and each one after less than the one before. Not
//     nothing: a wheel rolling through ground that stays down stands on its
//     leading half only, so every wheel, the next vehicle's too, finds the rut a
//     little too shallow for its load. tools/track_strip.py, which has no vehicle
//     in it, expects 25 to 35% of a belt and 23 to 31% of shoes;
//   - with --match-ruts the first pass's mean rut depth must be within 10% of the
//     shoe band's, as sim_<model>.exe --save-ruts left it. It takes the belt's
//     bending stiffness, nodes at the wheels and the shear's lever arm, all three
//     (docs/soil-contact-plan.md, stage 3).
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
#include "tilt.h"
#include "drawbar.h"
#include "../contact/belt_contact.h"
#include "../contact/soil_contact.h"

void fwd_dyn_crba( double *q, double *qd, double *tau, double *fext, double *act, double *out_qdd );
extern const int fwd_dyn_crba_nbod, fwd_dyn_crba_nq, fwd_dyn_crba_nv, fwd_dyn_crba_nact;
extern const int fwd_dyn_belt_nsta;
void fwd_dyn_belt_stations( double *q, double *qd, double *pos, double *vel );
double fwd_dyn_belt_bend( double *q );

static Model mdl, model0;             // the one being run, and as loaded
static SoilContact soil;
static const char *path;
static int keepShear;                 // --keep-shear: see SoilColumn::keep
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

// What one run is asked to do, and what it found.
typedef struct {
    double tEnd, drive, steer, dt, hSub, tPrint, reach;
    double cells;            // soil cell size, m; 0 = the pad engine
    double slopeDeg;         // everything tilted by this
    int    brake, audit, dump;
    int    again;            // keep the ground as the last run left it
    int    more;             // another run on this ground follows
    int    tow;              // hold the sprockets at vt and the hull at ( 1 - slip ) vt (drawbar.h)
    double slip, vt;
    const char *matchPull;
    double pullLimit;                // how far from it the pull may be; 0: DRAWBAR_LIMIT
    const char *savePath;    // the hull's origin after every 100th step, exactly: for src/engine/engine_test.cpp
} BeltRun;

typedef struct {
    int    ok;               // no NaN, ledger closed, reached what it had to
    double fz;               // mean ground load over the last second, of the weight
    double z;                // mean hull height over it, from the design pose
    double drift;            // how far the hull ranged over the last 2 s
    double slip;             // cells: mean slip of the loaded belt over the last second
    double yaw, deep, edge;
    double x0, x1;           // soil: the stretch the belts have passed over end to end
} BeltResult;

// SOIL FORCES INTO THE GENERATED CODE'S SLOTS, at the state a run ended in.
// With friction off, every ground force is elastic, so along any motion of the
// model's coordinates its power must be minus the rate of the energy the
// ground holds: the stations' forces on the stations' own motion, plus the
// hull's couple on the hull's turning. And everything written must add up to
// the wrench the cells say they gave.
static int checkSoilMap( const GroundContactParams *gp0 ) {
    static double q1[ MODEL_MAX_Q ], v1[ MODEL_MAX_V ], p1[2][ 3 * BELT_MAX_STA ];
    GroundContactParams gp = *gp0;
    const double mu = mdl.ground.mu, h = 1e-7;
    double worst = 0, worstW = 0;
    gp.dt = 0;
    mdl.ground.mu = 0;
    const int nf = 6 * mdl.nbod + 6 * fwd_dyn_belt_nsta;
    for ( int trial = 0 ; trial < 20 ; trial++ ) {
        double e[2], power = 0, gross = 0;
        SoilStats S;
        for ( int k = 0 ; k < mdl.nv ; k++ ) v1[k] = rand() / (double)RAND_MAX - 0.5;
        for ( int sg = 0 ; sg < 2 ; sg++ ) {
            simIntegrateQ( &mdl, q, v1, sg ? -h : h, q1 );
            denseKinematics( &mdl, q1, v1, Xa, vb );
            fwd_dyn_belt_stations( q1, v1, p1[ sg ], vel );
            soilContactBegin( &soil );
            soilAddBelts( &soil, &mdl, &gp, Xa, vb, p1[ sg ], vel );
            e[ sg ] = soilContactEnergy( &soil, 0 );
        }
        denseKinematics( &mdl, q, v1, Xa, vb );
        fwd_dyn_belt_stations( q, v1, pos, vel );
        soilContactBegin( &soil );
        soilAddBelts( &soil, &mdl, &gp, Xa, vb, pos, vel );
        soilContactSolve( &soil, &S );
        memset( fext, 0, nf * sizeof *fext );
        soilApplyBelts( &soil, &mdl, fext );
        // Bristles went when friction did, so the energies above, taken with
        // the last trial's, are frictionless from the second trial on.
        if ( trial == 0 ) continue;

        double F[3] = { 0, 0, 0 }, M[3] = { 0, 0, 0 };
        const double *f = fext + 6 * mdl.nbod;
        for ( int s = 0 ; s < fwd_dyn_belt_nsta ; s++ ) for ( int k = 0 ; k < 3 ; k++ ) {
            const int i = ( k + 1 ) % 3, j = ( k + 2 ) % 3;
            const double w = f[ 6*s + k ] * ( p1[0][ 3*s + k ] - p1[1][ 3*s + k ] ) / ( 2 * h );
            power += w;
            gross += fabs( w );
            F[k] += f[ 6*s + k ] + f[ 6*s + 3 + k ];
            M[k] += pos[ 3*s + i ] * ( f[ 6*s + j ] + f[ 6*s + 3 + j ] ) - pos[ 3*s + j ] * ( f[ 6*s + i ] + f[ 6*s + 3 + i ] );
        }
        int rootSeen = -1;
        for ( int b = 0 ; b < mdl.nbelt ; b++ ) {
            const int root = mdl.belt[ b ].d.root;
            if ( root == rootSeen ) continue;
            rootSeen = root;
            double om[3];
            soilRotToWorld( Xa[ root ], vb[ root ], om );
            for ( int k = 0 ; k < 3 ; k++ ) {
                power += fext[ 6*root + k ] * om[k];
                gross += fabs( fext[ 6*root + k ] * om[k] );
                M[k]  += fext[ 6*root + k ];
            }
        }
        worst = fmax( worst, fabs( ( e[0] - e[1] ) / ( 2 * h ) + power ) / gross );
        const double fz = fabs( S.F[2] );
        for ( int k = 0 ; k < 3 ; k++ ) worstW = fmax( worstW, fmax( fabs( F[k] - S.F[k] ), fabs( M[k] - S.M[k] ) ) / fz );
    }
    mdl.ground.mu = mu;
    const int ok = worst < 1e-4 && worstW < 1e-9;
    printf( "belt_sim: soil forces are the energy's gradient in the model's own coordinates to %.1e, and add up to the cells' wrench to %.1e%s\n",
            worst, worstW, ok ? "" : " -- FAIL" );
    return !ok;
}

static int runBelt( const BeltRun *run, BeltResult *out ) {
    memset( out, 0, sizeof *out );
    mdl = model0;
    for ( int k = 0 ; k < mdl.nq ; k++ ) q[k] = mdl.q0[k];
    memset( qd, 0, sizeof qd );
    memset( tau, 0, sizeof tau );
    memset( act, 0, sizeof act );
    if ( run->slopeDeg != 0 && tiltTrackModel( &mdl, q, run->slopeDeg ) ) return 1;

    const int cells = run->cells > 0;
    static SoilGround soilGround;
    char err[ 512 ];
    if ( cells && !run->again && soilContactOpen( &soil, &soilGround, &mdl, run->cells, err, sizeof err ) ) {
        printf( "belt_sim: FAIL: %s\n", err );
        return 1;
    }

    GroundContactParams gp;
    groundContactDefaults( &mdl, &gp );
    BeltContactParams bp;
    beltContactDefaults( &mdl, &bp );
    if ( bp.nsta != fwd_dyn_belt_nsta ) {
        fprintf( stderr, "belt_sim: %d stations in the model, %d in the generated code\n", bp.nsta, fwd_dyn_belt_nsta );
        return 1;
    }
    bp.hSub = run->hSub;
    bp.wheelsOnly = cells;
    fwd_dyn_belt_stations( q, qd, pos, vel );
    beltContactSpacing( &mdl, &bp, pos );
    const int soft = cells && mdl.ground.nsoil > 0;
    double front0 = 0, x;
    if ( soft ) {
        double raise;
        denseKinematics( &mdl, q, qd, Xa, vb );
        soilContactBegin( &soil );
        soilAddBelts( &soil, &mdl, &gp, Xa, vb, pos, vel );
        if ( soilFirstTouch( &soil, 0.3, &raise, &x, &front0 ) ) {
            printf( "belt_sim: FAIL: no ground within 0.3 m under the belts\n" );
            return 1;
        }
        q[ mdl.belt[ 0 ].d.rootQi + 6 ] += raise;
        printf( "belt_sim: soil: hull moved %+.1f mm to first touch\n", 1e3 * raise );
    }
    soil.keepShear = keepShear;
    const SoilRuts before = soilRutsIn( &soil, -1e9, 1e9, 1 );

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
        const double kn = cells ? soilStiffest( &mdl.ground, mb->pitch, mb->padWid ) : mdl.ground.kn;
        if ( mdl.ground.has && mb->hasPad ) dtG = fmin( dtG, 2.0 * M_PI * sqrt( mShoe / ( 4.0 * kn ) ) / N );
        if ( mb->nwheel > 0 ) dtW = fmin( dtW, 2.0 * M_PI * sqrt( mShoe / mb->kn ) / N );
    }
    double dt = run->dt > 0 ? run->dt : fmin( dtG, dtW );
    gp.dt = bp.dt = dt;
    printf( "belt_sim: %s: %d belt(s), nv %d (%d tree + %d node), %d stations, mass %.1f kg; "
            "dt %.3e s (ground %.2e, wheels %.2e)%s\n", path, mdl.nbelt, mdl.nv, mdl.nvTree,
            mdl.nv - mdl.nvTree, bp.nsta, mTotal, dt, dtG, dtW, run->dt > 0 ? " [override]" : "" );

    // Drive torque on every sprocket, and the parking brake.
    double drive[ BELT_MAX_BELTS ], lock[ BELT_MAX_BELTS ], brakeK[ BELT_MAX_BELTS ], brakeC[ BELT_MAX_BELTS ];
    int sprQi[ BELT_MAX_BELTS ];
    for ( int b = 0, s0 = 0 ; b < mdl.nbelt ; s0 += mdl.belt[ b++ ].d.nsta ) {
        const ModelBelt *mb = &mdl.belt[ b ];
        drive[ b ] = run->drive + ( pos[ 3*s0 + 1 ] < q[ mb->d.rootQi + 5 ] ? run->steer : -run->steer );
        tau[ mb->d.sprVi ] = drive[ b ];
        sprQi[ b ] = mdl.qidx[ mb->sprBody ];
        lock[ b ] = q[ sprQi[ b ] ];
        brakeK[ b ] = brakeC[ b ] = 0;
        if ( run->brake ) beltParkingBrake( &mdl, b, dt, &brakeK[ b ], &brakeC[ b ] );
    }
    const double tEnd = run->tow ? drawbarTime( run->vt, run->slip ) : run->tEnd;
    Drawbar bar;
    memset( &bar, 0, sizeof bar );
    if ( run->tow ) drawbarInit( &bar, run->slip, run->vt, mTotal, mdl.belt[ 0 ].mass, mdl.belt[ 0 ].d.end[ mdl.belt[ 0 ].d.spr ].r );
    const int hullQi = mdl.belt[ 0 ].d.rootQi;
    const double x0 = q[ hullQi + 4 ], y0 = q[ hullQi + 5 ], z0 = q[ hullQi + 6 ];

    const int nsteps = (int)( tEnd / dt + 0.5 );
    const int every = (int)( run->tPrint / dt + 0.5 );
    const int nf = 6 * mdl.nbod + 6 * bp.nsta;
    BeltContactStats st;
    double fzSum = 0, gWorst = 0, dWorst = 0, zMax = -1e30, xMax = -1e30, zSum = 0;
    double lateLo[2] = { 1e30, 1e30 }, lateHi[2] = { -1e30, -1e30 };
    double slip[2] = { 0, 0 }, wEdge = 0, wEdgeGross = 0, yaw = 0, yawPrev = 0, eBrake = 0;
    int steep = 0, nVoid = 0;
    // The ledger's starting point: the energies at the initial state, with the
    // contact springs' taken from one force evaluation there.
    double wSink = 0, wSinkEdge = 0, wDrive = 0, wGround = 0, wWheel = 0, wElem = 0, wBrake = 0;
    double eTree = 0, eBelt = 0, eSpring = 0, unacc = 0;
    static double lenPrev[ MODEL_MAX_ELEM ];
    denseKinematics( &mdl, q, qd, Xa, vb );
    fwd_dyn_belt_stations( q, qd, pos, vel );
    memset( fext, 0, nf * sizeof *fext );
    beltContactFext( &mdl, &bp, &gp, Xa, vb, pos, vel, fext, &st );
    if ( cells ) {
        soilContactBegin( &soil );
        soilAddBelts( &soil, &mdl, &gp, Xa, vb, pos, vel );
        st.uSpring += soilContactEnergy( &soil, 0 );
    }
    {
        double R[3][3];
        quatToR( q + hullQi, R );
        yawPrev = atan2( R[1][0], R[0][0] );
    }
    const double eTree0 = simEnergy( &mdl, q, qd ), eBelt0 = beltEnergyEstimate( &mdl, pos, vel ) + fwd_dyn_belt_bend( q ), eSpring0 = st.uSpring;
    int fzN = 0, bad = 0;
    FILE *track = run->savePath ? fopen( run->savePath, "w" ) : NULL;
    if ( run->savePath && !track ) { printf( "belt_sim: cannot write %s\n", run->savePath ); return 1; }
    LARGE_INTEGER fq, t0, t1;
    QueryPerformanceFrequency( &fq );
    QueryPerformanceCounter( &t0 );
    for ( int s = 1 ; s <= nsteps ; s++ ) {
        simDrift( &mdl, q, qd, 0.5 * dt );
        denseKinematics( &mdl, q, qd, Xa, vb );
        fwd_dyn_belt_stations( q, qd, pos, vel );
        memset( fext, 0, nf * sizeof *fext );
        beltContactFext( &mdl, &bp, &gp, Xa, vb, pos, vel, fext, &st );
        if ( cells ) {
            SoilStats S;
            soilContactBegin( &soil );
            soilAddBelts( &soil, &mdl, &gp, Xa, vb, pos, vel );
            if ( soilContactSolve( &soil, &S ) ) { printf( "belt_sim: out of memory\n" ); bad = 1; break; }
            soilApplyBelts( &soil, &mdl, fext );
            for ( int k = 0 ; k < 3 ; k++ ) st.fGround[k] = S.F[k];
            st.gWorst = S.zWorst;
            st.nGround = S.nCell;
            st.pGround = -S.loss - S.sink;
            wSink     += dt * S.sink;
            wSinkEdge += dt * S.sinkEdge;
            st.uSpring += S.u;
            wEdge += dt * S.edge;
            wEdgeGross += dt * S.edgeGross;
            steep += S.nSteep;
            nVoid += S.nVoid;
            if ( s * dt > tEnd - 1.0 ) for ( int k = 0 ; k < 2 ; k++ ) slip[k] += S.slip[k];
            if ( run->tow ) {
                const int root = mdl.belt[ 0 ].d.root, vi = mdl.belt[ 0 ].d.rootVi;
                double u[3];
                soilRotToWorld( Xa[ root ], qd + vi + 3, u );
                const double f = drawbarForce( &bar, s * dt, dt, u[0] );
                for ( int k = 0 ; k < 3 ; k++ ) tau[ vi + 3 + k ] = Xa[ root ][k][0] * f;
                for ( int b = 0 ; b < mdl.nbelt ; b++ )
                    tau[ mdl.belt[ b ].d.sprVi ] = drive[ b ] = drawbarTorque( &bar, b, s * dt, dt, qd[ mdl.belt[ b ].d.sprVi ] );
                double vt = 0;
                for ( int b = 0 ; b < mdl.nbelt ; b++ ) vt += qd[ mdl.belt[ b ].d.sprVi ] * mdl.belt[ b ].d.end[ mdl.belt[ b ].d.spr ].r / mdl.nbelt;
                drawbarNote( &bar, &soil, &S, s * dt, tEnd, dt, u[0], vt );
            }
        }
        if ( run->brake ) for ( int b = 0 ; b < mdl.nbelt ; b++ ) {
            const int vi = mdl.belt[ b ].d.sprVi;
            tau[ vi ] = drive[ b ] - brakeK[ b ] * ( q[ sprQi[ b ] ] - lock[ b ] ) - brakeC[ b ] * qd[ vi ];
            wBrake -= dt * brakeC[ b ] * qd[ vi ] * qd[ vi ];
        }
        fwd_dyn_crba( q, qd, tau, fext, act, qdd );
        for ( int b = 0 ; b < mdl.nbelt ; b++ ) wDrive += dt * drive[ b ] * ( qd[ mdl.belt[ b ].d.sprVi ] + 0.5 * dt * qdd[ mdl.belt[ b ].d.sprVi ] );
        wGround += dt * st.pGround;
        wWheel  += dt * st.pWheel;
        wElem   -= dt * elementDamping( &mdl, qd, Xa, lenPrev, dt, s == 1 );
        simKick( &mdl, qd, qdd, dt );
        simDrift( &mdl, q, qd, 0.5 * dt );

        double t = s * dt;
        for ( int k = 0 ; k < mdl.nv ; k++ ) if ( !( qd[k] == qd[k] ) ) bad = 1;
        if ( bad ) { printf( "belt_sim: NaN at t = %.4f s\n", t ); break; }
        if ( track && s % 100 == 0 ) fprintf( track, "%d %a %a %a\n", s, q[ hullQi + 4 ], q[ hullQi + 5 ], q[ hullQi + 6 ] );
        if ( st.gWorst > gWorst ) gWorst = st.gWorst;
        if ( st.dWorst > dWorst ) dWorst = st.dWorst;
        if ( q[ hullQi + 6 ] > zMax ) zMax = q[ hullQi + 6 ];
        if ( q[ hullQi + 4 ] > xMax ) xMax = q[ hullQi + 4 ];
        if ( t > tEnd - 1.0 ) { fzSum += st.fGround[ 2 ]; zSum += q[ hullQi + 6 ]; fzN++; }
        if ( t > tEnd - 2.0 ) for ( int k = 0 ; k < 2 ; k++ ) {
            lateLo[k] = fmin( lateLo[k], q[ hullQi + 4 + k ] );
            lateHi[k] = fmax( lateHi[k], q[ hullQi + 4 + k ] );
        }
        if ( s % 50 == 0 || s == nsteps ) {
            double R[3][3];
            quatToR( q + hullQi, R );
            double y1 = atan2( R[1][0], R[0][0] );
            yaw += remainder( y1 - yawPrev, 2.0 * M_PI );
            yawPrev = y1;
        }
        if ( s % every == 0 || s == nsteps ) {
            double wmin = 1e30, wmax = -1e30;
            for ( int k = mdl.nqTree ; k < mdl.nq ; k++ ) { wmin = fmin( wmin, q[k] ); wmax = fmax( wmax, q[k] ); }
            printf( "  t %5.2f  hull x %+8.4f y %+7.4f z %+8.4f pitch %+6.2f yaw %+7.2f deg  vx %+6.3f  sprocket %+7.2f rad/s  "
                    "ground %6.4f W on %3d pts  wheels %8.0f N  pad %5.1f mm  wheel %5.1f mm  nodes [%+.3f, %+.3f]\n",
                    t, q[ hullQi + 4 ] - x0, q[ hullQi + 5 ] - y0, q[ hullQi + 6 ] - z0, hullPitchDeg( q + hullQi ), yaw * 180.0 / M_PI, qd[ mdl.belt[ 0 ].d.rootVi + 3 ],
                    qd[ mdl.belt[ 0 ].d.sprVi ], st.fGround[ 2 ] / W, st.nGround, st.fWheel,
                    1e3 * st.gWorst, 1e3 * st.dWorst, wmin, wmax );
            // The ledger, at the state just reached. The springs' energy is the
            // last force evaluation's, half a step behind.
            fwd_dyn_belt_stations( q, qd, pos, vel );
            eTree   = simEnergy( &mdl, q, qd ) - eTree0;
            eBelt   = beltEnergyEstimate( &mdl, pos, vel ) + fwd_dyn_belt_bend( q ) - eBelt0;
            eSpring = st.uSpring - eSpring0;
            eBrake  = 0;
            for ( int b = 0 ; b < mdl.nbelt ; b++ ) eBrake += 0.5 * brakeK[ b ] * ( q[ sprQi[ b ] ] - lock[ b ] ) * ( q[ sprQi[ b ] ] - lock[ b ] );
            unacc   = wDrive + bar.work + wGround + wWheel + wElem + wBrake - eTree - eBelt - eSpring - eBrake;
            if ( run->audit )
                printf( "           in: drive %+9.0f ground %+8.0f wheels %+8.0f dampers %+8.0f J   held: tree %+9.0f belts %+8.0f "
                        "springs %+6.0f J   unaccounted %+7.0f J\n",
                        wDrive, wGround, wWheel, wElem, eTree, eBelt, eSpring, unacc );
        }
    }
    QueryPerformanceCounter( &t1 );
    if ( track ) fclose( track );
    double us = 1e6 * (double)( t1.QuadPart - t0.QuadPart ) / fq.QuadPart / nsteps;
    printf( "belt_sim: %.1f us/step, %.2fx real time (dt %.3e s)\n", us, dt * 1e6 / us, dt );
    printf( "belt_sim: hull rose %.4f m at most, went %.3f m forward at most; deepest pad %.1f mm, deepest wheel %.1f mm\n",
            zMax - z0, xMax - x0, 1e3 * gWorst, 1e3 * dWorst );
    const double moved = fabs( wDrive ) + fabs( bar.work ) + fabs( wGround ) + fabs( wWheel ) + fabs( wElem ) + fabs( wBrake );
    printf( "belt_sim: energy: drive %+.0f J, ground %+.0f, wheel faces %+.0f, dampers %+.0f; held by tree %+.0f, belts %+.0f, "
            "contact springs %+.0f; unaccounted %+.0f J (%.2f%% of the %.0f J that moved)\n",
            wDrive, wGround, wWheel, wElem, eTree, eBelt, eSpring, unacc, moved > 0 ? 100.0 * fabs( unacc ) / moved : 0.0, moved );
    if ( run->tow ) printf( "belt_sim: energy: the drawbar took %.0f J\n", -bar.work );
    const int towBad = run->tow && drawbarReport( &bar, "belt_sim", W, 0, run->matchPull, run->pullLimit > 0 ? run->pullLimit : DRAWBAR_LIMIT );
    if ( run->brake ) printf( "belt_sim: energy: of that, the parking brake took %.0f J and holds %.1f J\n", -wBrake, eBrake );
    if ( cells )
        printf( "belt_sim: energy: the ground passed %.1f J in and out through the belts' side edges, %+.1f J net\n", wEdgeGross, wEdge );
    int soilOk = 1;
    if ( soft ) {
        const SoilRuts R = soilRutsIn( &soil, -1e9, 1e9, 1 );
        const double shown = R.work - before.work;
        printf( "belt_sim: soil: of the ground's share %.0f J went into compaction (%.0f J at the side edges); its ruts account for %.0f J\n",
                wSink, wSinkEdge, shown );
        soilOk = fabs( wSink - shown ) <= 0.02 * R.work && !soil.lost;
        if ( !soilOk ) printf( "belt_sim: the ground's ruts do not account for the work paid\n" );
        double raise, front1;
        denseKinematics( &mdl, q, qd, Xa, vb );
        fwd_dyn_belt_stations( q, qd, pos, vel );
        soilContactBegin( &soil );
        soilAddBelts( &soil, &mdl, &gp, Xa, vb, pos, vel );
        soilFirstTouch( &soil, 0.05, &raise, &out->x1, &front1 );
        out->x0 = front0;
    }
    if ( steep || nVoid )
        printf( "belt_sim: %.2f chords a step in the ground were too steep for soil columns, %.2f cells a step had no ground\n",
                steep / (double)nsteps, nVoid / (double)nsteps );
    const int ledgerOk = fabs( unacc ) <= 0.01 * moved + 1.0;
    const int reachOk = xMax - x0 >= run->reach;
    if ( run->dump && !cells ) {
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
    if ( run->dump && cells ) {
        // The last step's ground along the first belt, and its road wheels.
        printf( "belt_sim: ground along belt 0 at the end (x from the hull, sinkage mm, rut mm, pressure kPa):\n" );
        soilContactBegin( &soil );
        soilAddBelts( &soil, &mdl, &gp, Xa, vb, pos, vel );
        const double xh = q[ hullQi + 4 ];
        soilPrintProfile( &soil, mdl.belt[ 0 ].d.nsta - 1, xh );
        for ( int k = 0 ; k < mdl.belt[ 0 ].nwheel ; k++ ) {
            double o[3];
            xformOrigin( Xa[ mdl.belt[ 0 ].wheel[k] ], o );
            printf( "    wheel %d at x %+.3f\n", k, o[0] - xh );
        }
    }
    out->fz    = fzN ? fzSum / fzN / W : 0;
    out->z     = fzN ? zSum / fzN - z0 : 0;
    out->slip  = fzN ? sqrt( slip[0]*slip[0] + slip[1]*slip[1] ) / fzN : 0;
    out->drift = fmax( lateHi[0] - lateLo[0], lateHi[1] - lateLo[1] );
    if ( !run->drive && !run->steer )
        printf( "belt_sim: hull ranged over %.2f mm in the last 2 s%s\n", 1e3 * out->drift, cells ? "" : " (pads)" );
    if ( !run->drive && !run->steer && cells ) printf( "belt_sim: the loaded belt slips at %.3g m/s over the last second\n", out->slip );
    out->yaw   = yaw * 180.0 / M_PI;
    out->deep  = fmax( gWorst, dWorst );
    out->edge  = wEdgeGross;
    if ( !ledgerOk ) printf( "belt_sim: the energy ledger does not close\n" );
    if ( !reachOk )  printf( "belt_sim: the hull was to reach %.2f m\n", run->reach );
    out->ok = !bad && ledgerOk && reachOk && soilOk && !towBad;
    if ( cells && !bad && !run->more && checkSoilMap( &gp ) ) out->ok = 0;
    if ( cells && !run->more ) soilContactClose( &soil, &soilGround );
    return 0;
}

static int verdict( int ok ) {
    printf( "belt_sim: %s\n", ok ? "PASS" : "FAIL" );
    return ok ? 0 : 1;
}

// At rest: the load is the weight, nothing is buried, and nothing moves by more
// than 'still'.
static int settledOk( const BeltResult *r, double still ) {
    printf( "belt_sim: settled ground load over the last 1 s is %.4f of the weight\n", r->fz );
    return r->ok && fabs( r->fz - 1.0 ) < 0.01 && r->deep < 0.05 && r->drift < still;
}

// Drives over ground that yields, 'passes' times from the same start.
static int runSoil( BeltRun run, int passes, const char *matchPath ) {
    BeltResult r, first = { 0 };
    int ok = 1;
    double work1 = 0, last = 0, done = 0;        // compaction: the first pass's, the last one's, all after the first
    for ( int n = 0 ; n < passes ; n++ ) {
        if ( passes > 1 ) printf( "belt_sim: --- pass %d\n", n + 1 );
        run.again = n > 0;
        run.more = 1;                            // closed below, once measured
        if ( runBelt( &run, &r ) ) return 1;
        ok = ok && r.ok;
        if ( n == 0 ) first = r;
        // The stretch the whole of the belts went over on the first pass, less
        // half a metre at each end.
        if ( run.steer != 0 ) continue;          // no straight stretch to measure
        const SoilRuts R = soilRutsIn( &soil, first.x0 + 0.5, first.x1 - 0.5, 1 );
        if ( R.area <= 0 ) { printf( "belt_sim: the belts did not go clear of where they started\n" ); ok = 0; break; }
        soilRutsPrint( &soil, first.x0 + 0.5, first.x1 - 0.5, 1 );
        const double add = R.work - work1 - done;
        if ( n == 0 ) {
            work1 = R.work;
            printf( "belt_sim: soil: over %.1f m the belts pressed it %.2f mm deep and left a rut of %.2f mm (deepest %.2f), %.0f J in it\n",
                    first.x1 - first.x0 - 1.0, 1e3 * R.pressed, 1e3 * R.rut, 1e3 * R.rutMax, R.work );
            if ( matchPath ) {
                double ref = 0;
                FILE *f = fopen( matchPath, "r" );
                if ( !f || fscanf( f, "rut %lf", &ref ) != 1 || !( ref > 0 ) ) { printf( "belt_sim: no rut depth in %s\n", matchPath ); ok = 0; }
                else printf( "belt_sim: soil: the shoe band's rut is %.2f mm, so the belt's differs by %+.1f%%\n", 1e3 * ref, 100 * ( R.rut / ref - 1 ) );
                if ( f ) fclose( f );
                if ( ref > 0 && fabs( R.rut / ref - 1 ) > 0.10 ) ok = 0;
            }
        } else {
            printf( "belt_sim: soil: this pass compacted that stretch by another %.0f J, %.1f%% of the first pass's\n", add, 100 * add / work1 );
            if ( !( add < ( n == 1 ? 0.4 * work1 : last ) ) ) { printf( "belt_sim: that is too much for ground already driven over\n" ); ok = 0; }
            last = add;
            done += add;
        }
    }
    soilContactFree( &soil );
    return verdict( ok );
}

int main( int argc, char **argv ) {
    if ( argc < 2 ) {
        fprintf( stderr, "usage: belt_sim <model.mech> [--time <s>] [--ground <file>] [--drive <N.m>] [--steer <N.m>] [--dt <s>]\n"
                         "                [--reach <m>] [--print <s>] [--audit] [--contacts] [--hsub <m>]\n"
                         "                [--cells <m>] [--slope <deg>] [--brake]\n"
                         "                [--passes <n>] [--match-ruts <file>]\n"
                         "                [--slip <percent>] [--vt <m/s>] [--match-pull <file>] [--pull-limit <percent>] [--keep-shear]\n"
                         "                [--save-path <file>]\n" );
        return 1;
    }
    const char *groundPath = 0, *matchPath = 0;
    int passes = 1;
    path = argv[ 1 ];
    BeltRun run = { .tEnd = 3.0, .tPrint = 0.5, .reach = -1e30, .vt = 2.5 };
    int gate = 1;
    for ( int i = 2 ; i < argc ; i++ ) {
        if      ( !strcmp( argv[i], "--time" )   && i + 1 < argc ) { run.tEnd = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--ground" ) && i + 1 < argc ) { groundPath = argv[ ++i ]; gate = 0; }
        else if ( !strcmp( argv[i], "--drive" )  && i + 1 < argc ) { run.drive = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--steer" )  && i + 1 < argc ) { run.steer = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--cells" )  && i + 1 < argc ) { run.cells = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--slope" )  && i + 1 < argc ) { run.slopeDeg = atof( argv[ ++i ] ); gate = 0; }
        else if ( !strcmp( argv[i], "--passes" ) && i + 1 < argc ) { passes = atoi( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--match-ruts" ) && i + 1 < argc ) { matchPath = argv[ ++i ]; }
        else if ( !strcmp( argv[i], "--slip" )   && i + 1 < argc ) { run.slip = 0.01 * atof( argv[ ++i ] ); run.tow = 1; gate = 0; }
        else if ( !strcmp( argv[i], "--vt" )     && i + 1 < argc ) { run.vt = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--match-pull" ) && i + 1 < argc ) { run.matchPull = argv[ ++i ]; }
        else if ( !strcmp( argv[i], "--pull-limit" ) && i + 1 < argc ) { run.pullLimit = 0.01 * atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--keep-shear" ) ) { keepShear = 1; }
        else if ( !strcmp( argv[i], "--save-path" ) && i + 1 < argc ) { run.savePath = argv[ ++i ]; }
        else if ( !strcmp( argv[i], "--brake" ) ) { run.brake = 1; gate = 0; }
        else if ( !strcmp( argv[i], "--dt" )     && i + 1 < argc ) { run.dt = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--contacts" ) ) { run.dump = 1; }
        else if ( !strcmp( argv[i], "--audit" ) ) { run.audit = 1; }
        else if ( !strcmp( argv[i], "--reach" )  && i + 1 < argc ) { run.reach = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--print" )  && i + 1 < argc ) { run.tPrint = atof( argv[ ++i ] ); }
        else if ( !strcmp( argv[i], "--hsub" )   && i + 1 < argc ) { run.hSub = atof( argv[ ++i ] ); }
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
        if ( modelUseGround( &mdl, &g, groundPath, err, sizeof err ) ) {
            fprintf( stderr, "belt_sim: %s\n", err );
            return 1;
        }
    }

    if ( mdl.ground.has && ( mdl.ground.terrain.kind == TERRAIN_HEIGHTFIELD || mdl.ground.nsoil ) && run.cells <= 0 ) run.cells = 0.05;
    if ( run.cells <= 0 && groundContactCheckModel( &mdl, err, sizeof err ) ) {
        fprintf( stderr, "belt_sim: %s\n", err );
        return 1;
    }

    model0 = mdl;
    BeltResult r, ride;
    if ( run.tow && ( mdl.ground.nsoil == 0 || mdl.ground.terrain.kind != TERRAIN_PLANE || !( run.slip >= 0 && run.slip < 0.95 && run.vt > 0 ) || run.steer != 0 || run.drive != 0 ) ) {
        fprintf( stderr, "belt_sim: --slip is 0 to 94, on level ground with 'soil', and does its own driving\n" );
        return 1;
    }
    if ( mdl.ground.nsoil ) return runSoil( run, passes, matchPath );
    if ( passes > 1 || matchPath ) { fprintf( stderr, "belt_sim: --passes and --match-ruts need ground with 'soil'\n" ); return 1; }
    if ( !gate ) {
        if ( runBelt( &run, &r ) ) return 1;
        return verdict( r.ok );
    }

    if ( runBelt( &run, &ride ) ) return 1;
    if ( verdict( settledOk( &ride, 0.01 ) ) ) return 1;
    if ( !mdl.ground.has ) return 0;

    printf( "belt_sim: --- on rigid soil cells\n" );
    run.tPrint = 1.0;
    run.cells = 0.05;
    if ( runBelt( &run, &r ) ) return 1;
    // Still, to within one cell. The energy the ground holds ripples by a
    // fraction of a percent as the belt's ends pass over cell centres, so a
    // hull free to roll can rock in one trough of that: 1.5 mm on m113_ale,
    // 30 mm on track_min_ale, whose one patch has nothing to average over (4 mm
    // on 2.5 cm cells). What it cannot do is leave the trough, unless something
    // is paying for it.
    int ok = settledOk( &r, run.cells );
    printf( "belt_sim: ride height differs from the pads' by %+.3f mm\n", 1e3 * ( r.z - ride.z ) );
    if ( verdict( ok && fabs( r.z - ride.z ) < 1e-3 ) ) return 1;

    printf( "belt_sim: --- parked on 15 degrees, on cells\n" );
    BeltRun hold = run;
    hold.tEnd = 4.0;
    hold.slopeDeg = 15.0;
    hold.brake = 1;
    if ( runBelt( &hold, &r ) ) return 1;
    if ( verdict( r.ok && fabs( r.fz - 1.0 ) < 0.01 && r.slip < 5e-4 ) ) return 1;

    if ( mdl.nbelt < 2 ) return 0;
    printf( "belt_sim: --- turning, on cells\n" );
    BeltRun turn = run;
    turn.tEnd = 4.0;
    turn.drive = 1500.0;
    turn.steer = 6000.0;
    if ( runBelt( &turn, &r ) ) return 1;
    printf( "belt_sim: turned %.1f degrees\n", r.yaw );
    return verdict( r.ok && r.yaw > 20.0 );
}
