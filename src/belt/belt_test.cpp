// Checks for the ALE belt geometry and its numeric reference dynamics
// (belt_geom.hpp, belt_ref.hpp).
//
//     belt_test.exe [model.mech ...]
//
// Each model named is loaded and every 'ale' belt in it checked: design length
// against the taut belt around all its rollers, and the coordinate layout.
// A model whose file name contains "track_min_ale" must also reproduce the
// hand-built belt below -- same length, same M at the same state -- which pins
// the loader's chains, slots and indices to a description written by hand.
//
// The rest runs on a hand-built track_min-like belt:
// 0.25 m end rollers 1.0 m apart at z 0.30, the drive on end[0], the idler
// on a fore/aft carrier (a prismatic shape slot), five lower-run nodes.
//
//   - geometry: the design length is the taut belt's 2*1.0 + 2*pi*0.25, and
//     stations land on the tangent points and nodes;
//   - kinetic energy against closed forms for pure hull translation, pure
//     hull pitch, and pure belt circulation (translational + rotary);
//   - M symmetric positive definite; T = u.M.u/2 at random u;
//   - the length row K and (dK/dt).u against central differences of P;
//   - DYNAMICS, by integrating the reference's own equations with RK4:
//       (A) hull held, gravity on: energy conserved, error falling as dt^4;
//       (B) hull free, no gravity: energy AND world linear and angular
//           momentum conserved. Energy alone cannot see the nu x* h term
//           (it does no work), momentum can.
//     The gate that matters is the RATIO: an exact derivation's error is
//     pure RK4 truncation and falls 16x per halving; a wrong term leaves a
//     residual that does not fall at all. The absolute bounds are loose.
//     Both are checks on the derivation, not just the code: a per-point Kane
//     sum over the Eulerian quadrature points fails (A) with a drift that no
//     dt removes.

#include <stdio.h>
#include <stdlib.h>
#include <random>
#include "../model/model.h"
#include "belt_ref.hpp"

static int failures = 0;
#define CHECK( cond, ... ) do { if ( !( cond ) ) { printf( "FAIL %s:%d: ", __FILE__, __LINE__ ); printf( __VA_ARGS__ ); printf( "\n" ); failures++; } } while ( 0 )

// Model-index layout of the test system:
//   q:  [0..6] hull (quat, pos), [7] sprocket angle, [8..] shape slots
//   qd: [0..5] hull twist,       [6] sprocket rate,  [7..] shape rates
static BeltDesc makeDesc( bool gravity ) {
    BeltDesc d;
    memset( &d, 0, sizeof d );
    strcpy( d.name, "test" );
    d.root = 0;
    d.rootQi = 0;
    d.rootVi = 0;
    d.rho  = 8.0 / 0.223175;
    d.jrho = 0.05 / 0.223175;

    // end[0]: the drive sprocket, revolute y on the hull.
    d.end[ 0 ].body = 1;
    d.end[ 0 ].r = 0.25;
    d.end[ 0 ].nj = 1;
    d.end[ 0 ].j[ 0 ] = BeltJoint{ 'R', 'y', { -0.5, 0.0, 0.30 }, -1 };
    // end[1]: the idler, spinning on a carrier that slides along hull x.
    d.end[ 1 ].body = 3;
    d.end[ 1 ].r = 0.25;
    d.end[ 1 ].nj = 2;
    d.end[ 1 ].j[ 0 ] = BeltJoint{ 'P', 'x', { 0.5, 0.0, 0.30 }, 0 };
    d.end[ 1 ].j[ 1 ] = BeltJoint{ 'R', 'y', { 0.0, 0.0, 0.0 }, -1 };
    d.spr = 0;
    d.sprVi = 6;

    d.n = 5;
    d.wSlot0 = 1;
    d.nshape = 1 + d.n;
    for ( int j = 0 ; j < d.nshape ; j++ ) {
        d.shapeQi[ j ] = 8 + j;
        d.shapeVi[ j ] = 7 + j;
        d.shape0[ j ] = 0.0;
    }
    for ( int k = 0 ; k < d.n ; k++ ) {
        d.xs[ k ] = -0.5 + ( k + 1 ) / 6.0;
        d.zbar[ k ] = 0.05;
    }
    d.nsta = 0;
    d.g[ 2 ] = gravity ? -9.81 : 0.0;
    beltFinish( &d );
    return d;
}

static void testGeometry( const BeltDesc &d ) {
    double perim = 2.0 * 1.0 + 2.0 * M_PI * 0.25;
    CHECK( fabs( d.L0 - perim ) < 1e-12, "design length %.15f, taut belt %.15f", d.L0, perim );
    printf( "belt: design length %.12f (taut belt %.12f), %+.1e\n", d.L0, perim, d.L0 - perim );

    double qs[ BELT_MAX_SHAPE ] = { 0 };
    static BeltGeo<double> g;
    beltPoints( d, qs, &g );
    BV2<double> s0 = beltStation( d, g, -1.0 ), s2 = beltStation( d, g, 2.0 ), sn = beltStation( d, g, (double)d.n );
    CHECK( hypot( s0.x - ( -0.5 ), s0.z - 0.05 ) < 1e-12, "station -1 is the left tangent point (%g, %g)", s0.x, s0.z );
    CHECK( hypot( s2.x - d.xs[ 2 ], s2.z - 0.05 ) < 1e-12, "station 2 is node 2" );
    CHECK( hypot( sn.x - 0.5, sn.z - 0.05 ) < 1e-12, "station n is the right tangent point (%g, %g)", sn.x, sn.z );
    double sumW = 0.0;
    for ( int k = 0 ; k < g.npt ; k++ ) sumW += g.pt[ k ].W;
    CHECK( fabs( sumW - g.P ) < 1e-12, "mass elements sum to the length" );

    // Kinetic energy closed forms at the design pose.
    double u[ BELT_MAX_LOC ] = { 0 };
    double mass = d.rho * d.L0;
    u[ 3 ] = 1.0;
    double T = beltKinetic( d, qs, u );
    CHECK( fabs( T - 0.5 * mass ) < 1e-10 * mass, "hull translation: T %.12g, want %.12g", T, 0.5 * mass );
    u[ 3 ] = 0.0;

    u[ 1 ] = 1.0;
    double Iy = 0.0;
    for ( int k = 0 ; k < g.npt ; k++ ) Iy += d.rho * g.pt[ k ].W * ( g.pt[ k ].x * g.pt[ k ].x + g.pt[ k ].z * g.pt[ k ].z );
    double want = 0.5 * Iy + 0.5 * d.jrho * d.L0;
    T = beltKinetic( d, qs, u );
    CHECK( fabs( T - want ) < 1e-10 * want, "hull pitch: T %.12g, want %.12g", T, want );
    u[ 1 ] = 0.0;

    // Circulation at the sprocket's surface speed R: every point moves at R
    // along the path, and turns at R*kappa -- 1/R on the two half wraps.
    u[ 6 ] = 1.0;
    double R = 0.25;
    want = 0.5 * mass * R * R + M_PI * d.jrho * R;
    T = beltKinetic( d, qs, u );
    CHECK( fabs( T - want ) < 1e-10 * want, "circulation: T %.12g, want %.12g", T, want );
    printf( "belt: kinetic energy matches closed forms (translation, pitch, circulation)\n" );
}

// Full-state helpers for the test layout.
struct State {
    double q[ 8 + BELT_MAX_SHAPE ];
    double qd[ 7 + BELT_MAX_SHAPE ];
};

static void testMassAndConstraint( const BeltDesc &d ) {
    std::mt19937_64 rng( 7 );
    std::uniform_real_distribution<double> U( -1.0, 1.0 );
    double worstSym = 0.0, worstT = 0.0, worstK = 0.0, worstKd = 0.0, minPiv = 1e300;
    for ( int trial = 0 ; trial < 50 ; trial++ ) {
        State s;
        memset( &s, 0, sizeof s );
        double Q[ 4 ] = { 1.0 + 0.3 * U( rng ), 0.3 * U( rng ), 0.3 * U( rng ), 0.3 * U( rng ) };
        double qn = sqrt( Q[ 0 ] * Q[ 0 ] + Q[ 1 ] * Q[ 1 ] + Q[ 2 ] * Q[ 2 ] + Q[ 3 ] * Q[ 3 ] );
        for ( int i = 0 ; i < 4 ; i++ ) s.q[ i ] = Q[ i ] / qn;
        for ( int i = 4 ; i < 7 ; i++ ) s.q[ i ] = U( rng );
        s.q[ 8 ] = 0.05 * U( rng );                                         // carrier
        for ( int k = 0 ; k < d.n ; k++ ) s.q[ 9 + k ] = 0.03 * U( rng );   // node deflections
        int nloc = beltNloc( d );
        for ( int i = 0 ; i < nloc ; i++ ) s.qd[ i ] = U( rng );

        BeltRef r;
        beltReference( d, s.q, s.qd, &r );
        double T = 0.0;
        for ( int i = 0 ; i < nloc ; i++ ) for ( int k = 0 ; k < nloc ; k++ ) {
            worstSym = fmax( worstSym, fabs( r.M[ i ][ k ] - r.M[ k ][ i ] ) );
            T += 0.5 * s.qd[ i ] * r.M[ i ][ k ] * s.qd[ k ];
        }
        double Tdirect = beltKinetic( d, s.q + 8, s.qd );
        worstT = fmax( worstT, fabs( T - Tdirect ) / Tdirect );

        // Positive definite: plain Cholesky pivots.
        double L[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
        for ( int i = 0 ; i < nloc ; i++ ) for ( int k = 0 ; k <= i ; k++ ) {
            double sum = r.M[ i ][ k ];
            for ( int m = 0 ; m < k ; m++ ) sum -= L[ i ][ m ] * L[ k ][ m ];
            if ( i == k ) {
                minPiv = fmin( minPiv, sum );
                L[ i ][ i ] = sqrt( fmax( sum, 1e-300 ) );
            } else {
                L[ i ][ k ] = sum / L[ k ][ k ];
            }
        }

        // K and (dK/dt).u against central differences of P.
        const double h = 1e-6;
        double *qs = s.q + 8;
        for ( int j = 0 ; j < d.nshape ; j++ ) {
            double keep = qs[ j ];
            qs[ j ] = keep + h; double pp = beltLength( d, qs );
            qs[ j ] = keep - h; double pm = beltLength( d, qs );
            qs[ j ] = keep;
            worstK = fmax( worstK, fabs( r.K[ 7 + j ] - ( pp - pm ) / ( 2 * h ) ) );
        }
        // Fourth-order second difference along qd.
        const double h2 = 3e-4;   // P bends hard near the end-roller tangents: 1e-3 is not yet converged
        auto Pat = [&]( double t ) {
            double qt[ BELT_MAX_SHAPE ];
            for ( int j = 0 ; j < d.nshape ; j++ ) qt[ j ] = qs[ j ] + t * s.qd[ 7 + j ];
            return beltLength( d, qt );
        };
        double fd2 = ( -Pat( 2 * h2 ) + 16 * Pat( h2 ) - 30 * Pat( 0 ) + 16 * Pat( -h2 ) - Pat( -2 * h2 ) ) / ( 12 * h2 * h2 );
        worstKd = fmax( worstKd, fabs( r.Kdot_u - fd2 ) / ( 1.0 + fabs( fd2 ) ) );
    }
    CHECK( worstSym == 0.0, "M not symmetric: %.3e", worstSym );
    CHECK( worstT < 1e-12, "u.M.u/2 vs T: %.3e", worstT );
    CHECK( minPiv > 0.0, "M not positive definite: pivot %.3e", minPiv );
    CHECK( worstK < 1e-8, "K vs central difference: %.3e", worstK );
    // FD-limited (truncation vs roundoff at the stencil floor), a sanity check
    // only: the dual itself is exact, and the dynamics tests below are the gate.
    CHECK( worstKd < 1e-6, "(dK/dt).u vs second difference: %.3e", worstKd );
    printf( "belt: 50 random states: M symmetric PD (min pivot %.3e), T = u.M.u/2 to %.1e, K vs FD %.1e, Kdot.u vs FD %.1e\n",
            minPiv, worstT, worstK, worstKd );
}

// ---------------------------------------------------------------------------
// Dynamics. A rigid hull (mass and inertia at its origin) and a sprocket
// rotor are added to the belt so the free-hull system has a hull to carry;
// their equations are the textbook ones. The integrated state is the full
// q (quaternion and all) and the local velocities.
// ---------------------------------------------------------------------------

static const double kHullMass = 300.0, kHullI[ 3 ] = { 40.0, 90.0, 100.0 }, kRotorJ = 2.0;

static void solveDense( int n, double A[ BELT_MAX_LOC ][ BELT_MAX_LOC ], double *b ) {
    for ( int c = 0 ; c < n ; c++ ) {
        int piv = c;
        for ( int r = c + 1 ; r < n ; r++ ) if ( fabs( A[ r ][ c ] ) > fabs( A[ piv ][ c ] ) ) piv = r;
        if ( piv != c ) { for ( int k = 0 ; k < n ; k++ ) { double t = A[ c ][ k ]; A[ c ][ k ] = A[ piv ][ k ]; A[ piv ][ k ] = t; } double t = b[ c ]; b[ c ] = b[ piv ]; b[ piv ] = t; }
        for ( int r = c + 1 ; r < n ; r++ ) {
            double f = A[ r ][ c ] / A[ c ][ c ];
            for ( int k = c ; k < n ; k++ ) A[ r ][ k ] -= f * A[ c ][ k ];
            b[ r ] -= f * b[ c ];
        }
    }
    for ( int r = n - 1 ; r >= 0 ; r-- ) {
        double s = b[ r ];
        for ( int k = r + 1 ; k < n ; k++ ) s -= A[ r ][ k ] * b[ k ];
        b[ r ] = s / A[ r ][ r ];
    }
}

// Total M and C (belt + hull + rotor), and the energy.
static void systemMC( const BeltDesc &d, const State &s, double M[ BELT_MAX_LOC ][ BELT_MAX_LOC ], double *C, double *E, double h[ 6 ] ) {
    BeltRef r;
    beltReference( d, s.q, s.qd, &r );
    int n = r.nloc;
    for ( int i = 0 ; i < n ; i++ ) { C[ i ] = r.C[ i ]; for ( int k = 0 ; k < n ; k++ ) M[ i ][ k ] = r.M[ i ][ k ]; }
    double Ih[ 6 ] = { kHullI[ 0 ], kHullI[ 1 ], kHullI[ 2 ], kHullMass, kHullMass, kHullMass };
    for ( int i = 0 ; i < 6 ; i++ ) M[ i ][ i ] += Ih[ i ];
    M[ 6 ][ 6 ] += kRotorJ;
    const double *w = s.qd, *v = s.qd + 3;
    double ha[ 3 ] = { Ih[ 0 ] * w[ 0 ], Ih[ 1 ] * w[ 1 ], Ih[ 2 ] * w[ 2 ] }, hl[ 3 ] = { kHullMass * v[ 0 ], kHullMass * v[ 1 ], kHullMass * v[ 2 ] };
    C[ 0 ] += w[ 1 ] * ha[ 2 ] - w[ 2 ] * ha[ 1 ] + v[ 1 ] * hl[ 2 ] - v[ 2 ] * hl[ 1 ];
    C[ 1 ] += w[ 2 ] * ha[ 0 ] - w[ 0 ] * ha[ 2 ] + v[ 2 ] * hl[ 0 ] - v[ 0 ] * hl[ 2 ];
    C[ 2 ] += w[ 0 ] * ha[ 1 ] - w[ 1 ] * ha[ 0 ] + v[ 0 ] * hl[ 1 ] - v[ 1 ] * hl[ 0 ];
    C[ 3 ] += w[ 1 ] * hl[ 2 ] - w[ 2 ] * hl[ 1 ];
    C[ 4 ] += w[ 2 ] * hl[ 0 ] - w[ 0 ] * hl[ 2 ];
    C[ 5 ] += w[ 0 ] * hl[ 1 ] - w[ 1 ] * hl[ 0 ];
    double T = 0.0;
    for ( int i = 0 ; i < n ; i++ ) for ( int k = 0 ; k < n ; k++ ) T += 0.5 * s.qd[ i ] * M[ i ][ k ] * s.qd[ k ];
    *E = T + r.V;   // the rigid hull carries no gravity in these tests
    for ( int i = 0 ; i < 6 ; i++ ) {
        h[ i ] = 0.0;
        for ( int k = 0 ; k < n ; k++ ) h[ i ] += M[ i ][ k ] * s.qd[ k ];
    }
}

// State derivative. holdHull: the hull's twist stays zero (its rows dropped).
static void deriv( const BeltDesc &d, const State &s, bool holdHull, State *ds ) {
    int n = beltNloc( d );
    static double M[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
    double C[ BELT_MAX_LOC ], E, h[ 6 ];
    systemMC( d, s, M, C, &E, h );
    double b[ BELT_MAX_LOC ];
    for ( int i = 0 ; i < n ; i++ ) b[ i ] = -C[ i ];
    memset( ds, 0, sizeof *ds );
    if ( holdHull ) {
        static double Ms[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
        int m = n - 6;
        for ( int i = 0 ; i < m ; i++ ) for ( int k = 0 ; k < m ; k++ ) Ms[ i ][ k ] = M[ 6 + i ][ 6 + k ];
        solveDense( m, Ms, b + 6 );
        for ( int i = 0 ; i < 6 ; i++ ) b[ i ] = 0.0;
    } else {
        solveDense( n, M, b );
    }
    for ( int i = 0 ; i < n ; i++ ) ds->qd[ i ] = b[ i ];
    // Quaternion and position rates from the body-frame twist.
    const double *Q = s.q, *w = s.qd, *v = s.qd + 3;
    ds->q[ 0 ] = 0.5 * ( -Q[ 1 ] * w[ 0 ] - Q[ 2 ] * w[ 1 ] - Q[ 3 ] * w[ 2 ] );
    ds->q[ 1 ] = 0.5 * (  Q[ 0 ] * w[ 0 ] + Q[ 2 ] * w[ 2 ] - Q[ 3 ] * w[ 1 ] );
    ds->q[ 2 ] = 0.5 * (  Q[ 0 ] * w[ 1 ] + Q[ 3 ] * w[ 0 ] - Q[ 1 ] * w[ 2 ] );
    ds->q[ 3 ] = 0.5 * (  Q[ 0 ] * w[ 2 ] + Q[ 1 ] * w[ 1 ] - Q[ 2 ] * w[ 0 ] );
    double R[ 3 ][ 3 ];
    beltQuatToR( Q, R );
    for ( int i = 0 ; i < 3 ; i++ ) ds->q[ 4 + i ] = R[ i ][ 0 ] * v[ 0 ] + R[ i ][ 1 ] * v[ 1 ] + R[ i ][ 2 ] * v[ 2 ];
    ds->q[ 7 ] = s.qd[ 6 ];
    for ( int j = 0 ; j < d.nshape ; j++ ) ds->q[ 8 + j ] = s.qd[ 7 + j ];
}

static void axpy( State *out, const State &a, double h, const State &b ) {
    for ( size_t i = 0 ; i < sizeof out->q / sizeof( double ) ; i++ ) out->q[ i ] = a.q[ i ] + h * b.q[ i ];
    for ( size_t i = 0 ; i < sizeof out->qd / sizeof( double ) ; i++ ) out->qd[ i ] = a.qd[ i ] + h * b.qd[ i ];
}

static void rk4( const BeltDesc &d, State *s, double dt, bool holdHull ) {
    State k1, k2, k3, k4, t;
    deriv( d, *s, holdHull, &k1 );
    axpy( &t, *s, 0.5 * dt, k1 ); deriv( d, t, holdHull, &k2 );
    axpy( &t, *s, 0.5 * dt, k2 ); deriv( d, t, holdHull, &k3 );
    axpy( &t, *s, dt, k3 );       deriv( d, t, holdHull, &k4 );
    for ( size_t i = 0 ; i < sizeof s->q / sizeof( double ) ; i++ ) s->q[ i ] += dt / 6.0 * ( k1.q[ i ] + 2 * k2.q[ i ] + 2 * k3.q[ i ] + k4.q[ i ] );
    for ( size_t i = 0 ; i < sizeof s->qd / sizeof( double ) ; i++ ) s->qd[ i ] += dt / 6.0 * ( k1.qd[ i ] + 2 * k2.qd[ i ] + 2 * k3.qd[ i ] + k4.qd[ i ] );
}

// World-frame linear and angular (about the world origin) momentum.
static void worldMomentum( const State &s, const double h[ 6 ], double L[ 3 ], double A[ 3 ] ) {
    double R[ 3 ][ 3 ];
    beltQuatToR( s.q, R );
    double ha[ 3 ], hl[ 3 ];
    for ( int i = 0 ; i < 3 ; i++ ) {
        ha[ i ] = R[ i ][ 0 ] * h[ 0 ] + R[ i ][ 1 ] * h[ 1 ] + R[ i ][ 2 ] * h[ 2 ];
        hl[ i ] = R[ i ][ 0 ] * h[ 3 ] + R[ i ][ 1 ] * h[ 4 ] + R[ i ][ 2 ] * h[ 5 ];
    }
    const double *p = s.q + 4;
    for ( int i = 0 ; i < 3 ; i++ ) L[ i ] = hl[ i ];
    A[ 0 ] = ha[ 0 ] + p[ 1 ] * hl[ 2 ] - p[ 2 ] * hl[ 1 ];
    A[ 1 ] = ha[ 1 ] + p[ 2 ] * hl[ 0 ] - p[ 0 ] * hl[ 2 ];
    A[ 2 ] = ha[ 2 ] + p[ 0 ] * hl[ 1 ] - p[ 1 ] * hl[ 0 ];
}

static State initialState( const BeltDesc &d, bool holdHull ) {
    State s;
    memset( &s, 0, sizeof s );
    s.q[ 0 ] = 1.0;
    if ( !holdHull ) {
        double qd0[ 6 ] = { 0.4, -0.7, 0.3, 0.5, -0.2, 0.8 };
        for ( int i = 0 ; i < 6 ; i++ ) s.qd[ i ] = qd0[ i ];
    }
    s.qd[ 6 ] = 6.0;                                  // belt at 1.5 m/s
    s.qd[ 7 ] = 0.2;                                  // carrier
    // Node rates small enough that the free nodes -- nothing holds them here,
    // there is no contact and no length constraint -- stay inside the belt's
    // valid geometry for the whole run. At 0.3 m/s the hull-free run lifted the
    // last node to within one radius of the idler's center by t = 0.19 s,
    // where the tangent from node to pulley stops existing and the run went
    // NaN: a test running off its own geometry, not an error in the dynamics.
    for ( int k = 0 ; k < d.n ; k++ ) s.qd[ 8 + k ] = 0.1 * sin( 1.7 * k + 0.4 );
    return s;
}

// Runs to tEnd at dt and returns the worst |E - E0| / scale, and the worst
// world-momentum change.
// Momentum change is relative to the larger of the initial linear and angular
// momentum magnitudes.
static void run( const BeltDesc &d, bool holdHull, double dt, double tEnd, double *dE, double *dMom, double *scale ) {
    State s = initialState( d, holdHull );
    static double M[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
    double C[ BELT_MAX_LOC ], E0, h[ 6 ], L0[ 3 ], A0[ 3 ];
    systemMC( d, s, M, C, &E0, h );
    worldMomentum( s, h, L0, A0 );
    double T0 = 0.0;
    for ( int i = 0 ; i < beltNloc( d ) ; i++ ) for ( int k = 0 ; k < beltNloc( d ) ; k++ ) T0 += 0.5 * s.qd[ i ] * M[ i ][ k ] * s.qd[ k ];
    *scale = T0;
    double momScale = 1e-300;
    for ( int i = 0 ; i < 3 ; i++ ) momScale = fmax( momScale, fmax( fabs( L0[ i ] ), fabs( A0[ i ] ) ) );
    *dE = 0.0;
    *dMom = 0.0;
    int steps = (int)( tEnd / dt + 0.5 );
    for ( int st = 0 ; st < steps ; st++ ) {
        rk4( d, &s, dt, holdHull );
        double E, L[ 3 ], A[ 3 ];
        systemMC( d, s, M, C, &E, h );
        *dE = fmax( *dE, fabs( E - E0 ) / T0 );
        if ( !holdHull ) {
            worldMomentum( s, h, L, A );
            for ( int i = 0 ; i < 3 ; i++ ) *dMom = fmax( *dMom, fmax( fabs( L[ i ] - L0[ i ] ), fabs( A[ i ] - A0[ i ] ) ) / momScale );
        }
    }
}

// The hand-built belt with its nodes unevenly spaced, and stiff.
static BeltDesc makeStiff( bool gravity, double EI ) {
    BeltDesc d = makeDesc( gravity );
    const double x[ 5 ] = { -0.30, -0.22, -0.02, 0.05, 0.31 };
    for ( int k = 0 ; k < d.n ; k++ ) d.xs[ k ] = x[ k ];
    d.EI = EI;
    beltFinish( &d );
    return d;
}

// Bending: nodes on a parabola make every span between interior nodes that
// parabola exactly, whatever the spacing, so curvature is known at each point
// and the energy with it; and a straight run holds none.
static void testBending() {
    BeltDesc d = makeStiff( false, 40.0 );
    double qs[ BELT_MAX_SHAPE ] = { 0 };
    static BeltGeo<double> g;
    beltPoints( d, qs, &g );
    CHECK( fabs( beltBendEnergy( d, g ) ) < 1e-20, "a straight run holds %.3g J of bending", beltBendEnergy( d, g ) );
    const double a = 0.4;
    for ( int k = 0 ; k < d.n ; k++ ) qs[ d.wSlot0 + k ] = a * d.xs[ k ] * d.xs[ k ];
    beltPoints( d, qs, &g );
    double off = 0.0, want = 0.0;
    int seen = 0;
    for ( int k = 0 ; k < g.npt ; k++ ) {
        const BeltPt<double> &p = g.pt[ k ];
        if ( g.piece[ p.piece ].kind != BP_HERMITE ) continue;
        want += 0.5 * d.EI * p.kappa * p.kappa * p.W;
        if ( p.x < d.xs[ 1 ] || p.x > d.xs[ d.n - 2 ] ) continue;
        const double s = 2.0 * a * p.x, kap = 2.0 * a / pow( 1.0 + s * s, 1.5 );
        off = fmax( off, fmax( fabs( p.kappa - kap ), fabs( p.z - 0.05 - a * p.x * p.x ) ) );
        seen++;
    }
    CHECK( seen == 4 && off < 1e-12, "uneven spans miss a parabola by %.3g (%d points)", off, seen );
    CHECK( want > 0.1 && fabs( beltBendEnergy( d, g ) - want ) < 1e-12 * want, "bending energy %.12g, want %.12g", beltBendEnergy( d, g ), want );
    printf( "belt: uneven spans follow a parabola to %.1e, and hold 1/2 EI kappa^2 of it (%.3g J)\n", off, want );
}

static void testDynamics() {
    const double tEnd = 0.2;
    {
        BeltDesc d = makeDesc( true );
        double e1, e2, m, sc;
        run( d, true, 2e-3, tEnd, &e1, &m, &sc );
        run( d, true, 1e-3, tEnd, &e2, &m, &sc );
        printf( "belt: (A) hull held, gravity: energy error %.3e at dt 2e-3, %.3e at 1e-3, ratio %.1f (KE %.3g J)\n", e1, e2, e1 / e2, sc );
        CHECK( e2 < 1e-8, "(A) energy error %.3e", e2 );
        CHECK( e1 / e2 > 12.0, "(A) energy error not fourth order: ratio %.2f", e1 / e2 );
    }
    {
        BeltDesc d = makeStiff( true, 40.0 );
        double e1, e2, m, sc;
        run( d, true, 1e-3, tEnd, &e1, &m, &sc );
        run( d, true, 5e-4, tEnd, &e2, &m, &sc );
        printf( "belt: (C) hull held, gravity, uneven and stiff: energy error %.3e / %.3e (ratio %.1f)\n", e1, e2, e1 / e2 );
        CHECK( e2 < 1e-8, "(C) energy error %.3e", e2 );
        CHECK( e1 / e2 > 12.0, "(C) energy error not fourth order: ratio %.2f", e1 / e2 );
    }
    {
        BeltDesc d = makeDesc( false );
        double e1, e2, m1, m2, sc;
        // Finer than (A): the free hull's attitude rates put 2e-3 just
        // outside the asymptotic range (ratio ~12 there, 16 here).
        run( d, false, 1e-3, tEnd, &e1, &m1, &sc );
        run( d, false, 5e-4, tEnd, &e2, &m2, &sc );
        printf( "belt: (B) hull free: energy error %.3e / %.3e (ratio %.1f), relative momentum change %.3e / %.3e (ratio %.1f) (KE %.3g J)\n",
                e1, e2, e1 / e2, m1, m2, m1 / m2, sc );
        CHECK( e2 < 1e-5, "(B) energy error %.3e", e2 );
        CHECK( e1 / e2 > 12.0, "(B) energy error not fourth order: ratio %.2f", e1 / e2 );
        CHECK( m2 < 1e-5, "(B) relative momentum change %.3e", m2 );
        CHECK( m1 / m2 > 12.0, "(B) momentum change not fourth order: ratio %.2f", m1 / m2 );
    }
}

// Every ale belt in a loaded model.
static void testModel( const char *path ) {
    static Model m;
    char err[ 256 ];
    if ( modelLoad( path, &m, err, sizeof err ) ) {
        printf( "FAIL %s\n", err );
        failures++;
        return;
    }
    CHECK( m.nbelt > 0, "%s: no ale belt", path );
    int nodes = 0;
    for ( int b = 0 ; b < m.nbelt ; b++ ) nodes += m.belt[ b ].d.n;
    CHECK( m.nq == m.nqTree + nodes && m.nv == m.nvTree + nodes, "%s: node coordinates not appended after the tree", path );
    for ( int b = 0 ; b < m.nbelt ; b++ ) {
        BeltDesc d = m.belt[ b ].d;
        beltFinish( &d );

        // The taut belt around every roller, from the loader's own path builder.
        TrkV2 cen[ MODEL_MAX_ROLLERS ];
        double rad[ MODEL_MAX_ROLLERS ];
        int nr = 0;
        for ( int e = 0 ; e < 2 ; e++ ) {
            double pp[ 3 ];
            trkBodyPosInRoot( &m, d.end[ e ].body, d.root, pp );
            cen[ nr ].x = pp[ 0 ]; cen[ nr ].z = pp[ 2 ]; rad[ nr ] = d.end[ e ].r; nr++;
        }
        for ( int w = 0 ; w < m.belt[ b ].nwheel ; w++ ) {
            double pp[ 3 ];
            trkBodyPosInRoot( &m, m.belt[ b ].wheel[ w ], d.root, pp );
            cen[ nr ].x = pp[ 0 ]; cen[ nr ].z = pp[ 2 ]; rad[ nr ] = m.belt[ b ].wheelR[ w ]; nr++;
        }
        TrkSeg seg[ 2 * MODEL_MAX_ROLLERS + 2 ];
        int nseg;
        double taut = trkBuildBelt( cen, rad, nr, seg, (int)( sizeof seg / sizeof seg[ 0 ] ), &nseg );
        double rel = ( d.L0 - taut ) / taut;
        printf( "belt: %s '%s': %d nodes, %d shape slots, %d stations, drive end[%d], y %.4f; "
                "design length %.6f vs taut belt %.6f (%+.2e)\n",
                path, d.name, d.n, d.nshape, d.nsta, d.spr, d.y, d.L0, taut, rel );
        // The nodes sit ON the taut lower run, so the only gap is the Hermite
        // curve standing in for each road wheel's short wrap arc.
        CHECK( fabs( rel ) < 2e-3, "%s '%s': design length %.3e off the taut belt", path, d.name, rel );

        // Stations at the design pose: every wrap station on its roller's
        // circle, and the list running along the belt without a jump -- a
        // wrap station frozen onto the wrong arc piece would land on the far
        // side of its wrap, or on the other roller.
        {
            double qs0[ BELT_MAX_SHAPE ];
            for ( int j = 0 ; j < d.nshape ; j++ ) qs0[ j ] = d.shape0[ j ];
            static BeltGeo<double> gd;
            beltPoints( d, qs0, &gd );
            double offCircle = 0.0, gapMax = 0.0, gapSum = 0.0;
            int nWrap = 0;
            BV2<double> prev = bv<double>( 0.0, 0.0 );
            for ( int s = 0 ; s < d.nsta ; s++ ) {
                BeltPt<double> pt = beltStationPtIdx( d, gd, s );
                if ( d.staPiece[ s ] >= 0 ) {
                    int e = d.sta[ s ] < -1.0 ? 0 : 1;
                    double dist = hypot( pt.x - gd.cen[ e ].x, pt.z - gd.cen[ e ].z );
                    offCircle = fmax( offCircle, fabs( dist - d.end[ e ].r ) );
                    nWrap++;
                }
                if ( s > 0 ) {
                    double gap = hypot( pt.x - prev.x, pt.z - prev.z );
                    gapMax = fmax( gapMax, gap );
                    gapSum += gap;
                }
                prev = bv<double>( pt.x, pt.z );
            }
            CHECK( d.nsta < 2 || nWrap == 0 || d.staPiece[ 0 ] >= 0, "%s '%s': end[0]'s wrap stations not placed", path, d.name );
            double gapMean = d.nsta > 1 ? gapSum / ( d.nsta - 1 ) : 0.0;
            CHECK( offCircle < 1e-12, "%s '%s': a wrap station is %.3e off its roller's circle", path, d.name, offCircle );
            CHECK( gapMax < 2.5 * gapMean, "%s '%s': station list jumps (gap %.4f against mean %.4f)", path, d.name, gapMax, gapMean );
            printf( "belt: %s '%s': %d wrap stations on their circles to %.1e, largest gap %.4f m against mean %.4f\n",
                    path, d.name, nWrap, offCircle, gapMax, gapMean );
        }

        if ( strstr( path, "track_min_ale" ) ) {
            BeltDesc h = makeDesc( true );
            CHECK( fabs( d.L0 - h.L0 ) < 1e-12, "loaded vs hand-built length %.15f vs %.15f", d.L0, h.L0 );
            // Same state through each description's own indices.
            double q[ MODEL_MAX_Q ] = { 0 }, qd[ MODEL_MAX_V ] = { 0 };
            double qh[ 8 + BELT_MAX_SHAPE ] = { 0 }, qdh[ 7 + BELT_MAX_SHAPE ] = { 0 };
            q[ d.rootQi ] = qh[ 0 ] = 1.0;
            std::mt19937_64 rng( 11 );
            std::uniform_real_distribution<double> U( -1.0, 1.0 );
            for ( int i = 0 ; i < 6 ; i++ ) qd[ d.rootVi + i ] = qdh[ i ] = U( rng );
            qd[ d.sprVi ] = qdh[ 6 ] = U( rng );
            for ( int j = 0 ; j < d.nshape ; j++ ) {
                q[ d.shapeQi[ j ] ] = qh[ 8 + j ] = 0.02 * U( rng );
                qd[ d.shapeVi[ j ] ] = qdh[ 7 + j ] = U( rng );
            }
            BeltRef rl, rh;
            beltReference( d, q, qd, &rl );
            beltReference( h, qh, qdh, &rh );
            // Relative to the largest entry: the loader finds zbar by sampling
            // the taut path, so the two agree to roundoff, not bit for bit.
            double worst = 0.0, scale = 1e-300;
            for ( int i = 0 ; i < rl.nloc ; i++ ) {
                worst = fmax( worst, fabs( rl.C[ i ] - rh.C[ i ] ) );
                scale = fmax( scale, fabs( rh.C[ i ] ) );
                for ( int k = 0 ; k < rl.nloc ; k++ ) {
                    worst = fmax( worst, fabs( rl.M[ i ][ k ] - rh.M[ i ][ k ] ) );
                    scale = fmax( scale, fabs( rh.M[ i ][ k ] ) );
                }
            }
            worst /= scale;
            CHECK( worst < 1e-13, "loaded vs hand-built M, C differ by %.3e relative", worst );
            printf( "belt: %s matches the hand-built belt (M and C to %.1e relative)\n", path, worst );
        }
    }
}

int main( int argc, char **argv ) {
    for ( int a = 1 ; a < argc ; a++ ) testModel( argv[ a ] );
    BeltDesc d = makeDesc( true );
    testGeometry( d );
    testMassAndConstraint( d );
    testBending();
    testDynamics();
    printf( "belt: %d failure(s)\n", failures );
    return failures ? 1 : 0;
}
