// Validates the generated dynamics of a model with ALE belts against an
// independent reference, the way src/validate does for tree models:
//
//     belt_validate_<model>.exe <model.mech>
//
// The reference is assembled from two parts that share nothing with the
// generator's belt code:
//   - the TREE: src/validate/dense.h's dense CRBA/RNEA (H and tau - C + Q of
//     the force elements, captured just before its own solve), on a copy of
//     the model that stops at the tree's coordinates;
//   - each BELT: src/belt/belt_ref.hpp -- M by polarization of the quadrature
//     kinetic energy, the bias from exact dual-number derivatives of it, the
//     station forces through dual-number partial velocities, and the length
//     row -- which belt_test.cpp checks by integrating its own equations.
// Both are added into one dense system, the belt-length rows solved by
// method 2 exactly as the generated code does, and the accelerations compared
// at random states with the same 1e-9 scaled gate. The station export
// (fwd_dyn_belt_stations) is compared too.
//
// Only belts with no kinematic loops in the tree are covered: every model
// with a belt so far has none, and the loop rows' reference lives inside
// fd_dense_full's own solve.

#include <stdio.h>
#include <stdlib.h>
#include "../validate/dense.h"
#include "belt_ref.hpp"

extern "C" {
void fwd_dyn_crba( double *q, double *qd, double *tau, double *fext, double *act, double *out_qdd );
extern const int fwd_dyn_crba_nbod, fwd_dyn_crba_nq, fwd_dyn_crba_nv, fwd_dyn_crba_nact;
extern const int fwd_dyn_belt_nsta;
void fwd_dyn_belt_stations( double *q, double *qd, double *pos, double *vel );
double fwd_dyn_belt_bend( double *q );
}

static Model mdl, tree;
static double Ht[ MODEL_MAX_V * MODEL_MAX_V ], rhsT[ MODEL_MAX_V ];
static double H[ MODEL_MAX_V * MODEL_MAX_V ], A[ MODEL_MAX_V * MODEL_MAX_V ];

int main( int argc, char **argv ) {
    if ( argc < 2 ) {
        fprintf( stderr, "usage: belt_validate <model.mech>\n" );
        return 1;
    }
    char err[ 256 ];
    if ( modelLoad( argv[ 1 ], &mdl, err, sizeof err ) ) {
        fprintf( stderr, "belt_validate: %s\n", err );
        return 1;
    }
    if ( fwd_dyn_crba_nbod != mdl.nbod || fwd_dyn_crba_nq != mdl.nq || fwd_dyn_crba_nv != mdl.nv || fwd_dyn_crba_nact != mdl.nact ) {
        fprintf( stderr, "belt_validate: generated code is stale (nbod/nq/nv/nact %d/%d/%d/%d vs model %d/%d/%d/%d)\n",
                 fwd_dyn_crba_nbod, fwd_dyn_crba_nq, fwd_dyn_crba_nv, fwd_dyn_crba_nact, mdl.nbod, mdl.nq, mdl.nv, mdl.nact );
        return 1;
    }
    if ( mdl.nbelt == 0 || mdl.nloop != 0 ) {
        fprintf( stderr, "belt_validate: needs a model with ale belts and no kinematic loops (%d belts, %d loops)\n", mdl.nbelt, mdl.nloop );
        return 1;
    }
    BeltDesc belts[ BELT_MAX_BELTS ];
    int nsta = 0;
    for ( int b = 0 ; b < mdl.nbelt ; b++ ) {
        belts[ b ] = mdl.belt[ b ].d;
        beltFinish( &belts[ b ] );
        nsta += belts[ b ].nsta;
    }
    if ( nsta != fwd_dyn_belt_nsta ) {
        fprintf( stderr, "belt_validate: %d stations in the model, %d in the generated code\n", nsta, fwd_dyn_belt_nsta );
        return 1;
    }
    tree = mdl;
    tree.nq = mdl.nqTree;
    tree.nv = mdl.nvTree;

    const int nv = mdl.nv, nq = mdl.nq, nvT = mdl.nvTree, nb = mdl.nbod;
    const double alpha = 1.0 / mdl.stab;
    const int trials = 200;
    double worst = 0.0, worstSta = 0.0, worstBend = 0.0, bendMax = 0.0;
    int worstAt = -1;
    static double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ], tau[ MODEL_MAX_V ], act[ MODEL_MAX_ELEM ];
    static double fext[ 6 * MODEL_MAX_BODIES + 6 * 4 * BELT_MAX_NODES * BELT_MAX_BELTS ];
    static double qddGen[ MODEL_MAX_V ], qddRef[ MODEL_MAX_V ], tmp[ MODEL_MAX_V ];
    static double posGen[ 3 * 4 * BELT_MAX_NODES * BELT_MAX_BELTS ], velGen[ 3 * 4 * BELT_MAX_NODES * BELT_MAX_BELTS ];

    for ( int t = 0 ; t < trials ; t++ ) {
        // A random state near the design pose: the belts' geometry is only
        // defined while the lower run stays below its end rollers, so the
        // shape coordinates move centimetres; everything else moves freely.
        for ( int k = 0 ; k < nq ; k++ ) q[ k ] = mdl.q0[ k ];
        for ( int i = 0 ; i < nb ; i++ ) {
            int qi = mdl.qidx[ i ];
            if ( mdl.body[ i ].jtype == JOINT_FLOATING ) {
                double Q[ 4 ] = { 1.0 + 0.5 * frand(), 0.5 * frand(), 0.5 * frand(), 0.5 * frand() };
                for ( int k = 0 ; k < 4 ; k++ ) q[ qi + k ] = Q[ k ];   // the generated code normalizes
                for ( int k = 4 ; k < 7 ; k++ ) q[ qi + k ] = frand();
            } else {
                q[ qi ] = 0.4 * frand();
            }
        }
        for ( int b = 0 ; b < mdl.nbelt ; b++ )
            for ( int j = 0 ; j < belts[ b ].nshape ; j++ ) q[ belts[ b ].shapeQi[ j ] ] = 0.02 * frand();
        for ( int k = 0 ; k < nv ; k++ ) { qd[ k ] = frand(); tau[ k ] = 10.0 * frand(); }
        for ( int k = 0 ; k < mdl.nact ; k++ ) act[ k ] = 100.0 * frand();
        for ( int k = 0 ; k < 6 * nb ; k++ ) fext[ k ] = 50.0 * frand();
        for ( int k = 0 ; k < 6 * nsta ; k++ ) fext[ 6 * nb + k ] = 200.0 * frand();

        fwd_dyn_crba( q, qd, tau, fext, act, qddGen );
        fwd_dyn_belt_stations( q, qd, posGen, velGen );

        // Tree part, from the dense reference.
        denseCaptureH = Ht;
        denseCaptureRhs = rhsT;
        fd_dense_full( &tree, q, qd, tau, fext, act, tmp, NULL, NULL );
        denseCaptureH = denseCaptureRhs = NULL;
        for ( int r = 0 ; r < nv ; r++ ) {
            for ( int c = 0 ; c < nv ; c++ ) H[ r * nv + c ] = r < nvT && c < nvT ? Ht[ r * nvT + c ] : 0.0;
            tmp[ r ] = r < nvT ? rhsT[ r ] : tau[ r ];
        }

        // Belt parts, from the numeric reference.
        static double Kc[ BELT_MAX_BELTS ][ MODEL_MAX_V ];
        double kful[ BELT_MAX_BELTS ];
        int sta0 = 0;
        double bend = 0.0;
        for ( int b = 0 ; b < mdl.nbelt ; b++ ) {
            const BeltDesc &d = belts[ b ];
            static BeltRef ref;
            beltReference( d, q, qd, &ref, fext + 6 * nb + 6 * sta0 );
            bend += ref.Ubend;
            for ( int r = 0 ; r < ref.nloc ; r++ ) {
                tmp[ ref.vi[ r ] ] += -ref.C[ r ] + ref.Qsta[ r ];
                for ( int c = 0 ; c < ref.nloc ; c++ ) H[ ref.vi[ r ] * nv + ref.vi[ c ] ] += ref.M[ r ][ c ];
            }
            for ( int c = 0 ; c < nv ; c++ ) Kc[ b ][ c ] = 0.0;
            double Ku = 0.0;
            for ( int r = 0 ; r < ref.nloc ; r++ ) { Kc[ b ][ ref.vi[ r ] ] += ref.K[ r ]; Ku += ref.K[ r ] * qd[ ref.vi[ r ] ]; }
            kful[ b ] = -ref.Kdot_u - 2.0 * alpha * Ku - alpha * alpha * ( ref.P - d.L0 );
            for ( int s = 0 ; s < d.nsta ; s++ ) for ( int i = 0 ; i < 3 ; i++ ) {
                double sc = 1.0 + fabs( ref.staVel[ s ][ i ] ) + fabs( ref.staPos[ s ][ i ] );
                worstSta = fmax( worstSta, fabs( posGen[ 3 * ( sta0 + s ) + i ] - ref.staPos[ s ][ i ] ) / sc );
                worstSta = fmax( worstSta, fabs( velGen[ 3 * ( sta0 + s ) + i ] - ref.staVel[ s ][ i ] ) / sc );
            }
            sta0 += d.nsta;
        }

        worstBend = fmax( worstBend, fabs( fwd_dyn_belt_bend( q ) - bend ) / ( 1.0 + bend ) );
        bendMax = fmax( bendMax, bend );

        // Method 2: qdd0 = H^-1 rhs, Y = H^-1 K^T, (K Y) lambda = kful - K qdd0.
        const int nc = mdl.nbelt;
        for ( int k = 0 ; k < nv * nv ; k++ ) A[ k ] = H[ k ];
        linsolve( nv, A, tmp, qddRef );
        static double Y[ BELT_MAX_BELTS ][ MODEL_MAX_V ];
        for ( int c = 0 ; c < nc ; c++ ) {
            for ( int k = 0 ; k < nv * nv ; k++ ) A[ k ] = H[ k ];
            double col[ MODEL_MAX_V ];
            for ( int r = 0 ; r < nv ; r++ ) col[ r ] = Kc[ c ][ r ];
            linsolve( nv, A, col, Y[ c ] );
        }
        double Ac[ BELT_MAX_BELTS * BELT_MAX_BELTS ], bc[ BELT_MAX_BELTS ], lam[ BELT_MAX_BELTS ];
        for ( int r = 0 ; r < nc ; r++ ) {
            bc[ r ] = kful[ r ];
            for ( int k = 0 ; k < nv ; k++ ) bc[ r ] -= Kc[ r ][ k ] * qddRef[ k ];
            for ( int c = 0 ; c < nc ; c++ ) {
                double s = 0.0;
                for ( int k = 0 ; k < nv ; k++ ) s += Kc[ r ][ k ] * Y[ c ][ k ];
                Ac[ r * nc + c ] = s;
            }
        }
        linsolve( nc, Ac, bc, lam );
        for ( int r = 0 ; r < nv ; r++ ) for ( int c = 0 ; c < nc ; c++ ) qddRef[ r ] += Y[ c ][ r ] * lam[ c ];

        double scale = 1.0, diff = 0.0;
        for ( int r = 0 ; r < nv ; r++ ) {
            scale = fmax( scale, fabs( qddRef[ r ] ) );
            diff = fmax( diff, fabs( qddGen[ r ] - qddRef[ r ] ) );
        }
        if ( !( diff / scale <= worst ) ) {   // also catches NaN
            worst = diff / scale;
            worstAt = t;
        }
    }

    printf( "belt_validate: %s: %d belt(s), nv %d (%d tree + %d node), %d stations; %d trials, "
            "max scaled |qdd_generated - qdd_reference| = %.3e (worst at trial %d); stations to %.3e; bending energy, up to %.3g J, to %.3e\n",
            argv[ 1 ], mdl.nbelt, nv, nvT, nv - nvT, nsta, trials, worst, worstAt, worstSta, bendMax, worstBend );
    int ok = worst < 1e-9 && worstSta < 1e-12 && worstBend < 1e-12;
    printf( "belt_validate: %s\n", ok ? "PASS" : "FAIL" );
    return ok ? 0 : 1;
}
