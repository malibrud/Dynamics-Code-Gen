// Putting a vehicle on a slope: shared by the shoe band's harness (main.c) and
// the ALE belt's (belt_sim.c).

#pragma once
#include <stdio.h>
#include <math.h>
#include "integrate.h"
#include "../contact/terrain.h"

// RIGIDLY ROTATE the whole initial state, and the terrain with it, by deg
// about a y axis through the terrain point nearest the base origin. Pitching the
// ground under a vehicle that was authored on the flat would start it buried
// at one end and hanging at the other; rotating EVERYTHING instead keeps the
// design pose exactly as close to equilibrium as it was, and leaves gravity --
// which the generated code bakes in -- untouched. A vehicle on a 15 degree
// plane under vertical gravity is a vehicle on a 15 degree slope.
//
// Every floating joint attaches to the base (modelLoad enforces it), so the
// whole state is reached through them: each gets q <- qs*q on its attitude and
// its origin carried round the axis. Everything else is relative and rides
// along. That reasoning is CHECKED rather than trusted -- every body's frame
// is compared against the rotated original through denseKinematics.
static int tiltTrackModel( Model *m, double *q, double deg ) {
    static double X0[ MODEL_MAX_BODIES ][6][6], X1[ MODEL_MAX_BODIES ][6][6];
    static double vb[ MODEL_MAX_BODIES ][6], qd0[ MODEL_MAX_V ];
    memset( qd0, 0, m->nv * sizeof *qd0 );

    double th = deg * 3.14159265358979323846 / 180.0;
    double cs = cos( th ), sn = sin( th );
    double Rs[3][3] = { { cs, 0, sn }, { 0, 1, 0 }, { -sn, 0, cs } };
    double qs[4] = { cos( 0.5*th ), 0, sin( 0.5*th ), 0 };

    double c[3], o[3] = { 0, 0, 0 };
    if ( !terrainFoot( &m->ground.terrain, o, c ) ) {
        printf( "sim: FAIL: --slope needs a terrain to tilt\n" );
        return 1;
    }

    denseKinematics( m, q, qd0, X0, vb );

    for ( int i = 0 ; i < m->nbod ; i++ ) {
        const ModelBody *b = &m->body[ i ];
        if ( b->jtype != JOINT_FLOATING ) continue;
        double *qa = q + m->qidx[ i ], *pos = qa + 4;
        double w = qa[0], x = qa[1], y = qa[2], z = qa[3];
        // Hamilton product qs (x) q: rotate the body-to-base attitude.
        qa[0] = qs[0]*w - qs[1]*x - qs[2]*y - qs[3]*z;
        qa[1] = qs[0]*x + qs[1]*w + qs[2]*z - qs[3]*y;
        qa[2] = qs[0]*y - qs[1]*z + qs[2]*w + qs[3]*x;
        qa[3] = qs[0]*z + qs[1]*y - qs[2]*x + qs[3]*w;
        double o[3], r[3];
        for ( int k = 0 ; k < 3 ; k++ ) o[k] = b->tree[k] + pos[k] - c[k];
        for ( int k = 0 ; k < 3 ; k++ ) r[k] = Rs[k][0]*o[0] + Rs[k][1]*o[1] + Rs[k][2]*o[2];
        for ( int k = 0 ; k < 3 ; k++ ) pos[k] = c[k] + r[k] - b->tree[k];
    }

    // The terrain, carried round the same axis by the same rotation.
    char err[ 256 ];
    if ( terrainRotateY( &m->ground.terrain, c, th, err, sizeof err ) ) {
        printf( "sim: FAIL: tilting the terrain: %s\n", err );
        return 1;
    }

    // The check: origin' = c + Rs(origin - c), and E' = E Rs^T (E maps base
    // to body, so rotating the body by Rs post-multiplies it by Rs^T).
    denseKinematics( m, q, qd0, X1, vb );
    double worst = 0;
    for ( int i = 0 ; i < m->nbod ; i++ ) {
        double o0[3], o1[3], d[3];
        xformOrigin( X0[i], o0 );
        xformOrigin( X1[i], o1 );
        for ( int k = 0 ; k < 3 ; k++ ) d[k] = o0[k] - c[k];
        for ( int k = 0 ; k < 3 ; k++ ) {
            double want = c[k] + Rs[k][0]*d[0] + Rs[k][1]*d[1] + Rs[k][2]*d[2];
            worst = fmax( worst, fabs( o1[k] - want ) );
        }
        for ( int a = 0 ; a < 3 ; a++ )
        for ( int k = 0 ; k < 3 ; k++ ) {
            double want = X0[i][a][0]*Rs[k][0] + X0[i][a][1]*Rs[k][1] + X0[i][a][2]*Rs[k][2];
            worst = fmax( worst, fabs( X1[i][a][k] - want ) );
        }
    }
    if ( worst > 1e-9 ) {
        printf( "sim: FAIL: tilting the initial state is not a rigid rotation (%.3g off) -- a "
                "body is reached other than through a base-attached floating joint\n", worst );
        return 1;
    }
    return 0;
}
