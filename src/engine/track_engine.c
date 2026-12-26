// The engine's interface (track_engine.h) over the pieces that do the work: the
// generated dynamics, belt_contact.h for the road wheels and soil_contact.h for
// the ground.
//
// THE STEP is the loop of ../sim/belt_sim.c without its instruments: the same calls
// in the same order. That harness is where the step is checked for energy, ruts and
// pull, and none of that is repeated here; engine_test.cpp requires instead that a
// vehicle driven through this interface ends up, to the bit, where belt_sim's does.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <float.h>
#ifdef _WIN32
#include <windows.h>
#endif
#include "track_engine.h"
#include "../sim/integrate.h"
#include "../contact/belt_contact.h"
#include "../contact/soil_engine.h"

void fwd_dyn_crba( double *q, double *qd, double *tau, double *fext, double *act, double *out_qdd );
extern const int fwd_dyn_crba_nbod, fwd_dyn_crba_nq, fwd_dyn_crba_nv, fwd_dyn_crba_nact;
extern const int fwd_dyn_belt_nsta;
void fwd_dyn_belt_stations( double *q, double *qd, double *pos, double *vel );

_Static_assert( TRK_TILE == HF_TILE, "the interface's tile is the soil's" );

struct TrackEngine {
    Model       mdl;
    SoilContact soil;
    SoilGround  ground;
    GroundContactParams gp;
    BeltContactParams   bp;
    double dt;
    double footX, footY, footL, footW;           // the belts' footprint at the design pose, from the hull's origin
    double brakeK[ BELT_MAX_BELTS ], brakeC[ BELT_MAX_BELTS ];
    char   err[ 256 ];

    // The state: all of this, and the soil's, is what a save has to hold.
    double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ];
    double time, owed;                           // owed: time asked for that is less than a step
    int    placed, broken, parked;
    double lock[ BELT_MAX_BELTS ];               // where each sprocket was when it was parked
    double load, sinkage;                        // from the last step, for trkGetState
    int    noGround, tooSteep;

    // Scratch, made anew by whatever uses it.
    double tau[ MODEL_MAX_V ], qdd[ MODEL_MAX_V ], act[ MODEL_MAX_ELEM ];
    double fext[ 6 * MODEL_MAX_BODIES + 6 * BELT_MAX_STA ];
    double pos[ 3 * BELT_MAX_STA ], vel[ 3 * BELT_MAX_STA ];
    double Xa[ MODEL_MAX_BODIES ][6][6], vb[ MODEL_MAX_BODIES ][6];
    HfTile   tile;
    SoilView view;
};

static int fail( TrackEngine *e, const char *what ) {
    snprintf( e->err, sizeof e->err, "%s", what );
    return -1;
}

const char *trkError( const TrackEngine *e ) { return e->err; }
double      trkDt( const TrackEngine *e )    { return e->dt; }

void trkDestroy( TrackEngine *e ) {
    if ( !e ) return;
    soilContactClose( &e->soil, &e->ground );
    free( e );
}

// Everything the forces are computed from, at the present state.
static void look( TrackEngine *e ) {
    denseKinematics( &e->mdl, e->q, e->qd, e->Xa, e->vb );
    fwd_dyn_belt_stations( e->q, e->qd, e->pos, e->vel );
}

static void layTracks( TrackEngine *e ) {
    soilContactBegin( &e->soil );
    soilAddBelts( &e->soil, &e->mdl, &e->gp, e->Xa, e->vb, e->pos, e->vel );
}

// ---------------------------------------------------------------------------
// Making one
// ---------------------------------------------------------------------------

static int setUp( TrackEngine *e, const char *modelPath, const char *groundPath, const TerrainSource *src,
                  const TrkConfig *cf, char *err, size_t errSize ) {
    Model *m = &e->mdl;
    if ( modelLoad( modelPath, m, err, errSize ) ) return 1;
    if ( fwd_dyn_crba_nbod != m->nbod || fwd_dyn_crba_nq != m->nq || fwd_dyn_crba_nv != m->nv || fwd_dyn_crba_nact != m->nact ) {
        snprintf( err, errSize, "%s: the dynamics linked in were generated for another model", modelPath );
        return 1;
    }
    int nroot = 0;
    for ( int i = 0 ; i < m->nbod ; i++ ) nroot += m->body[i].jtype == JOINT_FLOATING;
    if ( m->nbelt == 0 || nroot != 1 || m->ntrack != 0 ) {
        snprintf( err, errSize, "%s: not one vehicle on ALE belts", modelPath );
        return 1;
    }
    if ( groundPath ) {
        ModelGround *g = (ModelGround *)malloc( sizeof *g );
        const int bad = !g || modelLoadGround( groundPath, g, err, errSize ) || modelUseGround( m, g, groundPath, err, errSize );
        free( g );
        if ( bad ) return 1;
    }
    if ( !m->ground.has ) { snprintf( err, errSize, "%s has no ground, and none was given", modelPath ); return 1; }

    TerrainSource own;
    if ( !src ) {
        if ( soilGroundSource( &e->ground, m, &own, err, (int)errSize ) ) return 1;
        src = &own;
    }
    if ( soilContactOpenOn( &e->soil, src, m, cf->cell > 0 ? cf->cell : 0.05, cf->tiles > 0 ? cf->tiles : SOIL_TILES, err, (int)errSize ) ) return 1;

    groundContactDefaults( m, &e->gp );
    beltContactDefaults( m, &e->bp );
    if ( e->bp.nsta != fwd_dyn_belt_nsta ) {
        snprintf( err, errSize, "%s: %d belt stations, %d in the dynamics linked in", modelPath, e->bp.nsta, fwd_dyn_belt_nsta );
        return 1;
    }
    e->bp.wheelsOnly = 1;
    for ( int k = 0 ; k < m->nq ; k++ ) e->q[k] = m->q0[k];
    look( e );
    beltContactSpacing( m, &e->bp, e->pos );

    // belt_sim.c's step: 90 to the period of a shoe's worth of belt on the
    // ground's springs, or on the road wheels'.
    const double N = 90.0;
    double dt = 1e30, lo[3] = { 1e30, 1e30, 1e30 }, hi[2] = { -1e30, -1e30 };
    for ( int b = 0 ; b < m->nbelt ; b++ ) {
        const ModelBelt *mb = &m->belt[b];
        const double mShoe = mb->d.rho * mb->pitch, kn = soilStiffest( &m->ground, mb->pitch, mb->padWid );
        if ( mb->hasPad ) dt = fmin( dt, 2.0 * M_PI * sqrt( mShoe / ( 4.0 * kn ) ) / N );
        if ( mb->nwheel > 0 ) dt = fmin( dt, 2.0 * M_PI * sqrt( mShoe / mb->kn ) / N );
    }
    if ( cf->dt > 0 ) dt = cf->dt;
    if ( !( dt < 1 ) ) { snprintf( err, errSize, "%s: its belts touch nothing", modelPath ); return 1; }
    e->dt = e->gp.dt = e->bp.dt = dt;
    for ( int b = 0 ; b < m->nbelt ; b++ ) beltParkingBrake( m, b, dt, &e->brakeK[b], &e->brakeC[b] );

    // What of the belts is within 5 cm of the lowest of them.
    const double *hull = e->q + m->belt[0].d.rootQi + 4;
    for ( int s = 0 ; s < e->bp.nsta ; s++ ) lo[2] = fmin( lo[2], e->pos[ 3*s + 2 ] );
    for ( int s = 0 ; s < e->bp.nsta ; s++ ) for ( int k = 0 ; k < 2 ; k++ ) {
        if ( e->pos[ 3*s + 2 ] > lo[2] + 0.05 ) continue;
        lo[k] = fmin( lo[k], e->pos[ 3*s + k ] - hull[k] );
        hi[k] = fmax( hi[k], e->pos[ 3*s + k ] - hull[k] );
    }
    e->footX = 0.5 * ( lo[0] + hi[0] ); e->footL = hi[0] - lo[0];
    e->footY = 0.5 * ( lo[1] + hi[1] ); e->footW = hi[1] - lo[1] + m->belt[0].padWid;

    layTracks( e );                              // so that the soil knows its columns, to read a tile by
    soilContactBegin( &e->soil );
    return 0;
}

TrackEngine *trkCreate( const char *modelPath, const char *groundPath, const TerrainSource *src,
                        const TrkConfig *config, char *err, size_t errSize ) {
    const TrkConfig none = { 0 };
    TrackEngine *e = (TrackEngine *)calloc( 1, sizeof *e );
    if ( !e ) { snprintf( err, errSize, "out of memory" ); return NULL; }
    if ( setUp( e, modelPath, groundPath, src, config ? config : &none, err, errSize ) ) { trkDestroy( e ); return NULL; }
    return e;
}

int trkPlace( TrackEngine *e, double x, double y, double yaw ) {
    const Model *m = &e->mdl;
    const TerrainSource *src = &e->soil.grid.src;
    const double c = cos( yaw ), s = sin( yaw );
    if ( !isfinite( x + y + yaw ) ) return fail( e, "trkPlace: not a place" );

    // The slope between the ends of the footprint, and between its sides.
    double h[2][2];
    for ( int i = 0 ; i < 2 ; i++ ) for ( int k = 0 ; k < 2 ; k++ ) {
        const double sg = k ? 0.5 : -0.5, a = e->footX + ( i ? 0 : sg * e->footL ), b = e->footY + ( i ? sg * e->footW : 0 );
        double g[2];
        if ( hfEval( src, x + c*a - s*b, y + s*a + c*b, &h[i][k], g, NULL ) ) return fail( e, "trkPlace: the terrain source has no ground there" );
    }
    const double along = ( h[0][1] - h[0][0] ) / e->footL, across = ( h[1][1] - h[1][0] ) / e->footW;
    double n[3] = { -( along*c - across*s ), -( along*s + across*c ), 1 }, t[3], b[3];
    const double nn = 1.0 / sqrt( n[0]*n[0] + n[1]*n[1] + 1.0 );
    for ( int k = 0 ; k < 3 ; k++ ) n[k] *= nn;
    // Its axes: up along n, forward in that plane straight above the heading.
    t[0] = c; t[1] = s; t[2] = along;
    const double tt = 1.0 / sqrt( 1.0 + along*along );
    for ( int k = 0 ; k < 3 ; k++ ) t[k] *= tt;
    for ( int k = 0 ; k < 3 ; k++ ) b[k] = n[ (k+1)%3 ] * t[ (k+2)%3 ] - n[ (k+2)%3 ] * t[ (k+1)%3 ];

    // As a quaternion, from its largest component: heading backward has w = 0.
    const double R[3][3] = { { t[0], b[0], n[0] }, { t[1], b[1], n[1] }, { t[2], b[2], n[2] } };
    double p[4];
    const double tr = R[0][0] + R[1][1] + R[2][2];
    if ( tr > 0 ) {
        const double w = 0.5 * sqrt( 1.0 + tr );
        p[0] = w;
        for ( int k = 0 ; k < 3 ; k++ ) p[ 1+k ] = ( R[ (k+2)%3 ][ (k+1)%3 ] - R[ (k+1)%3 ][ (k+2)%3 ] ) / ( 4.0 * w );
    } else {
        const int i = R[0][0] >= R[1][1] && R[0][0] >= R[2][2] ? 0 : R[1][1] >= R[2][2] ? 1 : 2, j = ( i+1 ) % 3, k = ( i+2 ) % 3;
        const double v = 0.5 * sqrt( 1.0 + R[i][i] - R[j][j] - R[k][k] );
        p[ 1+i ] = v;
        p[ 1+j ] = ( R[j][i] + R[i][j] ) / ( 4.0 * v );
        p[ 1+k ] = ( R[k][i] + R[i][k] ) / ( 4.0 * v );
        p[0]     = ( R[k][j] - R[j][k] ) / ( 4.0 * v );
    }

    const int qi = m->belt[0].d.rootQi;
    for ( int k = 0 ; k < m->nq ; k++ ) e->q[k] = m->q0[k];
    memset( e->qd, 0, sizeof e->qd );
    simQuatMul( p, m->q0 + qi, e->q + qi );
    e->q[ qi+4 ] = x;
    e->q[ qi+5 ] = y;
    e->placed = 0;
    look( e );
    // Up or down to the ground. It is looked for from below, so any ground above is
    // found at once; ground far under needs a longer reach.
    double raise, x0, x1, reach = 0.3;
    for ( ; reach < 1e5 ; reach *= 10 ) {
        layTracks( e );
        if ( !soilFirstTouch( &e->soil, reach, &raise, &x0, &x1 ) ) break;
    }
    if ( !( reach < 1e5 ) ) return fail( e, "trkPlace: no ground under the belts" );
    e->q[ qi+6 ] += raise;
    soilLetGo( &e->soil );
    e->time = e->owed = e->load = e->sinkage = 0;
    e->broken = e->parked = e->noGround = e->tooSteep = 0;
    e->placed = 1;
    return 0;
}

// ---------------------------------------------------------------------------
// The step
// ---------------------------------------------------------------------------

static int stepOnce( TrackEngine *e, const TrkControls *c ) {
    const Model *m = &e->mdl;
    BeltContactStats st;
    SoilStats S;
    simDrift( m, e->q, e->qd, 0.5 * e->dt );
    look( e );
    memset( e->fext, 0, ( 6 * m->nbod + 6 * e->bp.nsta ) * sizeof *e->fext );
    beltContactFext( m, &e->bp, &e->gp, e->Xa, e->vb, e->pos, e->vel, e->fext, &st );
    layTracks( e );
    if ( soilContactSolve( &e->soil, &S ) ) { e->broken = 1; return fail( e, "trkStep: out of memory" ); }
    soilApplyBelts( &e->soil, m, e->fext );
    for ( int b = 0 ; b < m->nbelt ; b++ ) {
        const int vi = m->belt[b].d.sprVi, qi = m->qidx[ m->belt[b].sprBody ];
        e->tau[ vi ] = c->torque[b];
        if ( e->parked ) e->tau[ vi ] = c->torque[b] - e->brakeK[b] * ( e->q[ qi ] - e->lock[b] ) - e->brakeC[b] * e->qd[ vi ];
    }
    fwd_dyn_crba( e->q, e->qd, e->tau, e->fext, e->act, e->qdd );
    simKick( m, e->qd, e->qdd, e->dt );
    simDrift( m, e->q, e->qd, 0.5 * e->dt );
    e->time += e->dt;
    e->load = S.F[2];
    e->sinkage = S.zWorst;
    e->noGround = S.nVoid;
    e->tooSteep = S.nSteep;
    for ( int k = 0 ; k < m->nv ; k++ ) if ( !isfinite( e->qd[k] ) ) {
        e->broken = 1;
        return fail( e, "trkStep: the vehicle's state is no longer finite; restore it or place it again" );
    }
    return 0;
}

// Is there room below here for the generated dynamics? Its frame is 1 MB on
// m113_ale, and grows with the model.
static int stackIsShort( void ) {
#ifdef _WIN32
    ULONG_PTR lo, hi;
    char here;
    GetCurrentThreadStackLimits( &lo, &hi );
    return (ULONG_PTR)&here - lo < 2u << 20;
#else
    return 0;
#endif
}

int trkStep( TrackEngine *e, const TrkControls *c, double seconds ) {
    if ( !e->placed ) return fail( e, "trkStep: the vehicle has not been placed" );
    if ( e->broken )  return -1;                 // still for the reason it gave
    if ( !( seconds >= 0 && seconds < 3600 ) || !isfinite( c->torque[0] + c->torque[1] ) )
        return fail( e, "trkStep: the seconds are out of range, or a torque is not a number" );
    if ( stackIsShort() ) return fail( e, "trkStep: the calling thread needs a stack of at least 4 MB" );
    if ( c->park && !e->parked ) for ( int b = 0 ; b < e->mdl.nbelt ; b++ ) e->lock[b] = e->q[ e->mdl.qidx[ e->mdl.belt[b].sprBody ] ];
    e->parked = c->park != 0;
    e->owed += seconds;
    const int n = (int)floor( e->owed / e->dt + 1e-9 );
    e->owed = fmax( e->owed - n * e->dt, 0 );
    for ( int k = 0 ; k < n ; k++ ) if ( stepOnce( e, c ) ) return -1;
    return n;
}

// ---------------------------------------------------------------------------
// Looking
// ---------------------------------------------------------------------------

static void poseOf( double X[6][6], TrkPose *p ) {
    xformOrigin( X, p->p );
    for ( int k = 0 ; k < 3 ; k++ ) for ( int i = 0 ; i < 3 ; i++ ) p->R[k][i] = X[i][k];
}

void trkGetState( const TrackEngine *e, TrkState *out ) {
    const Model *m = &e->mdl;
    const int qi = m->belt[0].d.rootQi, vi = m->belt[0].d.rootVi;
    memset( out, 0, sizeof *out );
    out->time = e->time;
    quatToR( e->q + qi, out->hull.R );
    for ( int k = 0 ; k < 3 ; k++ ) {
        out->hull.p[k] = m->body[ m->belt[0].d.root ].tree[k] + e->q[ qi+4+k ];
        for ( int i = 0 ; i < 3 ; i++ ) out->vel[k] += out->hull.R[k][i] * e->qd[ vi+3+i ];
    }
    out->belts = m->nbelt;
    for ( int b = 0 ; b < m->nbelt ; b++ ) out->beltSpeed[b] = e->qd[ m->belt[b].d.sprVi ] * m->belt[b].d.end[ m->belt[b].d.spr ].r;
    out->load      = e->load;
    out->sinkage   = e->sinkage;
    out->noGround  = e->noGround;
    out->tooSteep  = e->tooSteep;
    out->lostTiles = e->soil.lost;
}

int trkPoses( TrackEngine *e, TrkPose *out, int max ) {
    look( e );
    for ( int i = 0 ; i < e->mdl.nbod && i < max ; i++ ) poseOf( e->Xa[i], &out[i] );
    return e->mdl.nbod;
}

int trkBelt( TrackEngine *e, int b, double (*xyz)[3], int max ) {
    if ( b < 0 || b >= e->mdl.nbelt ) return fail( e, "trkBelt: no such belt" );
    int s0 = 0;
    for ( int k = 0 ; k < b ; k++ ) s0 += e->mdl.belt[k].d.nsta;
    const int n = e->mdl.belt[b].d.nsta;
    fwd_dyn_belt_stations( e->q, e->qd, e->pos, e->vel );
    memcpy( xyz, e->pos + 3 * s0, ( n < max ? n : max ) * sizeof *xyz );
    return n;
}

int trkChangedTiles( TrackEngine *e, int (*tiles)[2], int max ) { return soilTakeChanged( &e->soil, tiles, max ); }

int trkReadTile( TrackEngine *e, int ti, int tj, TrkTile *out ) {
    if ( soilViewTile( &e->soil, ti, tj, &e->tile, &e->view ) ) return fail( e, "trkReadTile: the terrain source has nothing there" );
    out->ti = ti;
    out->tj = tj;
    out->cell = e->soil.grid.cs;
    out->x = ( (double)ti * HF_TILE + 0.5 ) * out->cell;
    out->y = ( (double)tj * HF_TILE + 0.5 ) * out->cell;
    out->z0 = e->view.z0;
    memcpy( out->h,   e->view.h,   sizeof out->h );
    memcpy( out->rut, e->view.rut, sizeof out->rut );
    memcpy( out->mat, e->view.mat, sizeof out->mat );
    return 0;
}

int trkTerrainEdited( TrackEngine *e, double x0, double y0, double x1, double y1, int fresh ) {
    if ( !( x0 <= x1 && y0 <= y1 ) ) return fail( e, "trkTerrainEdited: an empty rectangle" );
    soilTerrainEdited( &e->soil, x0, y0, x1, y1, fresh );
    return 0;
}

// ---------------------------------------------------------------------------
// Saving
// ---------------------------------------------------------------------------

#define TRK_MAGIC "TRKSAV01"

typedef struct {
    char     magic[8];
    uint64_t size;           // of all of it
    uint64_t check;          // of what follows the head
    uint64_t made;           // the vehicle it is of
} TrkHead;

static uint64_t mix( uint64_t h, const void *data, size_t n ) {
    const unsigned char *p = (const unsigned char *)data;
    for ( ; n ; ) {
        uint64_t w = 0;
        const size_t k = n < 8 ? n : 8;
        memcpy( &w, p, k );
        h = ( h ^ w ) * 0x9E3779B97F4A7C15u;
        h ^= h >> 29;
        p += k;
        n -= k;
    }
    return h;
}

// What a save must not be moved between: another model, other soils, another step.
static uint64_t madeOf( const TrackEngine *e ) {
    const Model *m = &e->mdl;
    const int n[] = { m->nbod, m->nq, m->nv, m->nbelt, e->bp.nsta, m->ground.nsoil, (int)sizeof( SoilCell ) };
    uint64_t h = mix( 1, n, sizeof n );
    for ( int i = 0 ; i < m->nbod ; i++ ) h = mix( h, &m->body[i].mass, sizeof( double ) );
    for ( int b = 0 ; b < m->nbelt ; b++ ) {
        const double v[] = { m->belt[b].d.rho, m->belt[b].d.EI, m->belt[b].padWid, m->belt[b].kn };
        h = mix( h, v, sizeof v );
    }
    for ( int k = 0 ; k < m->ground.nsoil ; k++ ) {
        const ModelSoil *s = &m->ground.soil[k];
        const double v[] = { s->mat, s->n, s->kc, s->kphi, s->ku, s->c, s->phi, s->K };
        h = mix( h, v, sizeof v );
    }
    const double v[] = { m->ground.kn, m->ground.mu, e->dt };
    return mix( h, v, sizeof v );
}

// The vehicle's part, the one list of it: 'o' to write or 'in' to read.
static void vehicleState( TrackEngine *e, SoilOut *o, SoilIn *in ) {
    const struct { void *p; size_t n; } part[] = {
        { e->q, e->mdl.nq * sizeof *e->q }, { e->qd, e->mdl.nv * sizeof *e->qd },
        { &e->time, sizeof e->time }, { &e->owed, sizeof e->owed },
        { &e->placed, sizeof e->placed }, { &e->broken, sizeof e->broken },
        { &e->parked, sizeof e->parked }, { e->lock, sizeof e->lock },
        { &e->load, sizeof e->load }, { &e->sinkage, sizeof e->sinkage },
        { &e->noGround, sizeof e->noGround }, { &e->tooSteep, sizeof e->tooSteep },
    };
    for ( size_t k = 0 ; k < sizeof part / sizeof *part ; k++ ) {
        if ( o ) soilPut( o, part[k].p, part[k].n );
        else     soilGet( in, part[k].p, part[k].n );
    }
}

size_t trkSave( TrackEngine *e, void *buf, size_t cap ) {
    SoilOut o = { (unsigned char *)buf, sizeof( TrkHead ), cap };
    vehicleState( e, &o, NULL );
    soilSave( &e->soil, &o );
    if ( !buf || o.n > cap ) return o.n;
    TrkHead h;
    memcpy( h.magic, TRK_MAGIC, 8 );
    h.size  = o.n;
    h.check = mix( 2, o.p + sizeof h, o.n - sizeof h );
    h.made  = madeOf( e );
    memcpy( buf, &h, sizeof h );
    return o.n;
}

int trkRestore( TrackEngine *e, const void *buf, size_t size ) {
    TrkHead h;
    SoilIn in = { (const unsigned char *)buf, sizeof h, size };
    if ( size < sizeof h ) return fail( e, "trkRestore: not a save" );
    memcpy( &h, buf, sizeof h );
    if ( memcmp( h.magic, TRK_MAGIC, 8 ) ) return fail( e, "trkRestore: not a save of this version" );
    if ( h.size != size || h.check != mix( 2, in.p + sizeof h, size - sizeof h ) ) return fail( e, "trkRestore: the save is damaged" );
    if ( h.made != madeOf( e ) ) return fail( e, "trkRestore: the save is of another vehicle, soil or step" );
    // Once over the soil without touching anything, then for good.
    SoilOut vehicle = { NULL, 0, 0 };
    vehicleState( e, &vehicle, NULL );
    SoilIn first = in;
    first.n += vehicle.n;
    if ( first.n > size || soilRestore( &e->soil, &first, 0 ) || first.n != size ) return fail( e, "trkRestore: the save is for other cells or another number of tiles" );
    vehicleState( e, NULL, &in );
    soilRestore( &e->soil, &in, 1 );
    return 0;
}
