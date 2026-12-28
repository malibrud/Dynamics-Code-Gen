// Soil contact: tracks against a grid of soil columns.
//
// Stages 2 to 4 of docs/soil-contact-plan.md. Where ground_contact.h carries points
// of the vehicle to the terrain, this carries the vehicle to points of the
// terrain: the ground is a world-fixed grid of square cells, and each cell
// under a track is one column (soil.h). That is what lets the ground remember
// (friction that holds under a flowing belt, and ruts), and it makes the
// resolution a property of the ground instead of the pad.
//
// A TRACK IS A CHAIN OF CHORDS. A chord is a flat strip of underside: the
// parallelogram a + l (b - a) + e y, l in [0, 1], |e| <= hw, along the PIN LINE,
// with the pad face hPad below it. A shoe is one chord from its pin to the
// next, and the last one's to shoe 0's actual pin, wherever the band's closing
// constraint has let it get to (0.2 mm off is ordinary): a gap there drops a
// row of loaded cells each time it crosses their centres, 6 J a step on m113.
// An ALE belt is one chord per gap between contact stations, y being the
// hull's. Neighbours share an edge, so either kind of track is one continuous
// surface: no gaps between pads for a cell to blink through.
//
// ONE STEP:
//
//     soilContactBegin( sc );
//     soilAddBelts( sc, ... );  or  soilAddShoes( sc, ... );
//     soilContactSolve( sc, &stats );
//     soilApplyBelts( ... );    or  soilApplyShoes( ... );
//
// GEOMETRY. Over the column at X, the chord's underside is at height zt(X), and
// the sinkage is
//
//     z = h(X) + hPad sqrt( 1 + |grad h|^2 ) - zt(X)
//
// that is, the pad depth is applied by raising the ground, not by moving the
// chord. The raise belongs to the cell alone, so z is LINEAR in the chord's
// corners' heights and the force below stays exactly a gradient. It equals the
// pad's true depth where the pad lies along the ground. (Vertical sinkage, not
// normal depth: on a 15 degree slope the ground is 3.5% stiffer for it.)
//
// FORCES. Hold X fixed and move the chord; its material point at (l, e) moves
// by dP. Then
//
//     d zt = N . dP,          N = ( -dzt/dx, -dzt/dy, 1 )
//     d e  = -grad e . dP     (horizontal)
//
// so a column of energy density u(z, j), counted with weight w(e) over an area
// A, pushes the chord with exactly
//
//     A w p N   +   A u w'(e) grad e                                   normal
//    -A w ( tx, ty, tx dzt/dx + ty dzt/dy )                            shear
//
// The first line is minus the gradient of the energy held in the ground: the
// force is along the TRACK's normal, which is where climbing resistance comes
// from. Its second term is the one that is easy to leave out. A cell on the
// track's side edge counts by the fraction covered, w; as the track slides
// sideways that fraction changes, and so does the energy held, and unless
// something is charged for it a turning vehicle is given p^2/2ku for every
// square metre its edges sweep. It pushes each edge inward by u per metre, so on
// a track sunk evenly the two sides cancel, and one sliding sideways pays at the
// edge that leads and is paid back at the one that trails.
//
// SOIL THAT YIELDS adds one more charge at the side edge. A track sliding
// sideways presses down ground it did not cover before, and that takes work,
// D(zm) per square metre (soil.h), just as the nose does for ground ahead. The
// nose pays by itself, through N, because z grows there. At a side edge z starts
// deep and it is w that grows, so while it does, and only over ground the track
// has not covered yet, the edge force is
//
//     A D w'(e) grad e                                                 compaction
//
// on top of the A u w' grad e above. Unlike that one it is never paid back. Each
// cell remembers how much of it has been pressed, wm, so that A wm D(zm) summed
// over the ground is the work that went into it: soilRutsIn, the ground's
// own account of a run, against which what the vehicle paid can be checked.
//
// The shear lies along the TRACK'S FACE, and the slip soil.h is given is the track
// material's velocity through the same map, s = ( ux + uz dzt/dx, uy + uz dzt/dy ),
// so its power is -A w t.s. It has to be the face. Where the nose comes down on
// fresh soil the belt runs down and back along its own slope at vt, and passes
// the ground at vt - v cos: backward, so the nose PULLS even at no slip at all.
// Along the level ground the same belt moves at v - vt cos, forward, and the nose
// would drag. (Stage 2 used the ground's slope, for being a constant of the cell:
// what a stuck column adds up is then surely a displacement, while a shoe's own
// slope moves as it rocks. On rigid ground the two are the same but for the
// rocking, and m113 parked on 15 degrees holds as well either way.)
//
// A SHOE'S SLIP IS TAKEN FROM ITS POSITIONS, last step's to this one's, and not
// from its velocity. A shoe is reached through up to a whole band of pin joints,
// and velocity times dt misses a step's real motion by 1/2 dt^2 w^2 L at every
// one that is turning: always toward the previous pin, so it does not average
// out, and a column that is stuck keeps the sum for good. Parked on 15 degrees,
// m113's band read 1 to 2 mm a second of slip that was not there and walked
// 9 mm uphill to undo it. A belt station is not a material point and has no
// positions to difference; it is also not at the end of a chain.
//
// WHERE THEY GO. The point ( l, e ) moves with the chord's two ends and turns
// with y, so a force F there is (1-l) F on end a, l F on end b and the couple
// e y x F on whatever body carries y. (The shear acts at the pad FACE, r away
// from the pin line, and its slip is taken there.) A shoe takes all of it. A
// belt's ends are stations: the normal line goes to their conservative slot,
// because it is a function of the belt's shape and must not see the flow, the
// shear to their material slot, and the couple to the hull.
//
// The shear's LEVER ARM matters on soil. For a shoe to tip under a road wheel its
// pad face has to slide along the ground, and friction there holds it back: the
// shoe band's rut in loam is 39.5 mm deep with the arm and 46.4 without. (It is
// the arm's length that does it. Turned to the wrong side it gives 41.6.) A belt
// has no body to tip, but the chord between two stations turns, at a rate its
// ends' velocities give. So the pad face moves with that rate, and the arm's couple goes
// back to the two stations as a pair of forces across the chord, by the transpose:
// what the shear takes from the belt is exactly what it does on the pad face.
// Only for a belt with bending stiffness: one without cannot carry a couple.
// (belt_contact.h's pads do not do this.)
//
// STEEP CHORDS HAVE NO COLUMN. Where the belt turns up around an end roller a
// vertical column meets it at a grazing angle and then twice. Chords leaning
// more than 60 degrees are left out, and counted when they are under the
// surface. Vertical faces belong to 'profile' terrain.

#pragma once
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../model/kinematics.h"
#include "ground_contact.h"
#include "heightfield.h"
#include "soil.h"

typedef struct {
    double a[3], b[3];       // ends on the pin line, world
    double y[3];             // unit lateral direction, world
    double r[3];             // from the pin line to where the shear acts
    double ua[3], ub[3];     // material velocity there (r away), at the ends
    double uy[3];            // rate of y
    int    rides;            // the ends are material points (a shoe's, not a belt's)
    double hw, hPad;
    int    par;              // index into SoilContact::par
    // Out: forces on the ends and the couple on y's carrier.
    double fna[3], fnb[3], mn[3];    // normal, on the pin line
    double fta[3], ftb[3], mt[3];    // shear, r away from it
    // Set by the rasterizer.
    double zx, zy, face;     // slope of the underside, and its cosine
    double ex, ey;           // grad e
} SoilChord;

// One loaded cell of the step in progress.
typedef struct {
    int    slot, cell;       // tile slot in the grid, cell in the tile
    int    chord, soil;      // index into SoilContact::par's second dimension
    double l, e, z;
    double p;                // the pressure it answered with
} SoilHit;

// Per cell. 'pass' and 'hit' find the cell's entry in the current hit list; st
// is what the column remembers while loaded, valid if it was in 'step'; the
// rest it remembers for good.
typedef struct {
    unsigned  pass;
    int       hit;
    unsigned  step;
    float     wm;            // how much of the cell has been pressed to rut.zm (see soilContactSolve)
    SoilState st;
    SoilRut   rut;           // zp < 0: only zm is known yet (see soilRutWake)
} SoilCell;

typedef struct {
    long     gen;            // the tile fill this belongs to
    int      rutted;         // something in it has yielded
    int      listed;         // it is in SoilContact::changed; only a rutted one ever is
    SoilCell c[ HF_TILE * HF_TILE ];
} SoilTile;

// A TILE'S RUTS, PUT AWAY. Tiles come from a fixed pool and are recycled when the
// vehicle is far off; the surface can be fetched from the engine again, but the
// ruts are ours to keep. 3 KB a tile, to SOIL_ZM: a hundredth of a millimetre
// either way, 0.4 kPa when the track comes back.
#define SOIL_ZM   2e-5       // m a unit, so up to 1.3 m deep
#define SOIL_BINS 1024
typedef struct {
    int            ti, tj, next;
    unsigned short zm[ HF_TILE * HF_TILE ];
    unsigned char  wm[ HF_TILE * HF_TILE ];
    unsigned char  listed;
} SoilSaved;

typedef struct {
    double F[3], M[3];       // total on the vehicle, moment about the world origin
    double area;             // horizontal area in contact, weighted
    double zWorst;           // deepest pad-face sinkage
    int    nCell;            // cells carrying load
    double slip[2];          // slip speed, averaged by load: a parked track's creep
    double u;                // energy held in the ground, J
    double loss;             // power lost to damping and friction, W, >= 0
    double sink;             // power spent compacting soil, W, >= 0 ...
    double sinkEdge;         // ... the part of it paid at the side edges
    double edge;             // power the side edges take from the vehicle, W (either sign)
    double edgeGross;        // the same with every cell's sign dropped
    int    nSteep;           // submerged chords too steep for columns
    int    nVoid;            // cells with no ground, or no tile to put it in
} SoilStats;

#define SOIL_MAX_CHORD ( MODEL_MAX_BODIES + 4 * BELT_MAX_NODES * BELT_MAX_BELTS )
#define SOIL_MAX_PAR   ( MODEL_MAX_TRACKS + BELT_MAX_BELTS )

typedef struct {
    TileGrid   grid;
    SoilTile  *tile;         // parallel to grid.tile
    unsigned   pass;         // rasterizations so far
    unsigned   step;         // solves so far
    int        nchord, npar;
    SoilChord  chord[ SOIL_MAX_CHORD ];
    SoilColumn par[ SOIL_MAX_PAR ][ 1 + MODEL_MAX_SOILS ];    // per track, [0] rigid, then the soils
    unsigned char soilOf[ 256 ];                 // material index -> that second index
    SoilHit   *hit;
    int        nhit, maxHit;
    int        nwas;         // chords in the last solve, and where they were:
    double     was[ SOIL_MAX_CHORD ][3][3];      // a + r, b + r, y
    SoilSaved *saved;        // tiles put away, hashed by index
    int        nsaved, maxSaved, bin[ SOIL_BINS ];
    int        lost;         // tiles whose ruts found no memory
    int      (*changed)[2];  // tiles whose ruts have changed since they were last asked for (soil_engine.h)
    int        nchanged, maxChanged;
    int        keepShear;    // a study: a cell the track lifts off and comes back to is still sheared
} SoilContact;

static void soilContactFree( SoilContact *sc ) {
    tileGridFree( &sc->grid );
    free( sc->tile );
    free( sc->hit );
    free( sc->saved );
    free( sc->changed );
    memset( sc, 0, sizeof *sc );
}

static SoilSaved *soilFindSaved( const SoilContact *sc, int ti, int tj ) {
    int k = sc->bin[ hfHash( ti, tj ) % SOIL_BINS ];
    while ( k >= 0 && ( sc->saved[k].ti != ti || sc->saved[k].tj != tj ) ) k = sc->saved[k].next;
    return k < 0 ? NULL : &sc->saved[k];
}

// TileGrid's evict: the slot is about to hold another tile.
static void soilPutAway( void *user, int slot ) {
    SoilContact *sc = (SoilContact *)user;
    const HfTile *t = &sc->grid.tile[ slot ];
    const SoilTile *st = &sc->tile[ slot ];
    if ( st->gen != t->gen || !st->rutted ) return;
    SoilSaved *v = soilFindSaved( sc, t->ti, t->tj );
    if ( !v ) {
        if ( sc->nsaved == sc->maxSaved ) {
            const int m = sc->maxSaved ? 2 * sc->maxSaved : 64;
            SoilSaved *more = (SoilSaved *)realloc( sc->saved, m * sizeof *more );
            if ( !more ) { sc->lost++; return; }
            sc->saved = more;
            sc->maxSaved = m;
        }
        int *b = &sc->bin[ hfHash( t->ti, t->tj ) % SOIL_BINS ];
        v = &sc->saved[ sc->nsaved ];
        v->ti = t->ti; v->tj = t->tj;
        v->next = *b;
        *b = sc->nsaved++;
    }
    for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) {
        v->zm[q] = (unsigned short)fmin( st->c[q].rut.zm / SOIL_ZM + 0.5, 65535 );
        v->wm[q] = (unsigned char)( st->c[q].wm * 255 + 0.5 );
    }
    v->listed = (unsigned char)st->listed;
}

// Adds a tile to the list of changed ones. Without memory it is not listed, and
// the next change to it tries again.
static int soilList( SoilContact *sc, int ti, int tj ) {
    if ( sc->nchanged == sc->maxChanged ) {
        const int m = sc->maxChanged ? 2 * sc->maxChanged : 256;
        int (*more)[2] = realloc( sc->changed, m * sizeof *more );
        if ( !more ) return 0;
        sc->changed = more;
        sc->maxChanged = m;
    }
    sc->changed[ sc->nchanged ][0] = ti;
    sc->changed[ sc->nchanged++ ][1] = tj;
    return 1;
}

// The tile and what is remembered about its cells, both made on first touch.
// Every tile a SoilContact asks for comes through here.
static const HfTile *soilTileGet( SoilContact *sc, int ti, int tj, int *slot ) {
    const HfTile *t = tileGet( &sc->grid, ti, tj );
    if ( !t ) { *slot = -1; return NULL; }
    *slot = (int)( t - sc->grid.tile );
    SoilTile *st = &sc->tile[ *slot ];
    if ( st->gen != t->gen ) {                   // a new tile in this slot
        memset( st, 0, sizeof *st );
        st->gen = t->gen;
        const SoilSaved *v = soilFindSaved( sc, ti, tj );
        if ( v ) {
            st->rutted = 1;
            st->listed = v->listed;
            for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) if ( v->zm[q] ) {
                st->c[q].rut.zm = v->zm[q] * SOIL_ZM;
                st->c[q].rut.zp = -1;
                st->c[q].wm = v->wm[q] / 255.0f;
            }
        }
    }
    return t;
}

// The rut of a cell, worked out from its depth if that is all that was kept.
static SoilRut soilRutWake( const SoilColumn *c, const SoilRut *r ) { return r->zp < 0 ? soilRutAt( c, r->zm ) : *r; }

// Returns 0 on success. 'src' is copied; what its user points at must outlive
// the contact. SoilContact is large: keep it static.
static int soilContactInit( SoilContact *sc, const TerrainSource *src, double cs, int maxTiles ) {
    memset( sc, 0, sizeof *sc );
    if ( tileGridInit( &sc->grid, src, cs, maxTiles ) ) return 1;
    sc->maxHit = 4096;
    sc->tile = (SoilTile *)calloc( maxTiles, sizeof *sc->tile );
    sc->hit  = (SoilHit *)malloc( sc->maxHit * sizeof *sc->hit );
    if ( !sc->tile || !sc->hit ) { soilContactFree( sc ); return 1; }
    sc->grid.evict = soilPutAway;
    sc->grid.evictUser = sc;
    for ( int k = 0 ; k < SOIL_BINS ; k++ ) sc->bin[k] = -1;
    sc->step = 1;                                // so 'loaded last step' is never true of a zeroed cell
    return 0;
}

static void soilContactBegin( SoilContact *sc ) { sc->nchord = sc->npar = 0; }

// ---------------------------------------------------------------------------
// Rasterizing
// ---------------------------------------------------------------------------

// How much of a cell the strip covers sideways, and the derivative by e. A
// ramp one cell wide centred on the edge, so a strip's total width is right
// wherever it lies on the grid.
static double soilCover( double e, double hw, double cs, double *dw ) {
    const double w = ( hw - fabs( e ) ) / cs + 0.5;
    *dw = 0;
    if ( w >= 1 ) return 1;
    if ( w <= 0 ) return 0;
    *dw = e > 0 ? -1.0 / cs : 1.0 / cs;
    return w;
}

// Finds every cell with a chord below its surface, each once, keeping the
// deepest chord. Reads columns' states never, so an energy query can run it
// between steps.
static int soilRasterize( SoilContact *sc, int *nSteep, int *nVoid ) {
    TileGrid *g = &sc->grid;
    const double cs = g->cs;
    tileGridBeginStep( g );
    sc->pass++;
    sc->nhit = 0;
    *nSteep = *nVoid = 0;
    for ( int k = 0 ; k < sc->nchord ; k++ ) {
        SoilChord *c = &sc->chord[k];
        const double d[3] = { c->b[0]-c->a[0], c->b[1]-c->a[1], c->b[2]-c->a[2] };
        const double *y = c->y;
        const double det = d[0]*y[1] - d[1]*y[0];            // vertical part of d x y
        const double len = sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
        if ( det < 0.5 * len || len < 1e-9 ) {
            // Facing up (the upper run) or too steep. Only the second is worth
            // a word, and only if it is in the ground.
            if ( det > 0 ) {
                const int ci = hfCellOf( 0.5*( c->a[0]+c->b[0] ), cs ), cj = hfCellOf( 0.5*( c->a[1]+c->b[1] ), cs );
                int slot;
                const HfTile *t = soilTileGet( sc, hfTileOf( ci ), hfTileOf( cj ), &slot );
                const int q = ( ci - hfTileOf( ci ) * HF_TILE ) + HF_TILE * ( cj - hfTileOf( cj ) * HF_TILE );
                if ( t && 0.5*( c->a[2]+c->b[2] ) - c->hPad < t->zBase + t->cell[q].h - fmax( sc->tile[ slot ].c[q].rut.zp, 0 ) ) ( *nSteep )++;
            }
            continue;
        }
        const double id = 1.0 / det;
        c->zx = ( d[2]*y[1] - d[1]*y[2] ) * id;
        c->zy = ( d[0]*y[2] - d[2]*y[0] ) * id;
        c->face = 1.0 / sqrt( 1.0 + c->zx * c->zx + c->zy * c->zy );
        c->ex = -d[1] * id;
        c->ey =  d[0] * id;
        const double hw = c->hw + 0.5 * cs;                  // the cover ramp's outer end
        const double rx = hw * fabs( y[0] ), ry = hw * fabs( y[1] );
        const int i0 = (int)ceil(  ( fmin( c->a[0], c->b[0] ) - rx ) / cs - 0.5 );
        const int i1 = (int)floor( ( fmax( c->a[0], c->b[0] ) + rx ) / cs - 0.5 );
        const int j0 = (int)ceil(  ( fmin( c->a[1], c->b[1] ) - ry ) / cs - 0.5 );
        const int j1 = (int)floor( ( fmax( c->a[1], c->b[1] ) + ry ) / cs - 0.5 );
        for ( int j = j0 ; j <= j1 ; j++ ) {
            const int tj = hfTileOf( j );
            const HfTile *t = NULL;
            int tiHave = 0, slot = -1;
            for ( int i = i0 ; i <= i1 ; i++ ) {
                const double px = ( i + 0.5 ) * cs - c->a[0], py = ( j + 0.5 ) * cs - c->a[1];
                const double e = c->ex * px + c->ey * py;
                if ( fabs( e ) >= hw ) continue;
                // A hair past either end: a cell on the shared edge of two
                // chords must not fall between them to rounding. It is then
                // found twice, and kept once.
                const double l = ( px * y[1] - py * y[0] ) * id;
                if ( l < -1e-9 || l > 1 + 1e-9 ) continue;
                const int ti = hfTileOf( i );
                if ( slot < 0 || ti != tiHave ) {
                    t = soilTileGet( sc, ti, tj, &slot );
                    tiHave = ti;
                }
                if ( slot < 0 ) { ( *nVoid )++; continue; }
                const int q = ( i - ti * HF_TILE ) + HF_TILE * ( j - tj * HF_TILE );
                const double z = t->zBase + t->cell[q].h + c->hPad * t->cell[q].lift
                               - ( c->a[2] + l * d[2] + e * y[2] );
                if ( z <= 0 ) continue;
                SoilCell *sq = &sc->tile[ slot ].c[q];
                SoilHit *h;
                if ( sq->pass == sc->pass ) {
                    h = &sc->hit[ sq->hit ];
                    if ( z <= h->z ) continue;
                } else {
                    if ( sc->nhit == sc->maxHit ) {
                        SoilHit *more = (SoilHit *)realloc( sc->hit, 2 * sc->maxHit * sizeof *more );
                        if ( !more ) return 1;
                        sc->hit = more;
                        sc->maxHit *= 2;
                    }
                    sq->pass = sc->pass;
                    sq->hit = sc->nhit;
                    h = &sc->hit[ sc->nhit++ ];
                    h->slot = slot;
                    h->cell = q;
                    h->soil = sc->soilOf[ t->mat[q] ];
                }
                h->chord = k;
                h->l = l;
                h->e = e;
                h->z = z;
            }
        }
    }
    return 0;
}

static void soilPointVel( const SoilChord *c, const SoilHit *h, double u[3] ) {
    for ( int k = 0 ; k < 3 ; k++ ) u[k] = ( 1.0 - h->l ) * c->ua[k] + h->l * c->ub[k] + h->e * c->uy[k];
}

// Slip of the track over the column: the chord material's velocity through the
// transpose of the map that carries shear stress to force.
static void soilSlip( const SoilChord *c, const SoilHit *h, double s[2] ) {
    double u[3];
    soilPointVel( c, h, u );
    s[0] = u[0] + c->zx * u[2];
    s[1] = u[1] + c->zy * u[2];
}

// ---------------------------------------------------------------------------
// The step
// ---------------------------------------------------------------------------

// Replaces the velocities of chords that ride on material by what their
// positions did in the time 'dt' since the last solve; 'keep' remembers where
// they are now, for the next one.
static void soilTrackMotion( SoilContact *sc, double dt, int keep ) {
    const int have = sc->nwas == sc->nchord;
    for ( int n = 0 ; n < sc->nchord ; n++ ) {
        SoilChord *c = &sc->chord[n];
        double now[3][3], *u[3] = { c->ua, c->ub, c->uy };
        if ( !c->rides ) continue;
        for ( int k = 0 ; k < 3 ; k++ ) { now[0][k] = c->a[k] + c->r[k]; now[1][k] = c->b[k] + c->r[k]; now[2][k] = c->y[k]; }
        if ( have && dt > 0 )
            for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) u[i][k] = ( now[i][k] - sc->was[n][i][k] ) / dt;
        if ( keep ) memcpy( sc->was[n], now, sizeof now );
    }
    if ( keep ) sc->nwas = sc->nchord;
}

// Evaluates every loaded column once, advances its state, and leaves the
// forces on the chords. MUTATES THE GROUND: exactly one call per step.
// Returns 0, or 1 if memory ran out.
static int soilContactSolve( SoilContact *sc, SoilStats *out ) {
    SoilStats S;
    memset( &S, 0, sizeof S );
    for ( int k = 0 ; k < sc->nchord ; k++ ) {
        SoilChord *c = &sc->chord[k];
        for ( int i = 0 ; i < 3 ; i++ ) c->fna[i] = c->fnb[i] = c->fta[i] = c->ftb[i] = c->mn[i] = c->mt[i] = 0;
    }
    if ( soilRasterize( sc, &S.nSteep, &S.nVoid ) ) return 1;
    soilTrackMotion( sc, sc->npar ? sc->par[0][0].dt : 0, 1 );
    sc->step++;
    const double cs = sc->grid.cs, A = cs * cs;
    double Sp = 0;
    for ( int n = 0 ; n < sc->nhit ; n++ ) {
        SoilHit *h = &sc->hit[n];
        SoilChord *c = &sc->chord[ h->chord ];
        SoilCell *q = &sc->tile[ h->slot ].c[ h->cell ];
        double dw;
        const double w = soilCover( h->e, c->hw, cs, &dw );
        // Newly loaded: at rest where it is. Coming down from above, z is one
        // step's travel and this skips nothing; slid under from the side, the
        // cell is already deep, and its depth is not a speed.
        const int fresh = q->step != sc->step - 1;
        if ( fresh ) {
            const double g = sc->par[ c->par ][ h->soil ].keep ? q->st.g : 0;
            memset( &q->st, 0, sizeof q->st );
            q->st.z = h->z;
            q->st.g = g;
        }
        q->step = sc->step;

        double s[2], u[3], fc = 0;
        SoilAnswer a;
        const SoilColumn *par = &sc->par[ c->par ][ h->soil ];
        soilSlip( c, h, s );
        if ( q->rut.zp < 0 ) q->rut = soilRutWake( par, &q->rut );
        soilColumnStepOn( par, &q->st, &q->rut, h->z, s, c->face, &a );
        h->p = a.p;
        // A track that has slid partly off a cell and sinks further presses only
        // what is still under it. The cell has one depth to remember, so wm drops
        // to what keeps wm D(zm) the work that went in; covering the rest again
        // then pays for the difference.
        if ( a.sunk > 0 && w < q->wm ) q->wm = (float)( ( q->wm * ( q->rut.d - a.sunk ) + w * a.sunk ) / q->rut.d );
        if ( par->B > 0 ) sc->tile[ h->slot ].rutted = 1;
        if ( a.sunk > 0 && !sc->tile[ h->slot ].listed )
            sc->tile[ h->slot ].listed = soilList( sc, sc->grid.tile[ h->slot ].ti, sc->grid.tile[ h->slot ].tj );

        // The rate at which the edge takes the cell over. grad e is across the
        // chord, so a belt's flow drops out of it. New ground costs its
        // compaction; sinking costs it over what is covered already. (A cell
        // first met deep, at the edge, is covered by next to nothing.)
        double wRate = 0;
        if ( dw != 0 ) {
            soilPointVel( c, h, u );
            wRate = -dw * ( c->ex * u[0] + c->ey * u[1] );
        }
        if ( w > q->wm ) {
            if ( wRate > 0 && par->dt > 0 ) {
                fc = A * q->rut.d * dw;
                S.sinkEdge += A * q->rut.d * wRate;
            }
            q->wm = (float)w;
        }
        if ( !fresh && par->dt > 0 ) S.sink += A * w * a.sunk / par->dt;

        const double fp = A * w * a.p, fe = A * a.u * dw + fc, ft = -A * w;
        const double fn[3] = { -c->zx * fp + c->ex * fe, -c->zy * fp + c->ey * fe, fp };
        const double fs[3] = { ft * a.t[0], ft * a.t[1], ft * ( c->zx * a.t[0] + c->zy * a.t[1] ) };
        for ( int k = 0 ; k < 3 ; k++ ) {
            c->fna[k] += ( 1.0 - h->l ) * fn[k];
            c->fnb[k] += h->l * fn[k];
            c->fta[k] += ( 1.0 - h->l ) * fs[k];
            c->ftb[k] += h->l * fs[k];
            S.F[k] += fn[k] + fs[k];
        }
        const double *y = c->y;
        double P[3];
        for ( int k = 0 ; k < 3 ; k++ ) P[k] = c->a[k] + h->l * ( c->b[k] - c->a[k] ) + h->e * y[k];
        const double R[3] = { P[0] + c->r[0], P[1] + c->r[1], P[2] + c->r[2] };
        for ( int k = 0 ; k < 3 ; k++ ) {
            const int i = ( k + 1 ) % 3, j = ( k + 2 ) % 3;
            c->mn[k] += h->e * ( y[i]*fn[j] - y[j]*fn[i] );
            c->mt[k] += h->e * ( y[i]*fs[j] - y[j]*fs[i] );
            S.M[k]   += P[i]*fn[j] - P[j]*fn[i] + R[i]*fs[j] - R[j]*fs[i];
        }

        if ( a.p > 0 ) S.area += A * w;
        S.u    += A * w * a.u;
        S.loss += A * w * a.loss;
        if ( dw != 0 ) {
            const double pe = A * a.u * wRate;
            S.edge += pe;
            S.edgeGross += fabs( pe );
        }
        const double load = A * w * a.p;
        Sp += load;
        for ( int k = 0 ; k < 2 ; k++ ) S.slip[k] += load * s[k];
        if ( h->z > S.zWorst ) S.zWorst = h->z;
        if ( w > 0 && a.p > 0 ) S.nCell++;
    }
    S.sink += S.sinkEdge;
    if ( Sp > 0 ) for ( int k = 0 ; k < 2 ; k++ ) S.slip[k] /= Sp;
    if ( out ) *out = S;
    return 0;
}

// Energy the ground would hold with the chords where they are now, the columns
// unchanged: for budgets and for the gradient check. 'tau' is how long ago the
// last solve was (half a step, at the end of one); the bristles are stretched
// by what the chords have moved since, or left alone if it is 0.
static double soilContactEnergy( SoilContact *sc, double tau ) {
    int a, b;
    double U = 0;
    const double cs = sc->grid.cs;
    if ( soilRasterize( sc, &a, &b ) ) return 0;
    soilTrackMotion( sc, tau, 0 );
    for ( int n = 0 ; n < sc->nhit ; n++ ) {
        const SoilHit *h = &sc->hit[n];
        const SoilChord *c = &sc->chord[ h->chord ];
        const SoilCell *q = &sc->tile[ h->slot ].c[ h->cell ];
        double dw, s[2], jx = 0, jy = 0;
        if ( q->step == sc->step ) {
            soilSlip( c, h, s );
            jx = q->st.jx + tau * s[0];
            jy = q->st.jy + tau * s[1];
        }
        const SoilColumn *par = &sc->par[ c->par ][ h->soil ];
        const SoilRut r = soilRutWake( par, &q->rut );
        U += cs * cs * soilCover( h->e, c->hw, cs, &dw ) * soilColumnEnergy( par, &r, h->z, jx, jy );
    }
    return U;
}

// ---------------------------------------------------------------------------
// What the ground shows
// ---------------------------------------------------------------------------

typedef struct {
    double area;             // ground that has yielded, m^2
    double work;             // compaction work in it, J
    double rut, rutMax;      // depth left after unloading: mean over that area, and the deepest
    double pressed;          // mean depth it was pressed to
} SoilRuts;

static void soilRutAdd( const SoilContact *sc, const SoilColumn *par, SoilRuts *R, const SoilRut *r, double w ) {
    if ( r->zm <= 0 || w <= 0 ) return;
    const double A = sc->grid.cs * sc->grid.cs * w;
    const SoilRut q = soilRutWake( par, r );
    if ( q.zp <= 0 ) return;
    R->area += A;
    R->work += A * q.d;
    R->rut  += A * q.zp;
    R->pressed += A * q.zm;
    R->rutMax = fmax( R->rutMax, q.zp );
}

// Every rut with its cell's centre in x0 <= x < x1, tiles put away included.
// Of those only the depth is kept, not the material, so for them the soil is
// taken to be 'soil' (an index as in par); tiles in use know their own. The
// parameters are the last step's first track's.
static SoilRuts soilRutsIn( const SoilContact *sc, double x0, double x1, int soil ) {
    SoilRuts R;
    memset( &R, 0, sizeof R );
    const double cs = sc->grid.cs;
    for ( int k = 0 ; k < sc->grid.maxTiles + sc->nsaved ; k++ ) {
        const int live = k < sc->grid.maxTiles;
        const HfTile *t = live ? &sc->grid.tile[k] : NULL;
        const SoilSaved *v = live ? NULL : &sc->saved[ k - sc->grid.maxTiles ];
        if ( live && ( !t->used || sc->tile[k].gen != t->gen || !sc->tile[k].rutted ) ) continue;
        if ( v ) {                               // out of date if the tile has come back
            int back = 0;
            for ( int m = 0 ; m < sc->grid.maxTiles && !back ; m++ )
                back = sc->grid.tile[m].used && sc->grid.tile[m].ti == v->ti && sc->grid.tile[m].tj == v->tj
                    && sc->tile[m].gen == sc->grid.tile[m].gen;
            if ( back ) continue;
        }
        const int ti = live ? t->ti : v->ti;
        for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) {
            const double x = ( ti * HF_TILE + q % HF_TILE + 0.5 ) * cs;
            if ( x < x0 || x >= x1 ) continue;
            if ( live ) soilRutAdd( sc, &sc->par[0][ sc->soilOf[ t->mat[q] ] ], &R, &sc->tile[k].c[q].rut, sc->tile[k].c[q].wm );
            else {
                const SoilRut r = { v->zm[q] * SOIL_ZM, -1, 0 };
                soilRutAdd( sc, &sc->par[0][ soil ], &R, &r, v->wm[q] / 255.0 );
            }
        }
    }
    if ( R.area > 0 ) { R.rut /= R.area; R.pressed /= R.area; }
    return R;
}

// What lies under the first 'nchord' chords, a line per row of cells across the
// track: x from xh, sinkage, rut depth, mean elastic pressure. For looking at.
static void soilPrintProfile( SoilContact *sc, int nchord, double xh ) {
    int a, b, lo = 1 << 30, hi = -( 1 << 30 );
    if ( soilRasterize( sc, &a, &b ) ) return;
    for ( int pass = 0, i = 0 ; pass == 0 || i <= hi ; pass++ ) {
        double n = 0, z = 0, zp = 0, p = 0;
        for ( int k = 0 ; k < sc->nhit ; k++ ) {
            const SoilHit *h = &sc->hit[k];
            const int ci = sc->grid.tile[ h->slot ].ti * HF_TILE + h->cell % HF_TILE;
            if ( h->chord >= nchord ) continue;
            if ( pass == 0 ) { lo = ci < lo ? ci : lo; hi = ci > hi ? ci : hi; }
            if ( pass == 0 || ci != i ) continue;
            const SoilRut *r = &sc->tile[ h->slot ].c[ h->cell ].rut;
            n++; z += h->z; zp += r->zp;
            p += sc->par[0][ h->soil ].ku * fmax( h->z - r->zp, 0 );
        }
        if ( n > 0 ) printf( "    %+7.3f  %7.2f %7.2f %7.1f\n", ( i + 0.5 ) * sc->grid.cs - xh, 1e3 * z / n, 1e3 * zp / n, 1e-3 * p / n );
        i = pass == 0 ? lo : i + 1;
    }
}

// The mean rut depth of every metre from x0 to x1, on one line.
static void soilRutsPrint( const SoilContact *sc, double x0, double x1, int soil ) {
    printf( "    rut by the metre from x %+.2f, mm:", x0 );
    for ( double x = x0 ; x + 1 <= x1 + 1e-9 ; x += 1 ) printf( " %.1f", 1e3 * soilRutsIn( sc, x, x + 1, soil ).rut );
    printf( "\n" );
}

// How far to raise the chords so that they just touch the ground, ruts and all
// (negative: they are clear and have to come down), and what stretch of x they
// then lie on. Vertical sinkage moves one for one with the chords, so one look
// from 'reach' below is enough. Mutates nothing but the chords, which are left
// lowered: begin again. Returns 0 if there is ground within reach.
static int soilFirstTouch( SoilContact *sc, double reach, double *raise, double *x0, double *x1 ) {
    int a, b;
    double worst = -1e30;
    for ( int n = 0 ; n < sc->nchord ; n++ ) { sc->chord[n].a[2] -= reach; sc->chord[n].b[2] -= reach; }
    if ( soilRasterize( sc, &a, &b ) ) return 1;
    for ( int pass = 0 ; pass < 2 ; pass++ ) {
        *x0 = 1e30; *x1 = -1e30;
        for ( int n = 0 ; n < sc->nhit ; n++ ) {
            const SoilHit *h = &sc->hit[n];
            const SoilCell *q = &sc->tile[ h->slot ].c[ h->cell ];
            const SoilRut r = soilRutWake( &sc->par[ sc->chord[ h->chord ].par ][ h->soil ], &q->rut );
            if ( pass == 0 ) { worst = fmax( worst, h->z - r.zp ); continue; }
            if ( h->z - r.zp < worst - 0.01 ) continue;      // the part within a centimetre of it
            const int i = sc->grid.tile[ h->slot ].ti * HF_TILE + h->cell % HF_TILE;
            *x0 = fmin( *x0, i * sc->grid.cs );
            *x1 = fmax( *x1, ( i + 1 ) * sc->grid.cs );
        }
    }
    *raise = worst - reach;
    return sc->nhit == 0;
}

// ---------------------------------------------------------------------------
// Tracks to chords, and back
// ---------------------------------------------------------------------------

// The pad engine's parameters, which are per corner-equivalent, spread over
// the area one stands for: a quarter of a pitch by the pad's width. So 'kn',
// the supported mass and the friction impulse's mass mean what they mean in
// ground_contact.h, and rigid cells are the same ground as pads on it.
static SoilColumn soilColumnParams( const GroundContactParams *gp, const ModelGround *gnd, double pitch, double width ) {
    SoilColumn c;
    const double ia = 4.0 / ( pitch * width );
    memset( &c, 0, sizeof c );
    c.ku = ia * gp->gain * gnd->kn;
    c.cn = 2.0 * gp->zeta * sqrt( c.ku * ia * gp->mEff );
    c.zRamp = gp->gRamp;
    if ( gp->enableFriction && gnd->mu > 0 ) {
        c.mu = gnd->mu;
        c.kt = gp->ktFrac * c.ku;
        c.ct = 2.0 * gp->zeta * sqrt( c.kt * ia * gp->mEff );
        if ( gp->dt > 0 && gp->mImpulse > 0 ) c.ct /= 1.0 + c.ct * gp->dt / ( ia * gp->mImpulse );
    }
    c.dt = gp->dt;
    return c;
}

// One track's columns: the rigid one the model's ground describes, and one for
// each soil, whose Bekker modulus depends on the track's width. A vehicle too light
// to press with several times SOIL_HOLD would find nothing to pull on, so for one
// the ground lets go at a fifth of its mean pressure (m113's is some 60 kPa).
static void soilSetParams( SoilContact *sc, const Model *mdl, const GroundContactParams *gp, double pitch, double width ) {
    SoilColumn *par = sc->par[ sc->npar ];
    const double *G = mdl->gravity, mean = gp->mEff * sqrt( G[0]*G[0] + G[1]*G[1] + G[2]*G[2] ) * 4.0 / ( pitch * width );
    par[0] = soilColumnParams( gp, &mdl->ground, pitch, width );
    for ( int k = 0 ; k < mdl->ground.nsoil ; k++ ) {
        const ModelSoil *so = &mdl->ground.soil[k];
        ModelGround g;
        g.kn = 0.25 * pitch * width * so->ku;
        g.mu = mdl->ground.mu;
        par[ 1 + k ] = soilColumnParams( gp, &g, pitch, width );
        soilColumnYields( &par[ 1 + k ], so->kc / width + so->kphi, so->n );
        if ( so->K > 0 && par[ 1 + k ].mu > 0 ) {      // friction is on at all
            par[ 1 + k ].mu  = tan( so->phi );
            par[ 1 + k ].coh = so->c;
            par[ 1 + k ].K   = so->K;
            par[ 1 + k ].hold = fmin( SOIL_HOLD, 0.2 * mean );
            par[ 1 + k ].keep = sc->keepShear;
        }
    }
}

// The stiffest ground a track of this pitch and width can meet, per
// corner-equivalent like 'kn': what the step has to resolve.
static double soilStiffest( const ModelGround *g, double pitch, double width ) {
    double kn = g->kn;
    for ( int k = 0 ; k < g->nsoil ; k++ ) kn = fmax( kn, 0.25 * pitch * width * g->soil[k].ku );
    return kn;
}

// Is this soil one a track this wide can load and unload without gaining
// energy, down to a metre?
static int soilCheckSoils( const ModelGround *g, const char *name, double width, char *err, int errSize ) {
    for ( int k = 0 ; k < g->nsoil ; k++ ) {
        const ModelSoil *so = &g->soil[k];
        const double B = so->kc / width + so->kphi;
        if ( B > 0 && ( so->n < 1 || so->n * B <= so->ku ) ) continue;
        snprintf( err, errSize, "ground: soil %d under '%s': kc/b + kphi = %.4g kN/m^(n+2) for b = %g m %s", so->mat, name, 1e-3 * B, width,
                  B > 0 ? "is stiffer going down than ku is coming back up" : "is not positive" );
        return 1;
    }
    return 0;
}

// Returns 0 if the model can stand on cells of this size.
static int soilContactCheckModel( const Model *mdl, double cs, char *err, int errSize ) {
    if ( mdl->ground.has && mdl->ground.kn <= 0 ) {
        snprintf( err, errSize, "ground: kn must be positive (got %g)", mdl->ground.kn );
        return 1;
    }
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[t];
        if ( !tr->hasPad ) continue;
        if ( !tr->hasFext ) {
            snprintf( err, errSize, "track '%s': shoes need 'fext 1' to receive ground forces", tr->name );
            return 1;
        }
        if ( tr->padWid < cs ) {
            snprintf( err, errSize, "track '%s': pads %g m wide on %g m cells", tr->name, tr->padWid, cs );
            return 1;
        }
        if ( soilCheckSoils( &mdl->ground, tr->name, tr->padWid, err, errSize ) ) return 1;
    }
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) {
        const ModelBelt *mb = &mdl->belt[b];
        if ( !mb->hasPad ) continue;
        if ( !mdl->body[ mb->d.root ].hasFext ) {
            snprintf( err, errSize, "belt '%s': body %d, its hull, needs 'fext 1': ground forces off the belt's "
                                    "centre line reach it as a couple", mb->d.name, mb->d.root );
            return 1;
        }
        if ( mb->padWid < cs ) {
            snprintf( err, errSize, "belt '%s': %g m wide on %g m cells", mb->d.name, mb->padWid, cs );
            return 1;
        }
        if ( soilCheckSoils( &mdl->ground, mb->d.name, mb->padWid, err, errSize ) ) return 1;
    }
    return 0;
}

static void soilRotToWorld( double X[6][6], const double v[3], double out[3] ) {   // E^T v
    for ( int k = 0 ; k < 3 ; k++ ) out[k] = X[0][k]*v[0] + X[1][k]*v[1] + X[2][k]*v[2];
}

// How far the pad face is from the pin line, for the shear's lever arm.
static double soilBeltPad( const ModelBelt *mb ) { return mb->d.EI > 0 ? mb->padZ : 0; }

// The pad face of a belt's chord: its direction t, the arm r from the pin line to
// the face, and that arm's rate ru from the ends' velocities on the pin line.
//     r = z (t x y),     t' = ( ub - ua ) / L  less its part along t
static void soilBeltArm( const SoilChord *c, double z, double t[3], double r[3], double ru[3] ) {
    double L = 0, dt[3], along = 0;
    for ( int k = 0 ; k < 3 ; k++ ) { t[k] = c->b[k] - c->a[k]; L += t[k] * t[k]; }
    L = sqrt( L );
    for ( int k = 0 ; k < 3 ; k++ ) { t[k] /= L; dt[k] = ( c->ub[k] - c->ua[k] ) / L; along += t[k] * dt[k]; }
    for ( int k = 0 ; k < 3 ; k++ ) dt[k] -= along * t[k];
    for ( int k = 0 ; k < 3 ; k++ ) {
        const int i = ( k + 1 ) % 3, j = ( k + 2 ) % 3;
        r[k]  = z * ( t[i] * c->y[j] - t[j] * c->y[i] );
        ru[k] = z * ( dt[i] * c->y[j] - dt[j] * c->y[i] + t[i] * c->uy[j] - t[j] * c->uy[i] );
    }
}

// Its transpose: the shear F at the pad face as forces -g, +g on the chord's
// ends, and a couple m on what carries y. F . ru = g . ( ub - ua ) + m . omega.
static void soilBeltArmBack( const SoilChord *c, double z, const double F[3], double g[3], double m[3] ) {
    double L = 0, t[3], yF[3], Ft[3], along = 0;
    for ( int k = 0 ; k < 3 ; k++ ) { t[k] = c->b[k] - c->a[k]; L += t[k] * t[k]; }
    L = sqrt( L );
    for ( int k = 0 ; k < 3 ; k++ ) t[k] /= L;
    for ( int k = 0 ; k < 3 ; k++ ) {
        const int i = ( k + 1 ) % 3, j = ( k + 2 ) % 3;
        yF[k] = c->y[i] * F[j] - c->y[j] * F[i];
        Ft[k] = F[i] * t[j] - F[j] * t[i];
        along += t[k] * yF[k];
    }
    for ( int k = 0 ; k < 3 ; k++ ) {
        const int i = ( k + 1 ) % 3, j = ( k + 2 ) % 3;
        g[k] = z * ( yF[k] - along * t[k] ) / L;
        m[k] = z * ( c->y[i] * Ft[j] - c->y[j] * Ft[i] );
    }
}

// Chords of every belt, from the generated station export.
static void soilAddBelts( SoilContact *sc, const Model *mdl, const GroundContactParams *gp,
                          double Xa[][6][6], double v[][6], const double *pos, const double *vel ) {
    int s0 = 0;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) {
        const ModelBelt *mb = &mdl->belt[b];
        const int n = mb->d.nsta, root = mb->d.root;
        if ( mb->hasPad ) {
            double y[3], om[3];
            const double ey[3] = { 0, 1, 0 };
            soilRotToWorld( Xa[ root ], ey, y );
            soilRotToWorld( Xa[ root ], v[ root ], om );
            const double uy[3] = { om[1]*y[2] - om[2]*y[1], om[2]*y[0] - om[0]*y[2], om[0]*y[1] - om[1]*y[0] };
            soilSetParams( sc, mdl, gp, mb->pitch, mb->padWid );
            for ( int s = 0 ; s + 1 < n ; s++ ) {
                SoilChord *c = &sc->chord[ sc->nchord++ ];
                const double *p = pos + 3 * ( s0 + s ), *u = vel + 3 * ( s0 + s );
                for ( int k = 0 ; k < 3 ; k++ ) {
                    c->a[k] = p[k]; c->b[k] = p[ 3 + k ];
                    c->ua[k] = u[k]; c->ub[k] = u[ 3 + k ];
                    c->y[k] = y[k]; c->uy[k] = uy[k];
                }
                double t[3], ru[3];
                soilBeltArm( c, soilBeltPad( mb ), t, c->r, ru );
                for ( int k = 0 ; k < 3 ; k++ ) { c->ua[k] += ru[k]; c->ub[k] += ru[k]; }
                c->hw = 0.5 * mb->padWid;
                c->hPad = -mb->padZ;
                c->rides = 0;
                c->par = sc->npar;
            }
            sc->npar++;
        }
        s0 += n;
    }
}

// The forces soilContactSolve left on the belts' chords, into fext. Call with
// nothing else having been added between.
static void soilApplyBelts( const SoilContact *sc, const Model *mdl, double *fext ) {
    double *fsta = fext + 6 * mdl->nbod;
    int s0 = 0, n = 0;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) {
        const ModelBelt *mb = &mdl->belt[b];
        if ( mb->hasPad ) {
            for ( int s = 0 ; s + 1 < mb->d.nsta ; s++, n++ ) {
                const SoilChord *c = &sc->chord[n];
                double *f = fsta + 6 * ( s0 + s ), g[3], m[3];
                const double F[3] = { c->fta[0] + c->ftb[0], c->fta[1] + c->ftb[1], c->fta[2] + c->ftb[2] };
                soilBeltArmBack( c, soilBeltPad( mb ), F, g, m );
                for ( int k = 0 ; k < 3 ; k++ ) {
                    f[k]     += c->fna[k];
                    f[3 + k] += c->fta[k] - g[k];
                    f[6 + k] += c->fnb[k];
                    f[9 + k] += c->ftb[k] + g[k];
                    fext[ 6 * mb->d.root + k ] += c->mn[k] + c->mt[k] + m[k];
                }
            }
        }
        s0 += mb->d.nsta;
    }
}

// The body a shoe chord's far end rides on: the shoe itself, whose far pin is
// the next one's by construction, but for the last, which ends on shoe 0.
static int soilShoeEnd( const ModelTrack *tr, int i ) { return tr->shoe0 + ( i + 1 == tr->shoes ? 0 : i ); }

// Chords of every shoe band: each shoe from its own pin to the next one's.
static void soilAddShoes( SoilContact *sc, const Model *mdl, const GroundContactParams *gp,
                          double Xa[][6][6], double v[][6] ) {
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[t];
        if ( !tr->hasPad ) continue;
        soilSetParams( sc, mdl, gp, tr->linkLen, tr->padWid );
        for ( int i = 0 ; i < tr->shoes ; i++ ) {
            const int j = tr->shoe0 + i;
            SoilChord *c = &sc->chord[ sc->nchord++ ];
            const double ey[3] = { 0, 1, 0 };
            // Body-frame velocities: the near pin's, the far one's if it is this
            // shoe's own, and the turning of the lever arm to the pad face.
            const double *w = v[j], *vo = v[j] + 3;
            const double vf[3] = { vo[0], vo[1] + w[2] * tr->linkLen, vo[2] - w[1] * tr->linkLen };
            const double wr[3] = { w[1] * tr->padZ, -w[0] * tr->padZ, 0 };
            const int jb = soilShoeEnd( tr, i );
            double ur[3];
            xformOrigin( Xa[j], c->a );
            soilRotToWorld( Xa[j], vo, c->ua );
            soilRotToWorld( Xa[j], wr, ur );
            if ( jb == j ) {
                for ( int k = 0 ; k < 3 ; k++ ) c->b[k] = c->a[k] + Xa[j][0][k] * tr->linkLen;
                soilRotToWorld( Xa[j], vf, c->ub );
            } else {
                xformOrigin( Xa[ jb ], c->b );
                soilRotToWorld( Xa[ jb ], v[ jb ] + 3, c->ub );
            }
            for ( int k = 0 ; k < 3 ; k++ ) {
                c->r[k] = Xa[j][2][k] * tr->padZ;
                c->ua[k] += ur[k];
                c->ub[k] += ur[k];
            }
            soilRotToWorld( Xa[j], ey, c->y );
            const double wy[3] = { -w[2], 0, w[0] };        // w x y, body frame
            soilRotToWorld( Xa[j], wy, c->uy );
            c->hw = 0.5 * tr->padWid;
            c->hPad = -tr->padZ;
            c->rides = 1;
            c->par = sc->npar;
        }
        sc->npar++;
    }
}

static void soilApplyShoes( const SoilContact *sc, const Model *mdl, double *fext ) {
    int n = 0;
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[t];
        if ( !tr->hasPad ) continue;
        for ( int i = 0 ; i < tr->shoes ; i++, n++ ) {
            const SoilChord *c = &sc->chord[n];
            double *f = fext + 6 * ( tr->shoe0 + i ), *g = fext + 6 * soilShoeEnd( tr, i );
            for ( int k = 0 ; k < 3 ; k++ ) {
                const int p = ( k + 1 ) % 3, q = ( k + 2 ) % 3;
                // Each end's force at its pin, on the body whose pin it is; the
                // couples, the shear's lever arm among them, on the shoe.
                f[k] += c->mn[k] + c->mt[k]
                      + c->r[p] * ( c->fta[q] + c->ftb[q] ) - c->r[q] * ( c->fta[p] + c->ftb[p] )
                      + c->a[p] * ( c->fna[q] + c->fta[q] ) - c->a[q] * ( c->fna[p] + c->fta[p] );
                g[k] += c->b[p] * ( c->fnb[q] + c->ftb[q] ) - c->b[q] * ( c->fnb[p] + c->ftb[p] );
                f[3 + k] += c->fna[k] + c->fta[k];
                g[3 + k] += c->fnb[k] + c->ftb[k];
            }
        }
    }
}

// ---------------------------------------------------------------------------
// The ground a model declares, as a source of posts
// ---------------------------------------------------------------------------

// A 'plane' as a heightfield, so the cells can be run on the very ground the
// pads are, and compared. Posts are exact to a float.
typedef struct { double n[3], d; } SoilPlane;

static int soilPlanePosts( void *user, int i0, int j0, int ni, int nj, float *h, unsigned char *mat ) {
    const SoilPlane *p = (const SoilPlane *)user;
    for ( int j = 0 ; j < nj ; j++ ) for ( int i = 0 ; i < ni ; i++ ) {
        h[ i + ni*j ]   = (float)( ( p->d - p->n[0] * ( i0 + i ) - p->n[1] * ( j0 + j ) ) / p->n[2] );
        mat[ i + ni*j ] = 0;
    }
    return 0;
}

// Storage for whichever kind the ground turns out to be.
typedef struct {
    HfFile    file;
    SoilPlane plane;
} SoilGround;

// Starts soil contact on terrain from 'src', whose materials are the ones the
// model's 'soil' lines name. Returns 0 on success.
static int soilContactOpenOn( SoilContact *sc, const TerrainSource *src, const Model *mdl, double cs, int maxTiles, char *err, int errSize ) {
    if ( soilContactCheckModel( mdl, cs, err, errSize ) ) return 1;
    if ( soilContactInit( sc, src, cs, maxTiles ) ) {
        snprintf( err, errSize, "ground: could not set up %g m soil cells in %d tiles", cs, maxTiles );
        return 1;
    }
    for ( int k = 0 ; k < mdl->ground.nsoil ; k++ ) sc->soilOf[ mdl->ground.soil[k].mat ] = (unsigned char)( 1 + k );
    return 0;
}

// The model's own terrain, a 'heightfield' or a 'plane', as a source. Returns 0
// on success.
static int soilGroundSource( SoilGround *g, const Model *mdl, TerrainSource *src, char *err, int errSize ) {
    const ModelTerrain *tn = &mdl->ground.terrain;
    memset( g, 0, sizeof *g );
    if ( tn->kind == TERRAIN_HEIGHTFIELD ) return terrainSourceOpen( tn, &g->file, src, err, errSize );
    if ( tn->kind == TERRAIN_PLANE && tn->n[2] > 0.1 ) {
        for ( int k = 0 ; k < 3 ; k++ ) g->plane.n[k] = tn->n[k];
        g->plane.d = tn->d;
        src->user = &g->plane;
        src->x0 = src->y0 = 0;
        src->dx = 1;
        src->posts = soilPlanePosts;
        return 0;
    }
    snprintf( err, errSize, "ground: soil cells need a 'heightfield' or a 'plane' that is not vertical; "
                            "steps and half-rounds are 'profile' terrain, for the pads" );
    return 1;
}

// Starts soil contact on the model's own terrain. Returns 0 on success.
#define SOIL_TILES 256       // the pool: 1.6 m tiles of 5 cm cells, so some 650 m^2
static int soilContactOpen( SoilContact *sc, SoilGround *g, const Model *mdl, double cs, char *err, int errSize ) {
    TerrainSource src;
    if ( soilContactCheckModel( mdl, cs, err, errSize ) || soilGroundSource( g, mdl, &src, err, errSize ) ) return 1;
    if ( !soilContactOpenOn( sc, &src, mdl, cs, SOIL_TILES, err, errSize ) ) return 0;
    hfFileFree( &g->file );
    return 1;
}

static void soilContactClose( SoilContact *sc, SoilGround *g ) {
    soilContactFree( sc );
    hfFileFree( &g->file );
}
