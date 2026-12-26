// The soil's side of a game engine: what the ground looks like now, terrain that
// is edited under it, and saving it.
//
// Stage 5 of docs/soil-contact-plan.md. All of it works on a SoilContact between
// steps; ../engine/track_engine.c is the caller. None of the functions that only
// LOOK (soilViewTile, soilTakeChanged, soilSave) alters anything a later step
// depends on, down to which tile is recycled next: a run that is drawn or saved is,
// to the bit, the run that is not.

#pragma once
#include <limits.h>
#include "soil_contact.h"

// ---------------------------------------------------------------------------
// Looking
// ---------------------------------------------------------------------------

// Up to 'max' tiles whose ruts have changed since they were last returned here,
// each once. Returns how many; if that is 'max' there may be more.
static int soilTakeChanged( SoilContact *sc, int (*out)[2], int max ) {
    const int n = sc->nchanged < max ? sc->nchanged : max;
    for ( int i = 0 ; i < n ; i++ ) {
        const int *t = sc->changed[ --sc->nchanged ];
        out[i][0] = t[0];
        out[i][1] = t[1];
        const int k = tileFind( &sc->grid, t[0], t[1] );
        if ( k >= 0 && sc->tile[k].gen == sc->grid.tile[k].gen ) sc->tile[k].listed = 0;
        SoilSaved *v = soilFindSaved( sc, t[0], t[1] );
        if ( v ) v->listed = 0;
    }
    return n;
}

typedef struct {
    double        z0;                            // what h is measured from
    float         h[ HF_TILE * HF_TILE ];        // the undisturbed surface at cell centres
    float         rut[ HF_TILE * HF_TILE ];      // how far below it the ground now is
    unsigned char mat[ HF_TILE * HF_TILE ];
} SoilView;

// Any tile as it is now, in the pool, put away or never touched. The rut is what
// is left when the track has gone. Returns 0, or 1 if the source has no ground
// there. 'scratch' is somewhere to put a tile.
static int soilViewTile( SoilContact *sc, int ti, int tj, HfTile *scratch, SoilView *out ) {
    const int k = tileFind( &sc->grid, ti, tj );
    const HfTile *t = k >= 0 ? &sc->grid.tile[k] : scratch;
    if ( k < 0 || t->stale ) {
        scratch->ti = ti;
        scratch->tj = tj;
        if ( hfFillTile( &sc->grid, scratch ) ) return 1;
        t = scratch;
    }
    const SoilTile *live = k >= 0 && sc->tile[k].gen == sc->grid.tile[k].gen ? &sc->tile[k] : NULL;
    const SoilSaved *v = live ? NULL : soilFindSaved( sc, ti, tj );
    out->z0 = t->zBase;
    for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) {
        SoilRut r = { 0, 0, 0 };
        if ( live ) r = live->c[q].rut;
        else if ( v && v->zm[q] ) { r.zm = v->zm[q] * SOIL_ZM; r.zp = -1; }
        out->h[q]   = t->cell[q].h;
        out->mat[q] = t->mat[q];
        out->rut[q] = (float)soilRutWake( &sc->par[0][ sc->soilOf[ t->mat[q] ] ], &r ).zp;
    }
    return 0;
}

// ---------------------------------------------------------------------------
// Edited terrain
// ---------------------------------------------------------------------------

// What is loaded now is met afresh by the next step: the vehicle has been moved,
// or the ground under it has.
static void soilLetGo( SoilContact *sc ) {
    sc->step++;                                  // nothing was loaded in this one
    sc->nwas = 0;
}

static int soilTileMeets( int t, double cs, double lo, double hi ) {
    return ( t + 1 ) * HF_TILE * cs > lo && t * HF_TILE * cs < hi;
}

// The posts in x0..x1 by y0..y1 have changed and the source already answers with
// the new ones. Ruts are depths below the surface, so they ride on it; 'fresh'
// means the ground there is new and has none.
//
// The surface moves up to two posts beyond the ones that changed. Cells under a
// track in there are met afresh: the ground's jump is not a speed, and the damper
// must not see it. (What the springs see is real. Rigid ground raised under a
// vehicle throws it up; soil is pressed down again, for the most part.)
static void soilTerrainEdited( SoilContact *sc, double x0, double y0, double x1, double y1, int fresh ) {
    TileGrid *g = &sc->grid;
    const double cs = g->cs, m = 2.0 * g->src.dx;
    for ( int k = 0 ; k < g->maxTiles + sc->nsaved ; k++ ) {
        const int live = k < g->maxTiles;
        HfTile *t = live ? &g->tile[k] : NULL;
        SoilSaved *v = live ? NULL : &sc->saved[ k - g->maxTiles ];
        if ( live && !t->used ) continue;
        const int ti = live ? t->ti : v->ti, tj = live ? t->tj : v->tj;
        if ( !soilTileMeets( ti, cs, x0 - m, x1 + m ) || !soilTileMeets( tj, cs, y0 - m, y1 + m ) ) continue;
        SoilTile *st = live && sc->tile[k].gen == t->gen ? &sc->tile[k] : NULL;
        if ( live ) tileRefresh( g, t );
        int wiped = 0;
        for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) {
            const double x = ( ti * HF_TILE + q % HF_TILE + 0.5 ) * cs, y = ( tj * HF_TILE + q / HF_TILE + 0.5 ) * cs;
            if ( x < x0 - m || x > x1 + m || y < y0 - m || y > y1 + m ) continue;
            const int wipe = fresh && x >= x0 && x <= x1 && y >= y0 && y <= y1;
            if ( st ) st->c[q].step = 0;
            if ( st && wipe ) {
                wiped |= st->c[q].rut.zm > 0;
                memset( &st->c[q], 0, sizeof st->c[q] );
            }
            if ( v && wipe ) { wiped |= v->zm[q] > 0; v->zm[q] = 0; v->wm[q] = 0; }
        }
        // A tile that is both in the pool and put away is listed for the first.
        if ( st && wiped && !st->listed ) st->listed = soilList( sc, ti, tj );
        if ( v && wiped && !v->listed && tileFind( g, ti, tj ) < 0 ) v->listed = (unsigned char)soilList( sc, ti, tj );
    }
}

// ---------------------------------------------------------------------------
// Save and restore
// ---------------------------------------------------------------------------
//
// What comes back is the soil to the BIT, so that a run goes on as it would have.
// That takes more than the ruts:
//
//   - tiles in the pool at full precision, and those put away as they are. To put
//     one away rounds its ruts, so doing it for the save would change the run;
//   - which tile is in which slot, how long ago each was used and the order of the
//     free ones: they decide which is put away next, and so whose ruts are rounded;
//   - what the loaded cells remember, and where the shoes were last step.
//
// The surface is not in it. It is the engine's, and is fetched again.
//
// The bytes are this build's own layout: a save game on one platform, not an
// interchange format.

// A buffer being written, or only measured if 'p' is NULL or too small.
typedef struct {
    unsigned char *p;
    size_t         n, cap;
} SoilOut;

typedef struct {
    const unsigned char *p;
    size_t               n, size;
    int                  bad;                    // ran past the end, or found nonsense
} SoilIn;

static void soilPut( SoilOut *o, const void *v, size_t n ) {
    if ( o->p && o->n + n <= o->cap ) memcpy( o->p + o->n, v, n );
    o->n += n;
}

static void soilGet( SoilIn *in, void *v, size_t n ) {
    if ( in->bad || n > in->size - in->n ) { in->bad = 1; memset( v, 0, n ); return; }
    memcpy( v, in->p + in->n, n );
    in->n += n;
}

static void soilPutInt( SoilOut *o, int v ) { soilPut( o, &v, sizeof v ); }
static int  soilGetInt( SoilIn *in, int lo, int hi ) {      // one that has to be in lo..hi
    int v;
    soilGet( in, &v, sizeof v );
    if ( v < lo || v > hi ) { in->bad = 1; return lo; }
    return v;
}

#define SOIL_CELL_LOADED 1
#define SOIL_CELL_SHEAR  2       // its SoilState follows

static void soilSave( const SoilContact *sc, SoilOut *o ) {
    const TileGrid *g = &sc->grid;
    soilPutInt( o, HF_TILE );
    soilPutInt( o, g->maxTiles );
    soilPut( o, &g->cs, sizeof g->cs );
    soilPut( o, &g->step, sizeof g->step );
    soilPut( o, &sc->step, sizeof sc->step );
    soilPutInt( o, sc->lost );

    int nfree = 0, nused = 0;
    for ( int k = g->freeHead ; k >= 0 ; k = g->tile[k].next ) nfree++;
    soilPutInt( o, nfree );
    for ( int k = g->freeHead ; k >= 0 ; k = g->tile[k].next ) soilPutInt( o, k );
    for ( int k = 0 ; k < g->maxTiles ; k++ ) nused += g->tile[k].used;
    soilPutInt( o, nused );
    for ( int k = 0 ; k < g->maxTiles ; k++ ) {
        const HfTile *t = &g->tile[k];
        const SoilTile *st = sc->tile[k].gen == t->gen ? &sc->tile[k] : NULL;
        if ( !t->used ) continue;
        soilPutInt( o, k );
        soilPutInt( o, t->ti );
        soilPutInt( o, t->tj );
        soilPut( o, &t->stamp, sizeof t->stamp );
        soilPutInt( o, st ? st->rutted : 0 );
        int n = 0;
        for ( int pass = 0 ; pass < 2 ; pass++ ) {
            if ( pass ) soilPutInt( o, n );
            for ( int q = 0 ; st && q < HF_TILE * HF_TILE ; q++ ) {
                const SoilCell *c = &st->c[q];
                const int loaded = c->step == sc->step;
                const short what = (short)( ( loaded ? SOIL_CELL_LOADED : 0 ) | ( loaded || c->st.g != 0 ? SOIL_CELL_SHEAR : 0 ) );
                if ( !what && c->rut.zm == 0 && c->wm == 0 ) continue;
                if ( !pass ) { n++; continue; }
                const short at = (short)q;
                soilPut( o, &at, sizeof at );
                soilPut( o, &what, sizeof what );
                soilPut( o, &c->wm, sizeof c->wm );
                soilPut( o, &c->rut, sizeof c->rut );
                if ( what & SOIL_CELL_SHEAR ) soilPut( o, &c->st, sizeof c->st );
            }
        }
    }
    soilPutInt( o, sc->nsaved );
    for ( int k = 0 ; k < sc->nsaved ; k++ ) {
        const SoilSaved *v = &sc->saved[k];
        soilPutInt( o, v->ti );
        soilPutInt( o, v->tj );
        soilPut( o, v->zm, sizeof v->zm );
        soilPut( o, v->wm, sizeof v->wm );
    }
    soilPutInt( o, sc->nwas );
    soilPut( o, sc->was, sc->nwas * sizeof *sc->was );
}

// Reads one soil from 'in'. With 'apply' 0 it only checks that all of it is there
// and makes sense, and changes nothing. With 1 the soil becomes the saved one;
// what it was is lost. Every tile that had a rut or has one now is listed as
// changed. Returns 0 on success; a restore whose check succeeded succeeds.
static int soilRestore( SoilContact *sc, SoilIn *in, int apply ) {
    TileGrid *g = &sc->grid;
    unsigned gridStep, step;
    double cs;
    if ( soilGetInt( in, INT_MIN, INT_MAX ) != HF_TILE || soilGetInt( in, INT_MIN, INT_MAX ) != g->maxTiles ) return 1;
    soilGet( in, &cs, sizeof cs );
    if ( cs != g->cs ) return 1;
    soilGet( in, &gridStep, sizeof gridStep );
    soilGet( in, &step, sizeof step );
    const int lost = soilGetInt( in, 0, INT_MAX );

    if ( apply ) {
        for ( int k = 0 ; k < g->maxTiles ; k++ ) {
            const HfTile *t = &g->tile[k];
            if ( t->used && sc->tile[k].gen == t->gen && sc->tile[k].rutted && !sc->tile[k].listed ) soilList( sc, t->ti, t->tj );
        }
        for ( int k = 0 ; k < sc->nsaved ; k++ )
            if ( !sc->saved[k].listed && tileFind( g, sc->saved[k].ti, sc->saved[k].tj ) < 0 ) soilList( sc, sc->saved[k].ti, sc->saved[k].tj );
        for ( int k = 0 ; k < g->nHash ; k++ ) g->bucket[k] = -1;
        for ( int k = 0 ; k < g->maxTiles ; k++ ) g->tile[k].used = 0;
        for ( int k = 0 ; k < SOIL_BINS ; k++ ) sc->bin[k] = -1;
        sc->nsaved = sc->nhit = sc->nchord = 0;
        g->last = -1;
        g->freeHead = -1;
        g->step = gridStep;
        sc->step = step;
        sc->lost = lost;
    }
    const int nfree = soilGetInt( in, 0, g->maxTiles );
    for ( int i = 0, prev = -1 ; i < nfree ; i++ ) {
        const int k = soilGetInt( in, 0, g->maxTiles - 1 );
        if ( !apply ) continue;
        if ( prev < 0 ) g->freeHead = k; else g->tile[ prev ].next = k;
        g->tile[k].next = -1;
        prev = k;
    }
    const int nused = soilGetInt( in, 0, g->maxTiles );
    if ( nused + nfree != g->maxTiles ) return 1;
    for ( int i = 0, prev = -1 ; i < nused ; i++ ) {
        const int k = soilGetInt( in, prev + 1, g->maxTiles - 1 );
        const int ti = soilGetInt( in, INT_MIN, INT_MAX ), tj = soilGetInt( in, INT_MIN, INT_MAX );
        prev = k;
        unsigned stamp;
        soilGet( in, &stamp, sizeof stamp );
        const int rutted = soilGetInt( in, 0, 1 ), n = soilGetInt( in, 0, HF_TILE * HF_TILE );
        SoilTile *st = &sc->tile[k];
        if ( apply ) {
            HfTile *t = &g->tile[k];
            int *b = &g->bucket[ hfHash( ti, tj ) % g->nHash ];
            t->ti = ti;
            t->tj = tj;
            t->used = 1;
            t->stamp = stamp;
            t->next = *b;
            *b = k;
            t->gen = ++g->nFill;
            memset( st, 0, sizeof *st );
            st->gen = t->gen;
            st->rutted = rutted;
            tileRefresh( g, t );                 // or it is stale, and asked for when it is touched
        }
        for ( int c = 0 ; c < n && !in->bad ; c++ ) {
            SoilCell cell;
            short at, what;
            memset( &cell, 0, sizeof cell );
            soilGet( in, &at, sizeof at );
            soilGet( in, &what, sizeof what );
            soilGet( in, &cell.wm, sizeof cell.wm );
            soilGet( in, &cell.rut, sizeof cell.rut );
            if ( what & SOIL_CELL_SHEAR ) soilGet( in, &cell.st, sizeof cell.st );
            if ( at < 0 || at >= HF_TILE * HF_TILE ) in->bad = 1;
            if ( !apply || in->bad ) continue;
            if ( what & SOIL_CELL_LOADED ) cell.step = sc->step;
            st->c[ at ] = cell;
        }
        if ( in->bad ) return 1;
    }
    const int nsaved = soilGetInt( in, 0, INT_MAX );
    if ( nsaved > sc->maxSaved ) {               // done while checking, so that applying cannot run out
        if ( (size_t)nsaved > in->size / sizeof sc->saved->zm ) return 1;
        SoilSaved *more = (SoilSaved *)realloc( sc->saved, nsaved * sizeof *more );
        if ( !more ) return 1;
        sc->saved = more;
        sc->maxSaved = nsaved;
    }
    for ( int k = 0 ; k < nsaved ; k++ ) {
        SoilSaved w;
        w.ti = soilGetInt( in, INT_MIN, INT_MAX );
        w.tj = soilGetInt( in, INT_MIN, INT_MAX );
        soilGet( in, w.zm, sizeof w.zm );
        soilGet( in, w.wm, sizeof w.wm );
        if ( in->bad ) return 1;
        if ( !apply ) continue;
        int *b = &sc->bin[ hfHash( w.ti, w.tj ) % SOIL_BINS ];
        w.next = *b;
        w.listed = 0;
        *b = k;
        sc->saved[k] = w;
        sc->nsaved = k + 1;
    }
    const int nwas = soilGetInt( in, 0, SOIL_MAX_CHORD );
    double was[3][3];
    for ( int k = 0 ; k < nwas ; k++ ) {
        soilGet( in, was, sizeof was );
        if ( apply ) memcpy( sc->was[k], was, sizeof was );
    }
    if ( in->bad ) return 1;
    if ( !apply ) return 0;
    sc->nwas = nwas;

    // What is drawn now is some other ground.
    for ( int k = 0 ; k < sc->nchanged ; k++ ) {
        const int m = tileFind( g, sc->changed[k][0], sc->changed[k][1] );
        SoilSaved *v = soilFindSaved( sc, sc->changed[k][0], sc->changed[k][1] );
        if ( m >= 0 && sc->tile[m].rutted ) sc->tile[m].listed = 1;
        if ( v ) v->listed = 1;
    }
    for ( int k = 0 ; k < g->maxTiles ; k++ ) {
        SoilTile *st = &sc->tile[k];
        if ( g->tile[k].used && st->rutted && !st->listed ) st->listed = soilList( sc, g->tile[k].ti, g->tile[k].tj );
    }
    for ( int k = 0 ; k < sc->nsaved ; k++ ) {
        SoilSaved *v = &sc->saved[k];
        if ( !v->listed && tileFind( g, v->ti, v->tj ) < 0 ) v->listed = (unsigned char)soilList( sc, v->ti, v->tj );
    }
    return 0;
}
