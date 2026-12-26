// Heightfield terrain: a game engine's height posts, seen as a smooth surface
// h(x, y) and cached on the grid of cells that soil contact will run on.
//
// Stage 1 of docs/soil-contact-plan.md: this file produces heights, slopes and
// materials. Nothing here computes a force; soil_contact.h does, on its cells.
//
// THREE LAYERS, each usable without the next:
//
//   TerrainSource   where posts come from: a callback that copies a block of
//                   heights and material indices. An engine implements this.
//   hfEval          the surface at one point, from the 4 x 4 posts around it.
//   TileGrid        the surface sampled at square cells, in tiles of
//                   HF_TILE x HF_TILE, filled on first touch. The source is
//                   called once per tile filled and never in an inner loop.
//
// WHY BICUBIC. A contact force is the gradient of a potential in the surface
// height, so the normal it uses is the slope, and a bilinear (or triangulated)
// surface has a slope that jumps at every post line: the normal would snap as a
// track crosses it. Catmull-Rom is the cheapest surface through the posts with
// a continuous slope. It goes through every post, reproduces any plane exactly,
// needs no solve (unlike a spline) and reads only the 4 x 4 posts around a
// point, which is what lets a tile be filled from a local block. Its price is
// that it can overshoot: next to a sudden jump of height J between posts it
// swings up to 2/27 J = 0.074 J past them. A heightfield is for ground, not for
// steps; steps have the 'profile' terrain and its exact distance.
//
// HOW FAR FROM WHAT THE ENGINE DRAWS. Engines draw flat triangles between the
// posts. On ground of curvature c with posts dx apart the two surfaces differ
// by about c dx^2 / 8 at mid-span.
//
// COORDINATES. World x, y, z in metres, z up. Post (i, j) is at
// ( x0 + i dx, y0 + j dx ). Cell (i, j) covers [ i cs, (i+1) cs ) by
// [ j cs, (j+1) cs ) with its sample at the centre, and the cell grid is
// anchored at the world origin whatever the posts' origin is. Indices go
// negative; every division below is a floor.

#pragma once
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../model/model.h"
#include "terrain_source.h"

// ---------------------------------------------------------------------------
// The source
// ---------------------------------------------------------------------------

// TerrainSource itself is in terrain_source.h, which is all an engine has to see.

// Splits a world coordinate into the post interval holding it and the fraction
// along it, t in [0, 1]. The one place this is done, so that the direct
// evaluator and a tile fill agree to the bit.
static void hfLocate( double x, double x0, double dx, int *i, double *t ) {
    double u = ( x - x0 ) / dx, f = floor( u );
    *i = (int)f;
    *t = u - f;
}

// Catmull-Rom weights of the 4 posts around an interval, at -1, 0, 1, 2, and
// their derivatives with respect to t.
static void hfWeights( double t, double w[4], double d[4] ) {
    double t2 = t * t, t3 = t2 * t;
    w[0] = 0.5 * ( -t3 + 2.0*t2 - t );
    w[1] = 0.5 * ( 3.0*t3 - 5.0*t2 + 2.0 );
    w[2] = 0.5 * ( -3.0*t3 + 4.0*t2 + t );
    w[3] = 0.5 * ( t3 - t2 );
    d[0] = 0.5 * ( -3.0*t2 + 4.0*t - 1.0 );
    d[1] = 0.5 * ( 9.0*t2 - 10.0*t );
    d[2] = 0.5 * ( -9.0*t2 + 8.0*t + 1.0 );
    d[3] = 0.5 * ( 3.0*t2 - 2.0*t );
}

// The surface on one post interval: p points at the post (-1, -1) of the 4 x 4
// block inside an array of row length 'stride'. The heights are differenced
// against the interval's own corner post first, so a surface 2 km above the
// datum loses no digits to its altitude and a level one has slope exactly 0.
static void hfPatch( const float *p, int stride, double s, double t, double dx, double *h, double g[2] ) {
    double wx[4], dwx[4], wy[4], dwy[4];
    hfWeights( s, wx, dwx );
    hfWeights( t, wy, dwy );
    const double base = p[ stride + 1 ];
    double v = 0, vx = 0, vy = 0;
    for ( int j = 0 ; j < 4 ; j++ ) {
        double r = 0, rx = 0;
        for ( int i = 0 ; i < 4 ; i++ ) {
            double z = p[ i + stride * j ] - base;
            r  += wx[i]  * z;
            rx += dwx[i] * z;
        }
        v  += wy[j]  * r;
        vx += wy[j]  * rx;
        vy += dwy[j] * r;
    }
    *h = base + v;
    g[0] = vx / dx;
    g[1] = vy / dx;
}

// The surface at one world point: height, slope ( dh/dx, dh/dy ) and the
// material of the nearest post. Asks the source for 16 posts, so this is for
// tests and one-off queries. Returns 0 on success, nonzero if the source has
// nothing there.
static int hfEval( const TerrainSource *src, double x, double y, double *h, double g[2], int *mat ) {
    int i, j;
    double s, t;
    float p[16];
    unsigned char m[16];
    hfLocate( x, src->x0, src->dx, &i, &s );
    hfLocate( y, src->y0, src->dx, &j, &t );
    if ( src->posts( src->user, i - 1, j - 1, 4, 4, p, m ) ) return 1;
    hfPatch( p, 4, s, t, src->dx, h, g );
    if ( mat ) *mat = m[ ( s < 0.5 ? 1 : 2 ) + 4 * ( t < 0.5 ? 1 : 2 ) ];
    return 0;
}

// ---------------------------------------------------------------------------
// Tiles
// ---------------------------------------------------------------------------

#define HF_TILE 32           // cells per tile side

// What a cell needs of the undeformed surface. The height is stored against
// the tile's own base: a float has 6e-5 m of resolution at 1000 m of altitude,
// which the soil's unloading stiffness (4e7 Pa/m) would turn into 2.4 kPa.
typedef struct {
    float h;                 // height above the tile's zBase
    float gx, gy;            // slope
    float lift;              // sqrt( 1 + slope^2 ): what a unit of pad depth, laid along
                             // the ground, raises it by vertically
} HfCell;

typedef struct {
    int           ti, tj;    // tile index: cells [ ti*HF_TILE, (ti+1)*HF_TILE )
    int           next;      // next tile in this hash bucket, or on the free list
    int           used;
    int           stale;     // the surface has to be fetched again before the next use
    unsigned      stamp;     // the step that last touched it
    long          gen;       // which fill this is, never 0: tells whoever keeps state
                             // beside a tile that the slot has a new one in it
    double        zBase;
    HfCell        cell[ HF_TILE * HF_TILE ];
    unsigned char mat[ HF_TILE * HF_TILE ];
} HfTile;

// A fixed pool of tiles, hashed by index. When the pool is full the tile
// untouched longest is refilled, which loses nothing: everything in it can be
// fetched again, and whoever keeps something beside the tiles that cannot be
// (ruts) is told first, through 'evict'. Two limits on that, both reported rather than hidden:
//   - a tile touched in the CURRENT step is never recycled, since the caller
//     may hold a pointer to it, so a pool smaller than one step's footprint
//     fails the lookup and counts it in nFull;
//   - a source with nothing to give is asked again on the next touch, not
//     remembered as empty, because streamed terrain arrives late (nMiss).
typedef struct {
    TerrainSource src;
    double        cs;        // cell size
    int           maxTiles, nHash;
    HfTile       *tile;
    int          *bucket;    // nHash heads, -1 = empty
    int           freeHead;  // unused tiles, linked through 'next'
    unsigned      step;
    int           last;      // most recent hit, tried first
    void        (*evict)( void *user, int slot );    // called with the tile still intact; may be NULL
    void         *evictUser;
    // Scratch for one fill.
    int           postsPerTile;
    float        *postH;
    unsigned char*postM;
    // Counters since tileGridInit.
    long          nFill, nEvict, nMiss, nFull;
} TileGrid;

// Division of an index by HF_TILE, rounding down for negatives too.
static int hfTileOf( int cell ) {
    return cell >= 0 ? cell / HF_TILE : -( ( -cell - 1 ) / HF_TILE ) - 1;
}

static int hfCellOf( double x, double cs ) { return (int)floor( x / cs ); }

static unsigned hfHash( int ti, int tj ) {
    unsigned a = (unsigned)ti * 0x9E3779B1u, b = (unsigned)tj * 0x85EBCA77u;
    unsigned k = a ^ ( b << 13 | b >> 19 );
    return k ^ k >> 15;
}

static void tileGridFree( TileGrid *g ) {
    free( g->tile );
    free( g->bucket );
    free( g->postH );
    free( g->postM );
    memset( g, 0, sizeof *g );
}

// Returns 0 on success. The source is copied; what its 'user' points at must
// outlive the grid.
static int tileGridInit( TileGrid *g, const TerrainSource *src, double cs, int maxTiles ) {
    memset( g, 0, sizeof *g );
    if ( !src->posts || !( src->dx > 0 ) || !( cs > 0 ) || maxTiles < 1 ) return 1;
    // Most posts a tile can need along one side: its cell centres span less
    // than HF_TILE*cs, which touches at most span/dx + 1 intervals (rounded
    // up), plus the three extra posts of the stencil.
    double span = HF_TILE * cs / src->dx;
    if ( span > 4096 ) return 1;
    g->src = *src;
    g->cs = cs;
    g->maxTiles = maxTiles;
    g->nHash = 2 * maxTiles + 1;
    g->postsPerTile = (int)ceil( span ) + 5;
    g->tile   = (HfTile *)calloc( maxTiles, sizeof *g->tile );
    g->bucket = (int *)malloc( g->nHash * sizeof *g->bucket );
    g->postH  = (float *)malloc( (size_t)g->postsPerTile * g->postsPerTile * sizeof *g->postH );
    g->postM  = (unsigned char *)malloc( (size_t)g->postsPerTile * g->postsPerTile );
    if ( !g->tile || !g->bucket || !g->postH || !g->postM ) { tileGridFree( g ); return 1; }
    for ( int k = 0 ; k < g->nHash ; k++ ) g->bucket[k] = -1;
    for ( int k = 0 ; k < maxTiles ; k++ ) g->tile[k].next = k + 1 < maxTiles ? k + 1 : -1;
    g->freeHead = 0;
    g->last = -1;
    g->step = 1;
    return 0;
}

// Call once at the start of each simulation step. Pointers from tileGet stay
// valid until the next call.
static void tileGridBeginStep( TileGrid *g ) { g->step++; }

// Samples the surface into a tile. Same arithmetic as hfEval, from one block
// of posts instead of one per cell.
static int hfFillTile( TileGrid *g, HfTile *t ) {
    const TerrainSource *src = &g->src;
    int    ix[ HF_TILE ], iy[ HF_TILE ];
    double sx[ HF_TILE ], sy[ HF_TILE ];
    for ( int k = 0 ; k < HF_TILE ; k++ ) {
        hfLocate( ( t->ti * HF_TILE + k + 0.5 ) * g->cs, src->x0, src->dx, &ix[k], &sx[k] );
        hfLocate( ( t->tj * HF_TILE + k + 0.5 ) * g->cs, src->y0, src->dx, &iy[k], &sy[k] );
    }
    const int i0 = ix[0] - 1, ni = ix[ HF_TILE - 1 ] + 2 - i0 + 1;
    const int j0 = iy[0] - 1, nj = iy[ HF_TILE - 1 ] + 2 - j0 + 1;
    if ( ni > g->postsPerTile || nj > g->postsPerTile ) return 1;
    if ( src->posts( src->user, i0, j0, ni, nj, g->postH, g->postM ) ) return 1;

    for ( int j = 0 ; j < HF_TILE ; j++ ) {
        for ( int i = 0 ; i < HF_TILE ; i++ ) {
            const int a = ix[i] - 1 - i0, b = iy[j] - 1 - j0;
            double h, s[2];
            hfPatch( g->postH + a + ni * b, ni, sx[i], sy[j], src->dx, &h, s );
            if ( i == 0 && j == 0 ) t->zBase = h;
            HfCell *c = &t->cell[ i + HF_TILE * j ];
            c->h  = (float)( h - t->zBase );
            c->gx = (float)s[0];
            c->gy = (float)s[1];
            c->lift = (float)sqrt( 1.0 + s[0]*s[0] + s[1]*s[1] );
            t->mat[ i + HF_TILE * j ] = g->postM[ a + ( sx[i] < 0.5 ? 1 : 2 ) + ni * ( b + ( sy[j] < 0.5 ? 1 : 2 ) ) ];
        }
    }
    return 0;
}

// The tile (ti, tj) if the pool has it, without touching anything: for looking,
// where tileGet is for using. -1 if it is not there.
static int tileFind( const TileGrid *g, int ti, int tj ) {
    int k = g->bucket[ hfHash( ti, tj ) % g->nHash ];
    while ( k >= 0 && ( g->tile[k].ti != ti || g->tile[k].tj != tj ) ) k = g->tile[k].next;
    return k;
}

// Fetches a tile's surface again, in place: the terrain has changed, or the tile
// is known only by its index so far. If the source has nothing there now, the
// tile stays stale and every touch asks again.
static int tileRefresh( TileGrid *g, HfTile *t ) {
    t->stale = hfFillTile( g, t );
    if ( t->stale ) g->nMiss++;
    return t->stale;
}

static HfTile *hfUse( TileGrid *g, int k ) {
    HfTile *t = &g->tile[k];
    if ( t->stale && tileRefresh( g, t ) ) return NULL;
    t->stamp = g->step;
    g->last = k;
    return t;
}

static void hfUnlink( TileGrid *g, int k ) {
    int *p = &g->bucket[ hfHash( g->tile[k].ti, g->tile[k].tj ) % g->nHash ];
    while ( *p != k ) p = &g->tile[ *p ].next;
    *p = g->tile[k].next;
    g->tile[k].used = 0;
}

// The tile (ti, tj), filled if this is its first touch. NULL if the source has
// nothing there, or the pool is full of tiles touched this step.
static HfTile *tileGet( TileGrid *g, int ti, int tj ) {
    if ( g->last >= 0 ) {
        const HfTile *t = &g->tile[ g->last ];
        if ( t->used && t->ti == ti && t->tj == tj ) return hfUse( g, g->last );
    }
    const unsigned b = hfHash( ti, tj ) % g->nHash;
    for ( int k = g->bucket[b] ; k >= 0 ; k = g->tile[k].next )
        if ( g->tile[k].ti == ti && g->tile[k].tj == tj ) return hfUse( g, k );

    // Not here. A free tile, or the one untouched longest.
    int k = g->freeHead;
    if ( k >= 0 ) g->freeHead = g->tile[k].next;
    else {
        unsigned oldest = 0;
        for ( int m = 0 ; m < g->maxTiles ; m++ ) {
            unsigned age = g->step - g->tile[m].stamp;     // right across a wrap of the counter
            if ( age > oldest ) { oldest = age; k = m; }
        }
        if ( k < 0 ) { g->nFull++; return NULL; }
        if ( g->evict ) g->evict( g->evictUser, k );
        hfUnlink( g, k );
        g->nEvict++;
    }
    HfTile *t = &g->tile[k];
    t->ti = ti;
    t->tj = tj;
    if ( hfFillTile( g, t ) ) {
        t->next = g->freeHead;
        g->freeHead = k;
        g->nMiss++;
        return NULL;
    }
    t->used = 1;
    t->stale = 0;
    t->stamp = g->step;
    t->next = g->bucket[b];
    g->bucket[b] = k;
    g->last = k;
    t->gen = ++g->nFill;
    return t;
}

// One cell by its world index: height, slope, material. For callers walking
// many cells, tileGet once per tile is the cheap way. Returns 0 on success.
static int tileCell( TileGrid *g, int ci, int cj, double *h, double s[2], int *mat ) {
    int ti = hfTileOf( ci ), tj = hfTileOf( cj );
    const HfTile *t = tileGet( g, ti, tj );
    if ( !t ) return 1;
    int k = ( ci - ti * HF_TILE ) + HF_TILE * ( cj - tj * HF_TILE );
    *h = t->zBase + t->cell[k].h;
    s[0] = t->cell[k].gx;
    s[1] = t->cell[k].gy;
    if ( mat ) *mat = t->mat[k];
    return 0;
}

// ---------------------------------------------------------------------------
// A source backed by a file, for test courses
// ---------------------------------------------------------------------------
//
// Text, '#' to end of line is a comment:
//
//     posts <ni> <nj>
//     <nj rows of ni heights>        row j is y = y0 + j*dx, in metres
//     materials                      optional; without it every post is 0
//     <nj rows of ni indices>        0..255
//
// Where it sits in the world comes from the ground block that names it. Past
// its edges the last post repeats, so the ground runs out level across them
// instead of ending.

typedef struct {
    int            ni, nj;
    float         *h;
    unsigned char *mat;
} HfFile;

static void hfFileFree( HfFile *f ) {
    free( f->h );
    free( f->mat );
    memset( f, 0, sizeof *f );
}

// The next word of the file, skipping comments. Returns 0 at the end.
static int hfWord( FILE *f, char *w, int size ) {
    int c, n = 0;
    while ( ( c = fgetc( f ) ) != EOF ) {
        if ( c == '#' ) while ( c != '\n' && c != EOF ) c = fgetc( f );
        if ( c == EOF ) break;
        int space = c == ' ' || c == '\t' || c == '\n' || c == '\r';
        if ( space ) { if ( n ) break; continue; }
        if ( n + 1 < size ) w[ n ] = (char)c;
        n++;
    }
    w[ n < size ? n : size - 1 ] = 0;
    return n;
}

// Returns 0 on success; on failure err says what and which post.
static int hfFileLoad( const char *path, double zOffset, HfFile *out, char *err, size_t errSize ) {
    memset( out, 0, sizeof *out );
    FILE *f = fopen( path, "r" );
    if ( !f ) { snprintf( err, errSize, "%s: cannot open heightfield", path ); return 1; }
    char w[ 64 ], w2[ 64 ], *end;
    int bad = !hfWord( f, w, sizeof w ) || strcmp( w, "posts" );
    if ( !bad ) {
        hfWord( f, w, sizeof w );
        hfWord( f, w2, sizeof w2 );
        out->ni = atoi( w );
        out->nj = atoi( w2 );
        bad = out->ni < 2 || out->nj < 2 || out->ni > 16384 || out->nj > 16384;
    }
    if ( bad ) {
        snprintf( err, errSize, "%s: a heightfield starts with 'posts <ni> <nj>', each 2 to 16384", path );
        goto fail;
    }
    const int n = out->ni * out->nj;
    out->h   = (float *)malloc( n * sizeof *out->h );
    out->mat = (unsigned char *)calloc( n, 1 );
    if ( !out->h || !out->mat ) { snprintf( err, errSize, "%s: out of memory for %d posts", path, n ); goto fail; }
    for ( int k = 0 ; k < n ; k++ ) {
        double z = hfWord( f, w, sizeof w ) ? strtod( w, &end ) : 0;
        if ( !w[0] || *end || !isfinite( z ) ) {
            snprintf( err, errSize, "%s: height %d of %d (row %d, column %d) is '%s', not a number",
                      path, k + 1, n, k / out->ni, k % out->ni, w );
            goto fail;
        }
        out->h[k] = (float)( z + zOffset );
    }
    if ( hfWord( f, w, sizeof w ) ) {
        if ( strcmp( w, "materials" ) ) {
            snprintf( err, errSize, "%s: expected 'materials' or the end after %d heights, got '%s'", path, n, w );
            goto fail;
        }
        for ( int k = 0 ; k < n ; k++ ) {
            long m = hfWord( f, w, sizeof w ) ? strtol( w, &end, 10 ) : -1;
            if ( !w[0] || *end || m < 0 || m > 255 ) {
                snprintf( err, errSize, "%s: material %d of %d (row %d, column %d) is '%s', not 0 to 255",
                          path, k + 1, n, k / out->ni, k % out->ni, w );
                goto fail;
            }
            out->mat[k] = (unsigned char)m;
        }
        if ( hfWord( f, w, sizeof w ) ) {
            snprintf( err, errSize, "%s: '%s' after the last material", path, w );
            goto fail;
        }
    }
    fclose( f );
    return 0;
fail:
    fclose( f );
    hfFileFree( out );
    return 1;
}

static int hfFilePosts( void *user, int i0, int j0, int ni, int nj, float *h, unsigned char *mat ) {
    const HfFile *f = (const HfFile *)user;
    for ( int j = 0 ; j < nj ; j++ ) {
        int b = j0 + j;
        b = b < 0 ? 0 : b >= f->nj ? f->nj - 1 : b;
        for ( int i = 0 ; i < ni ; i++ ) {
            int a = i0 + i;
            a = a < 0 ? 0 : a >= f->ni ? f->ni - 1 : a;
            h[ i + ni * j ]   = f->h[ a + f->ni * b ];
            mat[ i + ni * j ] = f->mat[ a + f->ni * b ];
        }
    }
    return 0;
}

// The source a 'heightfield' ground names. 'file' holds the posts and must
// outlive the source. Returns 0 on success.
static int terrainSourceOpen( const ModelTerrain *tn, HfFile *file, TerrainSource *src, char *err, size_t errSize ) {
    if ( tn->kind != TERRAIN_HEIGHTFIELD ) {
        snprintf( err, errSize, "the ground is not a heightfield" );
        return 1;
    }
    if ( hfFileLoad( tn->hfPath, tn->hfZ, file, err, errSize ) ) return 1;
    src->user  = file;
    src->x0    = tn->hfX0;
    src->y0    = tn->hfY0;
    src->dx    = tn->hfDx;
    src->posts = hfFilePosts;
    return 0;
}
