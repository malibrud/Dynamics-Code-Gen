// Soil contact checks that need no vehicle (docs/soil-contact-plan.md).
//
//     soil_test.exe <course.ground>
//
// Stage 1: the heightfield surface, its tiles and its file. Links no generated
// code and steps no time. build.bat runs it once, before the models.

#include <windows.h>
#include "heightfield.h"
#include "ground_contact.h"

#define FAIL( ... ) do { printf( "soil_test: FAIL: " __VA_ARGS__ ); printf( "\n" ); return 1; } while ( 0 )

static double rnd( void ) { return rand() / (double)RAND_MAX; }
static double rndIn( double a, double b ) { return a + ( b - a ) * rnd(); }

// ---------------------------------------------------------------------------
// Sources with posts everywhere, negative indices included
// ---------------------------------------------------------------------------

typedef struct {
    int    kind;             // 0 rough, 1 plane, 2 sinusoid
    double dx, x0, y0, z0;   // z0: altitude added to the rough one
    int    calls, refuse;
} Synth;

static double synthSin( double x, double y ) {
    return 0.4 * sin( 2.0 * M_PI * x / 12.0 ) * cos( 2.0 * M_PI * y / 17.0 + 0.3 );
}

static unsigned synthHash( int i, int j ) {
    unsigned k = (unsigned)i * 2654435761u ^ (unsigned)j * 2246822519u;
    k ^= k >> 13; k *= 3266489917u; k ^= k >> 16;
    return k;
}

static int synthPosts( void *user, int i0, int j0, int ni, int nj, float *h, unsigned char *mat ) {
    Synth *s = (Synth *)user;
    s->calls++;
    if ( s->refuse ) return 1;
    for ( int j = 0 ; j < nj ; j++ ) for ( int i = 0 ; i < ni ; i++ ) {
        int a = i0 + i, b = j0 + j;
        double x = s->x0 + a * s->dx, y = s->y0 + b * s->dx;
        double z = s->kind == 0 ? s->z0 + ( synthHash( a, b ) % 4096 ) / 4096.0 * s->dx
                 : s->kind == 1 ? 3.0 + 0.25 * x - 0.125 * y
                                : synthSin( x, y );
        h[ i + ni * j ]   = (float)z;
        mat[ i + ni * j ] = (unsigned char)( synthHash( b, a ) % 7 );
    }
    return 0;
}

static TerrainSource synthSource( Synth *s ) {
    TerrainSource t = { s, s->x0, s->y0, s->dx, synthPosts };
    return t;
}

// ---------------------------------------------------------------------------
// The surface
// ---------------------------------------------------------------------------

// Every plane must come back exactly, slope included. The slopes, spacing and
// origin are binary fractions, so the posts hold the plane with no rounding
// and anything left over is the surface's own.
static int checkPlane( void ) {
    Synth s = { 1, 0.5, -3.25, 7.75 };
    TerrainSource src = synthSource( &s );
    double worstH = 0, worstG = 0;
    for ( int k = 0 ; k < 20000 ; k++ ) {
        double x = rndIn( -60, 60 ), y = rndIn( -60, 60 ), h, g[2];
        if ( hfEval( &src, x, y, &h, g, NULL ) ) FAIL( "the plane source refused a block" );
        worstH = fmax( worstH, fabs( h - ( 3.0 + 0.25 * x - 0.125 * y ) ) );
        worstG = fmax( worstG, fmax( fabs( g[0] - 0.25 ), fabs( g[1] + 0.125 ) ) );
    }
    if ( worstH > 1e-12 || worstG > 1e-12 ) FAIL( "a plane is off by %.3g m in height, %.3g in slope", worstH, worstG );
    printf( "soil_test: a plane comes back to %.1e m and %.1e in slope\n", worstH, worstG );
    return 0;
}

// On rough posts: the surface passes through them, the reported slope is the
// derivative of the reported height, and both are continuous across post
// lines, approached from the two patches that meet there.
static int checkSmooth( void ) {
    Synth s = { 0, 0.7, 0.2, -0.4 };
    TerrainSource src = synthSource( &s );
    double worstFd = 0, worstH = 0, worstG = 0, worstPost = 0, slope = 0, kink = 0;
    const double e = 1e-4 * s.dx;
    for ( int k = 0 ; k < 20000 ; k++ ) {
        int i = rand() % 200 - 100, j = rand() % 200 - 100;

        // Through the post, as the far end of one patch and the near end of the next.
        float p[25]; unsigned char m[25];
        synthPosts( &s, i - 1, j - 1, 5, 5, p, m );      // patches (i, j), (i+1, j) and (i, j+1)
        double h, g[2], h2, g2[2];
        hfPatch( p, 5, 0, 0, s.dx, &h, g );
        worstPost = fmax( worstPost, fabs( h - p[ 1 + 5 ] ) );

        // Across the line x = post i+1, then y = post j+1, at a random place along each.
        for ( int ax = 0 ; ax < 2 ; ax++ ) {
            double t = rnd();
            hfPatch( p, 5, ax ? t : 1, ax ? 1 : t, s.dx, &h, g );
            hfPatch( p + ( ax ? 5 : 1 ), 5, ax ? t : 0, ax ? 0 : t, s.dx, &h2, g2 );
            worstH = fmax( worstH, fabs( h - h2 ) );
            worstG = fmax( worstG, fmax( fabs( g[0] - g2[0] ), fabs( g[1] - g2[1] ) ) );
            // What a bilinear surface would do at the same place: the CONTROL
            // that says these posts are rough enough for the check to mean
            // something.
            int a = ax ? 1 : 5, b = ax ? 5 : 1;          // along the line, across it
            const float *c = p + 6 + b;                  // the post the line starts at
            double l = ( 1 - t ) * ( c[0] - c[-b] ) + t * ( c[a] - c[a-b] );
            double r = ( 1 - t ) * ( c[b] - c[0] )  + t * ( c[a+b] - c[a] );
            kink = fmax( kink, fabs( r - l ) / s.dx );
        }

        // Slope against central differences, inside one patch where the
        // surface is a polynomial.
        double x = s.x0 + ( i + rndIn( 0.01, 0.99 ) ) * s.dx, y = s.y0 + ( j + rndIn( 0.01, 0.99 ) ) * s.dx;
        double a, b, dum[2];
        hfEval( &src, x, y, &h, g, NULL );
        hfEval( &src, x + e, y, &a, dum, NULL ); hfEval( &src, x - e, y, &b, dum, NULL );
        worstFd = fmax( worstFd, fabs( ( a - b ) / ( 2 * e ) - g[0] ) );
        hfEval( &src, x, y + e, &a, dum, NULL ); hfEval( &src, x, y - e, &b, dum, NULL );
        worstFd = fmax( worstFd, fabs( ( a - b ) / ( 2 * e ) - g[1] ) );
        slope = fmax( slope, fmax( fabs( g[0] ), fabs( g[1] ) ) );
    }
    if ( worstPost != 0 ) FAIL( "the surface misses a post by %.3g m", worstPost );
    if ( worstFd > 1e-6 * slope ) FAIL( "slope differs from finite differences by %.3g (largest slope %.3g)", worstFd, slope );
    if ( worstH > 1e-12 || worstG > 1e-11 ) FAIL( "jump across a post line: %.3g m, %.3g in slope", worstH, worstG );
    if ( kink < 0.5 ) FAIL( "the rough posts are not rough: a bilinear surface would kink by only %.3g", kink );
    printf( "soil_test: rough posts: slope matches finite differences to %.1e of %.2f, and jumps %.1e across post "
            "lines (bilinear: %.2f)\n", worstFd, slope, worstG, kink );
    return 0;
}

// Refining the posts under a sinusoid: Catmull-Rom is third order in height
// and second in slope, so halving dx must divide the errors by 8 and 4.
static int checkConvergence( void ) {
    double eh[4], eg[4];
    for ( int r = 0 ; r < 4 ; r++ ) {
        Synth s = { 2, 1.0 / ( 1 << r ), 0.1, 0.3 };
        TerrainSource src = synthSource( &s );
        eh[r] = eg[r] = 0;
        srand( 7 );
        for ( int k = 0 ; k < 200000 ; k++ ) {
            double x = rndIn( -30, 30 ), y = rndIn( -30, 30 ), h, g[2];
            hfEval( &src, x, y, &h, g, NULL );
            const double ax = 2.0 * M_PI / 12.0, ay = 2.0 * M_PI / 17.0;
            double gx =  0.4 * ax * cos( ax * x ) * cos( ay * y + 0.3 );
            double gy = -0.4 * ay * sin( ax * x ) * sin( ay * y + 0.3 );
            eh[r] = fmax( eh[r], fabs( h - synthSin( x, y ) ) );
            eg[r] = fmax( eg[r], fmax( fabs( g[0] - gx ), fabs( g[1] - gy ) ) );
        }
    }
    for ( int r = 0 ; r < 3 ; r++ ) {
        double qh = eh[r] / eh[r+1], qg = eg[r] / eg[r+1];
        if ( qh < 7.0 || qh > 9.5 || qg < 3.5 || qg > 4.5 )
            FAIL( "refining posts from %.3f to %.3f m divides the height error by %.2f (want 8) and the slope "
                  "error by %.2f (want 4)", 1.0 / ( 1 << r ), 0.5 / ( 1 << r ), qh, qg );
    }
    printf( "soil_test: sinusoid, posts 1 m down to 1/8 m: height error %.1e -> %.1e m (/%.1f per halving at the end), "
            "slope %.1e -> %.1e (/%.1f)\n", eh[0], eh[3], eh[2] / eh[3], eg[0], eg[3], eg[2] / eg[3] );
    return 0;
}

// ---------------------------------------------------------------------------
// Tiles
// ---------------------------------------------------------------------------

#define SPAN 5               // tile indices -SPAN .. SPAN-1 each way
#define NSPAN ( 4 * SPAN * SPAN )

// Tiles against the direct evaluator, and against themselves filled in a
// shuffled order through a pool too small to hold them: what a tile contains
// must not depend on when it was filled or what was thrown out to make room.
static int checkTiles( void ) {
    // Post spacings below a cell, incommensurate with one, near a tile's size
    // and beyond it; the last at altitude.
    const double CASES[][5] = { { 0.03, 0.011, -0.02, 0, 0.05 }, { 0.3, 0.13, 0.77, 0, 0.05 },
                                { 1.0, 0, 0, 0, 0.05 }, { 5.0, -2.3, 1.9, 0, 0.05 }, { 1.0, 0.25, 0.5, 2000, 0.025 } };
    double worst = 0, worstG = 0;
    long evictions = 0;
    for ( int c = 0 ; c < (int)( sizeof CASES / sizeof *CASES ) ; c++ ) {
        Synth s = { 0, CASES[c][0], CASES[c][1], CASES[c][2], CASES[c][3] };
        const double cs = CASES[c][4];
        TerrainSource src = synthSource( &s );
        TileGrid big, tiny;
        if ( tileGridInit( &big, &src, cs, NSPAN ) || tileGridInit( &tiny, &src, cs, 7 ) ) FAIL( "tile grid did not initialize" );

        for ( int n = 0 ; n < NSPAN ; n++ )
            if ( !tileGet( &big, n % ( 2*SPAN ) - SPAN, n / ( 2*SPAN ) - SPAN ) ) FAIL( "no tile %d", n );
        int calls = s.calls;
        for ( int n = 0 ; n < NSPAN ; n++ ) tileGet( &big, n % ( 2*SPAN ) - SPAN, n / ( 2*SPAN ) - SPAN );
        if ( calls != NSPAN || s.calls != calls ) FAIL( "%d tiles took %d source calls, and %d more to walk again",
                                                        NSPAN, calls, s.calls - calls );

        for ( int k = 0 ; k < 400 ; k++ ) {
            int ti = rand() % ( 2*SPAN ) - SPAN, tj = rand() % ( 2*SPAN ) - SPAN;
            tileGridBeginStep( &tiny );
            const HfTile *a = tileGet( &big, ti, tj ), *b = tileGet( &tiny, ti, tj );
            if ( !a || !b ) FAIL( "tile (%d, %d) missing on a revisit", ti, tj );
            if ( a->zBase != b->zBase || memcmp( a->cell, b->cell, sizeof a->cell ) || memcmp( a->mat, b->mat, sizeof a->mat ) )
                FAIL( "tile (%d, %d) depends on the order tiles were touched in", ti, tj );
        }
        evictions += tiny.nEvict;

        for ( int k = 0 ; k < 20000 ; k++ ) {
            int ci = rand() % ( 2*SPAN*HF_TILE ) - SPAN*HF_TILE, cj = rand() % ( 2*SPAN*HF_TILE ) - SPAN*HF_TILE;
            double x = ( ci + 0.5 ) * cs, y = ( cj + 0.5 ) * cs, h, g[2], hd, gd[2];
            int mat, matd;
            if ( hfCellOf( x, cs ) != ci ) FAIL( "cell %d's centre is in cell %d", ci, hfCellOf( x, cs ) );
            if ( hfTileOf( ci ) != (int)floor( ci / (double)HF_TILE ) ) FAIL( "cell %d is put in tile %d", ci, hfTileOf( ci ) );
            if ( tileCell( &big, ci, cj, &h, g, &mat ) || hfEval( &src, x, y, &hd, gd, &matd ) ) FAIL( "cell (%d, %d) missing", ci, cj );
            worst  = fmax( worst, fabs( h - hd ) / s.dx );
            worstG = fmax( worstG, fmax( fabs( g[0] - gd[0] ), fabs( g[1] - gd[1] ) ) );
            // The nearest post, found by rounding rather than by the fraction.
            float ph; unsigned char pm;
            synthPosts( &s, (int)floor( ( x - s.x0 ) / s.dx + 0.5 ), (int)floor( ( y - s.y0 ) / s.dx + 0.5 ), 1, 1, &ph, &pm );
            if ( mat != matd || mat != pm ) FAIL( "cell (%d, %d) has material %d, the evaluator %d, the nearest post %d", ci, cj, mat, matd, pm );
        }
        tileGridFree( &big );
        tileGridFree( &tiny );
    }
    if ( evictions < 1000 ) FAIL( "the small pool recycled only %ld tiles, so it tested nothing", evictions );
    if ( worst > 2e-7 || worstG > 1e-6 ) FAIL( "tiles differ from the surface by %.3g of a post spacing, %.3g in slope", worst, worstG );
    printf( "soil_test: tiles match the surface to %.1e of a post spacing (2000 m up included) in any order, across %ld recyclings\n",
            worst, evictions );
    return 0;
}

// The two ways a lookup can come back empty, and that neither one sticks.
static int checkPool( void ) {
    Synth s = { 0, 1.0 };
    TerrainSource src = synthSource( &s );
    TileGrid g;
    if ( tileGridInit( &g, &src, 0.05, 4 ) ) FAIL( "tile grid did not initialize" );
    HfTile *t[4], copy;
    for ( int k = 0 ; k < 4 ; k++ ) t[k] = tileGet( &g, k, -k );
    copy = *t[0];
    if ( tileGet( &g, 9, 9 ) || g.nFull != 1 ) FAIL( "a full pool recycled a tile the current step is using" );
    if ( tileGet( &g, 0, 0 ) != t[0] || memcmp( &copy, t[0], sizeof copy ) ) FAIL( "a refused lookup disturbed a tile in use" );
    tileGridBeginStep( &g );
    tileGet( &g, 0, 0 );
    tileGet( &g, 2, -2 );
    tileGridBeginStep( &g );
    if ( !tileGet( &g, 9, 9 ) || !tileGet( &g, 10, 9 ) ) FAIL( "a full pool did not recycle between steps" );
    long fills = g.nFill;
    tileGet( &g, 0, 0 );
    tileGet( &g, 2, -2 );
    if ( g.nFill != fills ) FAIL( "the pool recycled a recent tile before an older one" );

    s.refuse = 1;
    tileGridBeginStep( &g );
    for ( int k = 0 ; k < 10 ; k++ ) if ( tileGet( &g, 50 + k, 0 ) ) FAIL( "a tile came from a source with nothing there" );
    s.refuse = 0;
    for ( int k = 0 ; k < 4 ; k++ ) if ( !tileGet( &g, 50 + k, 0 ) ) FAIL( "a tile refused once was never asked for again, or its slot leaked" );
    if ( g.nMiss != 10 ) FAIL( "%ld misses counted, not 10", g.nMiss );
    tileGridFree( &g );

    // The slot of the most recent hit, recycled for a fill that then fails:
    // asking again must not find the half-made tile there.
    if ( tileGridInit( &g, &src, 0.05, 1 ) || !tileGet( &g, 0, 0 ) ) FAIL( "a pool of one tile did not start" );
    tileGridBeginStep( &g );
    s.refuse = 1;
    if ( tileGet( &g, 1, 0 ) || tileGet( &g, 1, 0 ) ) FAIL( "a failed fill was handed out as a tile" );
    s.refuse = 0;
    if ( !tileGet( &g, 1, 0 ) || !tileGet( &g, 1, 0 ) ) FAIL( "a slot was lost to a failed fill" );
    tileGridFree( &g );
    printf( "soil_test: a full pool keeps the current step's tiles and recycles the oldest; a late source is asked again\n" );
    return 0;
}

// ---------------------------------------------------------------------------
// Files
// ---------------------------------------------------------------------------

static int writeText( const char *path, const char *text ) {
    FILE *f = fopen( path, "w" );
    if ( !f ) return 1;
    fputs( text, f );
    return fclose( f );
}

static int checkFiles( void ) {
    const char *P = "soil_test_tmp.hgt", *G = "soil_test_tmp.ground";
    char err[ 512 ];
    HfFile f;
    if ( writeText( P, "# a map\nposts 3 2 # columns, rows\n1 2 3\n4 5 -6.5e0\nmaterials\n0 1 2\n3 4 255" ) ) FAIL( "cannot write %s", P );
    if ( hfFileLoad( P, 10.0, &f, err, sizeof err ) ) FAIL( "a good file was refused: %s", err );
    float h[ 8*6 ]; unsigned char m[ 8*6 ];
    hfFilePosts( &f, -2, -2, 8, 6, h, m );       // well past every edge
    for ( int j = 0 ; j < 6 ; j++ ) for ( int i = 0 ; i < 8 ; i++ ) {
        static const float H[6] = { 11, 12, 13, 14, 15, 3.5f };
        static const int   M[6] = { 0, 1, 2, 3, 4, 255 };
        int a = i - 2 < 0 ? 0 : i - 2 > 2 ? 2 : i - 2, b = j - 2 < 0 ? 0 : j - 2 > 1 ? 1 : j - 2;
        if ( h[ i + 8*j ] != H[ a + 3*b ] || m[ i + 8*j ] != M[ a + 3*b ] ) FAIL( "post (%d, %d) reads %g, material %d", i - 2, j - 2, h[ i + 8*j ], m[ i + 8*j ] );
    }
    hfFileFree( &f );

    const char *BAD[] = { "", "3 2 1 2 3 4 5 6", "posts 1 2 1 2", "posts 3 2 1 2 3 4 5", "posts 2 2 1 2 x 4", "posts 2 2 1 2 nan 4",
                          "posts 2 2 1 2 3 4 5", "posts 2 2 1 2 3 4 materials 0 1 2", "posts 2 2 1 2 3 4 materials 0 1 2 256",
                          "posts 2 2 1 2 3 4 materials 0 1 2 3 4" };
    const int nBad = sizeof BAD / sizeof *BAD;
    for ( int k = 0 ; k < nBad ; k++ ) {
        writeText( P, BAD[k] );
        if ( !hfFileLoad( P, 0, &f, err, sizeof err ) ) FAIL( "a bad file was accepted: '%s'", BAD[k] );
        if ( f.h || f.mat ) FAIL( "a refused file left memory behind: '%s'", BAD[k] );
    }

    // The ground block's key: its path is relative to the ground file.
    static ModelGround g;
    writeText( G, "ground\nheightfield maps/a.hgt -1 2 0.5 -0.55\nkn 1e6\n" );
    if ( modelLoadGround( G, &g, err, sizeof err ) ) FAIL( "%s", err );
    const ModelTerrain *tn = &g.terrain;
    if ( tn->kind != TERRAIN_HEIGHTFIELD || strcmp( tn->hfPath, "maps/a.hgt" ) || tn->hfX0 != -1 || tn->hfY0 != 2
      || tn->hfDx != 0.5 || tn->hfZ != -0.55 || g.kn != 1e6 ) FAIL( "the heightfield key was misread" );
    const char *BADG[] = { "ground\nheightfield a.hgt 0 0\n", "ground\nheightfield a.hgt 0 0 0\n", "ground\nheightfield a.hgt 0 0 -1\n",
                           "ground\nplane 0 0 1 0\nheightfield a.hgt 0 0 1\n", "ground\nheightfield a.hgt 0 0 1\nprofile\n" };
    const int nBadG = sizeof BADG / sizeof *BADG;
    for ( int k = 0 ; k < nBadG ; k++ ) {
        writeText( G, BADG[k] );
        if ( !modelLoadGround( G, &g, err, sizeof err ) ) FAIL( "a bad ground file was accepted: '%s'", BADG[k] );
    }
    remove( P );
    remove( G );
    printf( "soil_test: map files: posts, materials and the level run-out past the edges read right; %d malformed files refused\n", nBad + nBadG );
    return 0;
}

// The committed course, through the same path a simulation takes.
static int checkCourse( const char *path ) {
    static ModelGround g;
    static Model m;
    char err[ 512 ];
    HfFile f;
    TerrainSource src;
    if ( modelLoadGround( path, &g, err, sizeof err ) ) FAIL( "%s", err );
    if ( terrainSourceOpen( &g.terrain, &f, &src, err, sizeof err ) ) FAIL( "%s", err );

    // No pad engine can stand on it yet, and one that tried would see no ground.
    m.ground = g;
    m.ground.kn = 1e5;
    if ( !groundContactCheckModel( &m, err, sizeof err ) ) FAIL( "the pad engine accepted a heightfield it cannot see" );

    double lo = 1e30, hi = -1e30, grade = 0, flat = 0;
    for ( int j = 0 ; j < f.nj ; j++ ) for ( int i = 0 ; i < f.ni ; i++ ) {
        double h, s[2];
        hfEval( &src, src.x0 + i * src.dx, src.y0 + j * src.dx, &h, s, NULL );
        if ( fabs( h - f.h[ i + f.ni * j ] ) > 1e-6 ) FAIL( "%s: post (%d, %d) is missed by %.3g m", path, i, j, h - f.h[ i + f.ni * j ] );
        lo = fmin( lo, h ); hi = fmax( hi, h );
        grade = fmax( grade, sqrt( s[0]*s[0] + s[1]*s[1] ) );
    }
    // Level where m113 is put down: band front at x = 0, ground at z = -0.55.
    for ( int k = 0 ; k < 5000 ; k++ ) {
        double h, s[2];
        hfEval( &src, rndIn( -6, 2 ), rndIn( -3, 3 ), &h, s, NULL );
        flat = fmax( flat, fmax( fabs( h + 0.55 ), fmax( fabs( s[0] ), fabs( s[1] ) ) ) );
    }
    if ( flat > 1e-6 ) FAIL( "%s: not level at z = -0.55 under the start, off by %.3g", path, flat );

    // What reading the surface costs, over a footprint of m113's size moving
    // at 10 m/s. A measurement, not a gate.
    TileGrid grid;
    if ( tileGridInit( &grid, &src, 0.05, 256 ) ) FAIL( "tile grid did not initialize" );
    LARGE_INTEGER fq, t0, t1;
    double sum = 0, worst = 0, total = 0;
    long cells = 0;
    const int steps = 20000;
    QueryPerformanceFrequency( &fq );
    for ( int n = 0 ; n < steps ; n++ ) {
        tileGridBeginStep( &grid );
        int c0 = hfCellOf( n * 1.874e-3, 0.05 );
        QueryPerformanceCounter( &t0 );
        for ( int side = 0 ; side < 2 ; side++ ) for ( int j = 0 ; j < 8 ; j++ ) for ( int i = 0 ; i < 54 ; i++ ) {
            double h, s[2];
            if ( tileCell( &grid, c0 + i, ( side ? 18 : -25 ) + j, &h, s, NULL ) ) FAIL( "%s: no cell under the track", path );
            sum += h + s[0];
            cells++;
        }
        QueryPerformanceCounter( &t1 );
        double us = 1e6 * (double)( t1.QuadPart - t0.QuadPart ) / fq.QuadPart;
        total += us;
        worst = fmax( worst, us );
    }
    printf( "soil_test: %s: %d x %d posts %.2f m apart, %.3f to %.3f m, up to %.0f%% grade, level at the start\n",
            path, f.ni, f.nj, src.dx, lo, hi, 100 * grade );
    printf( "soil_test: reading %ld cells a step: %.2f us (%.1f ns a cell), worst step %.1f us with its tile fills; "
            "%ld fills of %.1f KB (checksum %.3f)\n",
            cells / steps, total / steps, 1e3 * total / cells, worst, grid.nFill, sizeof( HfTile ) / 1024.0, sum );
    tileGridFree( &grid );
    hfFileFree( &f );
    return 0;
}

int main( int argc, char **argv ) {
    srand( 1 );
    if ( checkPlane() )       return 1;
    if ( checkSmooth() )      return 1;
    if ( checkConvergence() ) return 1;
    if ( checkTiles() )       return 1;
    if ( checkPool() )        return 1;
    if ( checkFiles() )       return 1;
    if ( argc > 1 && checkCourse( argv[1] ) ) return 1;
    printf( "soil_test: PASS\n" );
    return 0;
}
