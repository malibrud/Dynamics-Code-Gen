// Soil contact checks that need no vehicle (docs/soil-contact-plan.md).
//
//     soil_test.exe <course.ground>
//
// Stage 1: the heightfield surface, its tiles and its file. Stage 2: the soil
// column, and chords of track pressed into cells. Stage 3: soil that yields, a
// rigid track pushed through it, and ruts that outlive their tiles. Stage 5: soil
// that is looked at, saved and edited. Links no generated code and moves no vehicle. build.bat runs it once, before the models; what needs a
// vehicle is in main.c beside this and in src/sim.

#include <windows.h>
#include "soil_engine.h"

#define FAIL( ... ) do { printf( "soil_test: FAIL: " __VA_ARGS__ ); printf( "\n" ); return 1; } while ( 0 )

static double rnd( void ) { return rand() / (double)RAND_MAX; }
static double rndIn( double a, double b ) { return a + ( b - a ) * rnd(); }

// ---------------------------------------------------------------------------
// Sources with posts everywhere, negative indices included
// ---------------------------------------------------------------------------

typedef struct {
    int    kind;             // 0 rough, 1 plane, 2 sinusoid, 3 level at 3 m
    double dx, x0, y0, z0;   // z0: altitude added to the rough one
    int    calls, refuse;
    double bump;             // on the level one: how much x >= 2 has been raised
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
                 : s->kind == 2 ? synthSin( x, y ) : 3.0 + ( x >= 2 ? s->bump : 0 );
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
// The column
// ---------------------------------------------------------------------------

static SoilColumn testColumn( double dt ) {
    // m113's: 1.1e5 N/m a corner-equivalent, over a quarter of a 0.154 x 0.36 m shoe.
    SoilColumn c = { 7.9e6, 1.4e5, 1e-3, 7.9e6, 1.4e5, 0.8, dt };
    return c;
}

// Published soils (Bekker's n, kc, kphi as tabulated in NASA/TM-20250006958,
// table 1, moisture 0, 15, 38 % and the first "Snow (US)"), under a track 0.36 m
// wide, coming back up at 4e7 Pa/m.
static const struct { const char *name; double n, kc, kphi, coh, phi, K; } SOIL[] = {
    { "dry sand", 1.1, 0.99, 1528.43, 1.04, 28, 0.025 }, { "sandy loam", 0.7, 5.27, 1515.04, 1.72, 29, 0.025 },
    { "clayey soil", 0.5, 13.19, 692.15, 4.14, 13, 0.010 }, { "snow", 1.6, 4.37, 196.72, 1.03, 19.7, 0.040 },
};
#define NSOIL 4

static double soilB( int k ) { return 1e3 * ( SOIL[k].kc / 0.36 + SOIL[k].kphi ); }

static SoilColumn testSoil( int k, double dt ) {
    SoilColumn c = testColumn( dt );
    c.ku = c.kt = 4e7;
    c.cn = c.ct = 3e5;
    soilColumnYields( &c, soilB( k ), SOIL[k].n );
    c.mu  = tan( SOIL[k].phi * M_PI / 180 );
    c.coh = 1e3 * SOIL[k].coh;
    c.K   = SOIL[k].K;
    c.hold = SOIL_HOLD;
    return c;
}

// The same with friction and damping off, for tests of the pressure alone.
static SoilColumn testSlick( int k, double dt ) {
    SoilColumn c = testSoil( k, dt );
    c.mu = c.coh = c.K = c.cn = 0;
    return c;
}

// The loading curve and its integral, worked out the slow way: nothing here
// uses soil.h.
static double slowYield( int k, double z ) { return fmin( soilB( k ) * pow( z, SOIL[k].n ), 4e7 * z ); }

static double slowWork( int k, double z ) {      // integral of the curve, in z = x^2 so its corner at 0 is mild
    double sum = 0;
    const int N = 20000;
    for ( int i = 0 ; i < N ; i++ ) {
        const double x = sqrt( z ) * ( i + 0.5 ) / N;
        sum += slowYield( k, x * x ) * 2 * x;
    }
    return sum * sqrt( z ) / N;
}

// One column pressed slowly down, let up and pressed again: Bekker's curve
// going down, a line of slope ku coming up, the same line down again, and the
// curve from where it left off. The rut and the work swallowed are what the
// curve says.
static int checkBekker( void ) {
    double worst = 0, slope = 0, work = 0;
    for ( int k = 0 ; k < NSOIL ; k++ ) {
        SoilColumn c = testSoil( k, 1e-4 );
        const double none[2] = { 0, 0 };
        SoilRut r = { 0, 0, 0 };
        SoilState st = { 0, 0, 0 };
        SoilAnswer a;
        c.cn = 0;                                // the springs alone; the damper has its own check below
        double paid = 0;
        for ( int leg = 0 ; leg < 2 ; leg++ ) {
            const double from = leg ? 0.02 : 0, to = leg ? 0.05 : 0.02;
            for ( int i = 1 ; i <= 1000 ; i++ ) {
                const double z = from + ( to - from ) * i / 1000;
                soilColumnStep( &c, &st, &r, z, none, &a );
                worst = fmax( worst, fabs( a.p / slowYield( k, z ) - 1 ) );
                paid += a.sunk;
            }
            const double p0 = a.p, back = p0 / c.ku;
            for ( int i = 1 ; i <= 40 ; i++ ) {      // up past where it lets go, and back down
                const double up = back * 1.2 * ( i <= 20 ? i : 40 - i ) / 20;
                soilColumnStep( &c, &st, &r, to - up, none, &a );
                slope = fmax( slope, fabs( a.p - fmax( p0 - c.ku * up, 0 ) ) / p0 );
                if ( a.sunk > 0 && up > 0 ) FAIL( "%s went on yielding while it was let up", SOIL[k].name );
            }
            const double D = slowWork( k, to ) - 0.5 * p0 * p0 / c.ku;
            work = fmax( work, fmax( fabs( paid / D - 1 ), fabs( r.d / D - 1 ) ) );
            if ( fabs( r.zp - ( to - back ) ) > 1e-12 ) FAIL( "%s kept a rut of %.4g m, not %.4g", SOIL[k].name, r.zp, to - back );
        }
    }
    if ( worst > 1e-10 ) FAIL( "the loading curve is off Bekker's by %.3g of the pressure", worst );
    if ( slope > 1e-10 ) FAIL( "unloading is off a line of slope ku by %.3g of the pressure", slope );
    if ( work > 1e-6 )   FAIL( "the work spent compacting is off the curve's integral by %.3g", work );
    printf( "soil_test: yielding column: four soils follow Bekker's curve to %.0e, unload along ku to %.0e, and keep the work "
            "under it to %.0e\n", worst, slope, work );
    return 0;
}

// Along any path: what goes in is stored or lost, to round-off, with the loss
// never negative and the shear never outside the cone. A step's work is force
// times the end point's rate, so a spring also takes the 1/2 k (dx)^2 of a
// step that ends stiffer than it began; that part is counted, not forgiven.
static int checkColumn( void ) {
    double worst = 0, most = 0, neg = 0, curve = 0, past = 0;
    long slid = 0, stuck = 0, open = 0, sank = 0;
    for ( int path = 0 ; path < 400 ; path++ ) {
        const double dt = pow( 10, rndIn( -5, -3 ) );
        // Rigid ground and the four soils in turn, each starting in a rut.
        SoilColumn c = path % 5 ? testSoil( path % 5 - 1, dt ) : testColumn( dt );
        c.ct *= rnd();
        double z = rndIn( 1e-4, 2e-2 ), vz = 0, s[2] = { 0, 0 };
        SoilState st = { z, 0, 0, 0 };
        SoilRut rut = soilRutAt( &c, z );
        const SoilRut held = rut;
        double deep = z;
        double u0 = soilColumnEnergy( &c, &held, z, 0, 0 );
        const double fast = pow( 10, rndIn( -3, 1.7 ) );
        for ( int n = 0 ; n < 500 ; n++ ) {
            vz = 0.9 * vz + rndIn( -0.1, 0.1 );
            if ( z + vz * dt < 1e-5 ) vz = fabs( vz );
            if ( z + vz * dt > 0.2 ) vz = -fabs( vz );
            for ( int k = 0 ; k < 2 ; k++ ) s[k] = 0.95 * s[k] + rndIn( -0.1, 0.1 ) * fast;
            const double j0[2] = { st.jx, st.jy }, z0 = z;
            SoilAnswer a;
            z += vz * dt;
            // What the ground holds and has swallowed is a function of depth
            // whose slope is the elastic pressure, so end-point force times
            // travel is over that function's rise by at most a spring of ku's.
            const double f0 = soilColumnEnergy( &c, &rut, z0, 0, 0 ), f1 = soilColumnEnergy( &c, &rut, z, 0, 0 );
            soilColumnStep( &c, &st, &rut, z, s, &a );
            const double zd = ( z - z0 ) / dt;
            const double over = a.pe * ( z - z0 ) - ( f1 - f0 );
            curve = fmax( curve, fmax( -over, over - 0.5 * c.ku * ( z-z0 )*( z-z0 ) ) / ( a.pe * fabs( z - z0 ) + f0 + f1 + 1e-9 ) );
            if ( a.sunk > 0 ) sank++;
            // However fast it goes down, soil pushes back with no more than the
            // curve at the deepest it has been.
            deep = fmax( deep, z );
            if ( path % 5 ) past = fmax( past, a.p / slowYield( path % 5 - 1, deep ) - 1 );
            const double quad = over
                              + 0.5 * c.kt * ( ( st.jx-j0[0] )*( st.jx-j0[0] ) + ( st.jy-j0[1] )*( st.jy-j0[1] ) );
            const double in = ( a.p * zd + a.t[0] * s[0] + a.t[1] * s[1] ) * dt;
            const double scale = fabs( a.p * zd * dt ) + ( fabs( a.t[0] * s[0] ) + fabs( a.t[1] * s[1] ) ) * dt + a.u + u0 + 1e-9;
            worst = fmax( worst, fabs( in - ( a.u - u0 ) - a.sunk - a.loss * dt - quad ) / scale );
            neg = fmin( neg, fmin( a.loss * dt, a.sunk ) / scale );
            const double t = sqrt( a.t[0]*a.t[0] + a.t[1]*a.t[1] );
            const double full = a.p > 0 ? c.coh + c.mu * a.p : 0, lim = c.K > 0 ? full * st.g : full;
            most = fmax( most, full > 0 ? ( t - lim ) / full : t );
            if ( a.p == 0 ) open++; else if ( t > 0.999999 * lim ) slid++; else stuck++;
            if ( !( st.g >= 0 && st.g <= 1 ) ) FAIL( "a column worked up %.17g of its strength", st.g );
            u0 = a.u;
        }
    }
    // Round-off of D, up to 1e4 J/m^2 here, against steps that move millijoules.
    if ( worst > 1e-8 ) FAIL( "a column's books are off by %.3g of a step's work", worst );
    if ( neg < -1e-10 )  FAIL( "a column gave out energy it did not have (%.3g of a step's work)", neg );
    if ( curve > 1e-8 ) FAIL( "a column's elastic pressure is not the slope of what it holds and has swallowed (%.3g)", curve );
    if ( past > 1e-6 ) FAIL( "a column pushed back with %.3g more than its yield pressure", past );
    if ( sank < 5000 ) FAIL( "the paths sank only %ld times: not a test", sank );
    // Newton's one step leaves it over by what it falls short in the slip.
    if ( most > 1e-5 ) FAIL( "shear went past its limit by %.3g of the strength", most );
    if ( slid < 10000 || stuck < 10000 || open < 100 ) FAIL( "the paths slid %ld, stuck %ld and unloaded %ld times: not a test", slid, stuck, open );

    // It holds: a steady push below the limit is met by a fixed deflection.
    // Integrated on a mass, as a vehicle is.
    SoilColumn c = testColumn( 1e-4 );
    const double m = 3e3, z = 0.01, push = 0.27 * c.ku * z;
    SoilState st = { z, 0, 0 };
    SoilRut rut = { 0, 0, 0 };
    double x = 0, v = 0, xHalf = 0;
    for ( int n = 0 ; n < 20000 ; n++ ) {
        SoilAnswer a;
        double s[2] = { v, 0 };
        soilColumnStep( &c, &st, &rut, z, s, &a );
        v += ( push - a.t[0] ) / m * c.dt;
        x += v * c.dt;
        if ( n == 9999 ) xHalf = x;
    }
    if ( fabs( x - push / c.kt ) > 1e-9 || fabs( x - xHalf ) > 1e-9 )
        FAIL( "a push of a third of the limit moved the column %.3g m, and %.3g m of it in the second half", x, x - xHalf );
    printf( "soil_test: column: energy balances to %.1e over 200000 random steps on rigid ground and four soils (%ld sinking, "
            "%ld sliding, %ld holding, %ld open), and it holds a load still\n", worst, sank, slid, stuck, open );
    return 0;
}

// SHEAR. A column under steady pressure, sheared at a steady rate in some
// direction: the stress against Janosi and Hanamoto's curve, solved by bisection
// for the split of the slip into elastic and not. Then it is held (nothing may
// change), sheared back the other way (down a line of slope kt, then resisting
// in full at the strength it had worked up), and let go of, after which it has to
// start over: pressed by a little more than 'hold' it keeps what it has, by a
// little less it does not. And however coarse the steps, never above the curve's asymptote.
static int checkJanosi( void ) {
    double curve = 0, back = 0, worked = 0;
    for ( int k = 0 ; k < NSOIL ; k++ ) for ( int way = 0 ; way < 3 ; way++ ) {
        SoilColumn c = testSoil( k, 1e-4 );
        c.cn = 0;
        const double z = k == 3 ? 0.3 : 0.03, p = slowYield( k, z ), full = 1e3 * SOIL[k].coh + p * tan( SOIL[k].phi * M_PI / 180 ), K = SOIL[k].K;
        const double v[] = { 0.05, 1, 8 }, a0 = 0.7 * k + way, none[2] = { 0, 0 };
        const double s[2] = { v[ way ] * cos( a0 ), v[ way ] * sin( a0 ) };
        SoilState st = { z, 0, 0, 0 };
        SoilRut r = soilRutAt( &c, z );
        SoilAnswer a;
        double x = 0, in = 0, out = 0;
        while ( x < 4 * K ) {
            soilColumnStep( &c, &st, &r, z, s, &a );
            x += v[ way ] * c.dt;
            double lo = 0, hi = x;               // J: the curve rises with it, the spring's kt ( x - J ) falls
            for ( int i = 0 ; i < 100 ; i++ ) {
                const double J = 0.5 * ( lo + hi );
                if ( full * ( 1 - exp( -J / K ) ) < c.kt * ( x - J ) ) lo = J; else hi = J;
            }
            const double want = full * ( 1 - exp( -lo / K ) );
            curve = fmax( curve, fmax( fabs( a.t[0] - want * cos( a0 ) ), fabs( a.t[1] - want * sin( a0 ) ) ) / full );
            in  += ( a.t[0] * s[0] + a.t[1] * s[1] ) * c.dt;
            out += a.loss * c.dt;
        }
        if ( out < 0.8 * in || out > in ) FAIL( "%s: shearing took %.4g J/m^2 and lost %.4g", SOIL[k].name, in, out );
        const double t0 = sqrt( a.t[0]*a.t[0] + a.t[1]*a.t[1] ), g0 = st.g;
        soilColumnStep( &c, &st, &r, z, none, &a );
        back = fmax( back, fabs( sqrt( a.t[0]*a.t[0] + a.t[1]*a.t[1] ) / t0 - 1 ) );
        const double dx = t0 / c.kt / 40, u[2] = { -dx / c.dt * cos( a0 ), -dx / c.dt * sin( a0 ) };
        double along = t0;
        c.ct = 0;
        for ( int i = 1 ; along > -0.9 * t0 && i < 1000 ; i++ ) {
            soilColumnStep( &c, &st, &r, z, u, &a );
            along = a.t[0] * cos( a0 ) + a.t[1] * sin( a0 );
            back = fmax( back, fabs( along - ( t0 - c.kt * dx * i ) ) / t0 );
        }
        if ( fabs( st.g - g0 ) > 1e-9 ) FAIL( "%s: shear inside its limit worked it up by %.3g", SOIL[k].name, st.g - g0 );
        SoilState held = st;
        soilColumnStep( &c, &held, &r, r.zp + 1.01 * 10e3 / c.ku, none, &a );
        if ( held.g < st.g ) FAIL( "%s: at 10.1 kPa it let go, at %.3g of its strength from %.3g", SOIL[k].name, held.g, st.g );
        // (Twice: the first lets the bristle slide back, which shears it a little.)
        for ( int i = 0 ; i < 2 ; i++ ) soilColumnStep( &c, &held, &r, r.zp + 0.99 * 10e3 / c.ku, none, &a );
        if ( held.g > 1e-3 ) FAIL( "%s: at 9.9 kPa it still held %.3g of its strength", SOIL[k].name, held.g );
        // Coming down fast: the damper presses with more than that, the ground does not.
        c.cn = 3e5;
        held.g = 0.5;
        held.z = r.zp;
        soilColumnStep( &c, &held, &r, r.zp + 0.99 * 10e3 / c.ku, none, &a );
        if ( !( a.p > 12e3 ) || held.g > 1e-3 ) FAIL( "%s: on the damper's %.3g Pa it held %.3g of its strength", SOIL[k].name, a.p, held.g );
        c.cn = 0;
        // Up out of the rut and back to where it was: from nothing again, and
        // dx of slip is worth dx/K of the whole, less the spring's share.
        soilColumnStep( &c, &st, &r, 0.5 * r.zp, none, &a );
        if ( st.g != 0 || a.t[0] != 0 || a.t[1] != 0 ) FAIL( "%s: let go of, it still pulls", SOIL[k].name );
        soilColumnStep( &c, &st, &r, z, u, &a );
        worked = fmax( worked, sqrt( a.t[0]*a.t[0] + a.t[1]*a.t[1] ) / full / ( dx / K ) );
        c.ct = 3e5;
        // Steps far too long to follow the curve still end on or under it.
        c.dt = 0.1;
        for ( int i = 0 ; i < 20 ; i++ ) {
            soilColumnStep( &c, &st, &r, z, s, &a );
            if ( !( sqrt( a.t[0]*a.t[0] + a.t[1]*a.t[1] ) <= full * ( 1 + 1e-9 ) ) || a.loss < 0 ) FAIL( "%s: a long step gave %.4g Pa of %.4g", SOIL[k].name, a.t[0], full );
        }
    }
    if ( curve > 1e-7 ) FAIL( "shear is off the Janosi-Hanamoto curve by %.3g of the strength", curve );
    if ( back > 1e-9 )  FAIL( "shear reversed is off the bristle's line by %.3g", back );
    if ( worked > 1 )   FAIL( "soil let go of did not start over: %.3g times the curve's slope", worked );
    printf( "soil_test: shear: four soils follow the Janosi-Hanamoto curve to %.0e at 0.05 to 8 m/s, give back along the bristle's "
            "line to %.0e, and start over once let go of\n", curve, back );
    return 0;
}

// Where the ground lets go under a vehicle: at 10 kPa, or at a fifth of its mean
// pressure if that is less, so that a light one still has something to pull on.
static int checkHold( void ) {
    static SoilContact sc;
    static Model m;
    GroundContactParams gp;
    memset( &gp, 0, sizeof gp );
    gp.gain = gp.zeta = gp.gRamp = gp.ktFrac = gp.enableFriction = 1;
    m.gravity[2] = -9.81;
    m.ground.kn = 1e5;
    m.ground.mu = 0.8;
    m.ground.nsoil = 1;
    m.ground.soil[0] = (ModelSoil){ 0, SOIL[1].n, 1e3 * SOIL[1].kc, 1e3 * SOIL[1].kphi, 4e7, 1e3 * SOIL[1].coh, SOIL[1].phi * M_PI / 180, SOIL[1].K };
    const double mean[4] = { 200e3, 51e3, 49e3, 5e3 }, want[4] = { 10e3, 10e3, 9.8e3, 1e3 };
    for ( int i = 0 ; i < 4 ; i++ ) {
        gp.mEff = mean[i] * 0.25 * 0.154 * 0.36 / 9.81;      // on a corner's share of a shoe
        soilContactBegin( &sc );
        soilSetParams( &sc, &m, &gp, 0.154, 0.36 );
        if ( fabs( sc.par[0][1].hold / want[i] - 1 ) > 1e-9 )
            FAIL( "under a vehicle pressing with %.3g Pa the ground lets go at %.4g Pa, not %.4g", mean[i], sc.par[0][1].hold, want[i] );
    }
    return 0;
}

// ---------------------------------------------------------------------------
// Chords
// ---------------------------------------------------------------------------

#define NCH 8

// A short belt: NCH chords in a shallow bowl, both ends clear of the ground,
// yawed, rolled and pitched any way, over rough posts or a slope.
typedef struct { double p[ NCH + 1 ][3], y[3]; } Strip;

static void stripMake( Strip *s, const TerrainSource *src, double hPad ) {
    const double yaw = rndIn( -M_PI, M_PI ), roll = rndIn( -0.15, 0.15 ), cx = rndIn( -9, 9 ), cy = rndIn( -9, 9 );
    double h, g[2], lo = 1e30;
    hfEval( src, cx, cy, &h, g, NULL );
    for ( int i = 0 ; i <= NCH ; i++ ) {
        const double t = ( i - NCH / 2 ) * 0.12;
        s->p[i][0] = cx + t * cos( yaw );
        s->p[i][1] = cy + t * sin( yaw );
        s->p[i][2] = h + g[0] * t * cos( yaw ) + g[1] * t * sin( yaw ) + 0.5 * t * t + rndIn( -0.004, 0.004 );
    }
    // Put it down until some of it is a centimetre or so under.
    for ( int i = 1 ; i < NCH ; i++ ) {
        hfEval( src, s->p[i][0], s->p[i][1], &h, g, NULL );
        lo = fmin( lo, s->p[i][2] - h - hPad * sqrt( 1 + g[0]*g[0] + g[1]*g[1] ) );
    }
    lo += rndIn( 0.005, 0.02 );
    for ( int i = 0 ; i <= NCH ; i++ ) s->p[i][2] -= lo;
    s->p[0][2] += 0.15; s->p[ NCH ][2] += 0.15;
    s->y[0] = -sin( yaw ) * cos( roll ); s->y[1] = cos( yaw ) * cos( roll ); s->y[2] = sin( roll );
}

static void cross3( const double a[3], const double b[3], double o[3] ) {
    for ( int k = 0 ; k < 3 ; k++ ) o[k] = a[ (k+1)%3 ] * b[ (k+2)%3 ] - a[ (k+2)%3 ] * b[ (k+1)%3 ];
}

static void stripLoad( SoilContact *sc, const Strip *s, const SoilColumn *c, double hw, double hPad, const double u[3], const double om[3] ) {
    soilContactBegin( sc );
    sc->par[0][0] = *c;
    sc->npar = 1;
    for ( int i = 0 ; i < NCH ; i++ ) {
        SoilChord *k = &sc->chord[ sc->nchord++ ];
        memset( k, 0, sizeof *k );
        for ( int d = 0 ; d < 3 ; d++ ) {
            k->a[d] = s->p[i][d]; k->b[d] = s->p[ i+1 ][d]; k->y[d] = s->y[d];
            k->ua[d] = k->ub[d] = u[d];
        }
        cross3( om, k->y, k->uy );
        k->hw = hw; k->hPad = hPad;
    }
}

// Every cell the rasterizer could possibly have meant, found the slow way: the
// vertical line through the cell's centre against the plane of each chord, and
// corners of the strip by which side of its edges the point is on.
static double bruteForce( TileGrid *g, const Strip *s, const SoilColumn *c, double hw, double hPad, double F[3], double M[3] ) {
    const double cs = g->cs;
    double U = 0, lo[2] = { 1e30, 1e30 }, hi[2] = { -1e30, -1e30 };
    for ( int k = 0 ; k < 3 ; k++ ) F[k] = M[k] = 0;
    for ( int i = 0 ; i <= NCH ; i++ ) for ( int k = 0 ; k < 2 ; k++ ) { lo[k] = fmin( lo[k], s->p[i][k] ); hi[k] = fmax( hi[k], s->p[i][k] ); }
    for ( int cj = hfCellOf( lo[1] - 0.5, cs ) ; cj <= hfCellOf( hi[1] + 0.5, cs ) ; cj++ )
    for ( int ci = hfCellOf( lo[0] - 0.5, cs ) ; ci <= hfCellOf( hi[0] + 0.5, cs ) ; ci++ ) {
        const double X = ( ci + 0.5 ) * cs, Y = ( cj + 0.5 ) * cs;
        double zBest = 0, nB[3] = { 0 }, eB = 0, PB[3] = { 0 }, geB[2] = { 0 };
        for ( int i = 0 ; i < NCH ; i++ ) {
            const double *a = s->p[i], *b = s->p[ i+1 ], *y = s->y;
            double d[3] = { b[0]-a[0], b[1]-a[1], b[2]-a[2] }, n[3];
            cross3( d, y, n );
            if ( n[2] < 0.5 * sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] ) ) continue;
            double P[3] = { X, Y, a[2] - ( n[0] * ( X - a[0] ) + n[1] * ( Y - a[1] ) ) / n[2] };
            double r[3] = { P[0]-a[0], P[1]-a[1], P[2]-a[2] };
            // r = l d + e y: solved in the plane by its Gram matrix.
            double dd = 0, dy = 0, yy = 0, rd = 0, ry = 0;
            for ( int k = 0 ; k < 3 ; k++ ) { dd += d[k]*d[k]; dy += d[k]*y[k]; yy += y[k]*y[k]; rd += r[k]*d[k]; ry += r[k]*y[k]; }
            const double D = dd * yy - dy * dy, l = ( rd * yy - ry * dy ) / D, e = ( ry * dd - rd * dy ) / D;
            if ( l < 0 || l > 1 || fabs( e ) > hw + 0.5 * cs ) continue;
            double h, sl[2];
            if ( tileCell( g, ci, cj, &h, sl, NULL ) ) continue;
            const double z = h + hPad * sqrt( 1 + sl[0]*sl[0] + sl[1]*sl[1] ) - P[2];
            if ( z <= zBest ) continue;
            zBest = z; eB = e;
            for ( int k = 0 ; k < 3 ; k++ ) { nB[k] = n[k] / n[2]; PB[k] = P[k]; }
            geB[0] = -d[1] / n[2]; geB[1] = d[0] / n[2];
        }
        if ( zBest <= 0 ) continue;
        double w = ( hw + 0.5 * cs - fabs( eB ) ) / cs, dw = 0;
        if ( w >= 1 ) w = 1; else dw = eB > 0 ? -1 / cs : 1 / cs;
        const double A = cs * cs, u = 0.5 * c->ku * zBest * zBest;
        double f[3], mm[3];
        for ( int k = 0 ; k < 3 ; k++ ) f[k] = A * w * c->ku * zBest * nB[k] + ( k < 2 ? A * u * dw * geB[k] : 0 );
        cross3( PB, f, mm );
        for ( int k = 0 ; k < 3 ; k++ ) { F[k] += f[k]; M[k] += mm[k]; }
        U += A * w * u;
    }
    return U;
}

// The force map: minus the gradient of the energy the ground holds, for any
// motion of the stations and any turn of the lateral axis, bristles loaded or
// not; and the total wrench against the slow sum.
static int checkChords( void ) {
    static SoilContact sc;
    double worstG = 0, worstF = 0, worstM = 0, worstU = 0;
    int cells = 0;
    for ( int cas = 0 ; cas < 3 ; cas++ ) {
        Synth sy = { cas == 0 ? 1 : cas == 1 ? 2 : 0, cas == 2 ? 0.35 : 0.5, 0.1, -0.2 };
        TerrainSource src = synthSource( &sy );
        const double hw = 0.18, hPad = 0.06, dt = 1e-4;
        for ( int trial = 0 ; trial < 300 ; trial++ ) {
            const double cs = trial % 2 ? 0.05 : 0.025;
            if ( soilContactInit( &sc, &src, cs, 64 ) ) FAIL( "no soil grid" );
            Strip s;
            stripMake( &s, &src, hPad );
            SoilColumn c = testColumn( dt );
            const double zero[3] = { 0, 0, 0 };
            SoilStats S;

            // Frictionless, against the slow sum.
            double F[3], M[3];
            c.mu = 0;
            c.dt = 0;
            stripLoad( &sc, &s, &c, hw, hPad, zero, zero );
            if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
            const double U = bruteForce( &sc.grid, &s, &c, hw, hPad, F, M );
            double fm = sqrt( F[0]*F[0] + F[1]*F[1] + F[2]*F[2] ), mm = 10 * fm;       // about an origin up to 13 m away
            for ( int k = 0 ; k < 3 ; k++ ) {
                double f = 0, m = 0;
                for ( int i = 0 ; i < NCH ; i++ ) {
                    const SoilChord *q = &sc.chord[i];
                    double x[3], y[3];
                    cross3( q->a, q->fna, x );
                    cross3( q->b, q->fnb, y );
                    f += q->fna[k] + q->fnb[k];
                    m += x[k] + y[k] + q->mn[k];
                }
                worstF = fmax( worstF, fmax( fabs( f - F[k] ), fabs( S.F[k] - F[k] ) ) / fm );
                worstM = fmax( worstM, fmax( fabs( m - M[k] ), fabs( S.M[k] - M[k] ) ) / mm );
            }
            worstU = fmax( worstU, fabs( S.u - U ) / U );
            if ( S.nVoid || S.nSteep ) FAIL( "%d cells without ground, %d steep chords", S.nVoid, S.nSteep );
            cells += S.nCell;

            // Load the bristles by sliding, then hold them and take the slope
            // of the energy every way a belt can move.
            c = testColumn( dt );
            const double u[3] = { rndIn( -1, 1 ), rndIn( -1, 1 ), 0 }, om[3] = { 0, 0, rndIn( -2, 2 ) };
            for ( int n = 0 ; n < 5 ; n++ ) { stripLoad( &sc, &s, &c, hw, hPad, u, om ); soilContactSolve( &sc, &S ); }
            c.dt = 0;
            stripLoad( &sc, &s, &c, hw, hPad, zero, zero );
            soilContactSolve( &sc, &S );
            double dp[ NCH + 1 ][3], th[3], work = 0, gross = 0;
            for ( int i = 0 ; i <= NCH ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) dp[i][k] = rndIn( -1, 1 );
            for ( int k = 0 ; k < 3 ; k++ ) th[k] = rndIn( -5, 5 );
            for ( int i = 0 ; i < NCH ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) {
                const SoilChord *q = &sc.chord[i];
                const double w[3] = { q->fna[k] * dp[i][k], q->fnb[k] * dp[ i+1 ][k], q->mn[k] * th[k] };
                for ( int j = 0 ; j < 3 ; j++ ) { work += w[j]; gross += fabs( w[j] ); }
            }
            double e[2];
            for ( int sg = 0 ; sg < 2 ; sg++ ) {
                const double h = sg ? -1e-7 : 1e-7;
                Strip t = s;
                double ty[3];
                cross3( th, s.y, ty );
                for ( int k = 0 ; k < 3 ; k++ ) {
                    for ( int i = 0 ; i <= NCH ; i++ ) t.p[i][k] += h * dp[i][k];
                    t.y[k] += h * ty[k];
                }
                stripLoad( &sc, &t, &c, hw, hPad, zero, zero );
                e[sg] = soilContactEnergy( &sc, 0 );
            }
            worstG = fmax( worstG, fabs( ( e[0] - e[1] ) / 2e-7 + work ) / gross );
            soilContactFree( &sc );
        }
    }
    // Tiles hold floats: 6e-8 of the pad depth, against sinkages of millimetres.
    if ( worstF > 1e-5 || worstM > 1e-5 || worstU > 1e-5 )
        FAIL( "the chords' forces differ from a cell-by-cell sum by %.3g in force, %.3g in moment, %.3g in energy", worstF, worstM, worstU );
    if ( worstG > 1e-4 ) FAIL( "the normal force is not minus the gradient of the ground's energy: %.3g off", worstG );
    printf( "soil_test: chords: 900 random belts, %d cells each: wrench matches a cell-by-cell sum to %.1e, and forces "
            "are the energy's gradient to %.1e\n", cells / 900, fmax( worstF, worstM ), worstG );
    return 0;
}

// Two things about the ground no vehicle here gets to try. A cell under two
// chords answers to the deeper one, once, whichever comes first. And a tile
// slot recycled between steps does not hand its old cells' bristles to the new
// ground in it, though they were loaded in the very last step.
static int checkCells( void ) {
    static SoilContact sc;
    Synth sy = { 3, 0.5, 0, 0 };
    TerrainSource src = synthSource( &sy );
    const double zero[3] = { 0, 0, 0 }, u[3] = { 0.01, 0, 0 };     // slow enough to stick
    double f[3];
    for ( int cas = 0 ; cas < 3 ; cas++ ) {      // the deeper alone, then with the other after and before it
        SoilStats S;
        Strip s = { 0 };
        SoilColumn c = testColumn( 0 );
        if ( soilContactInit( &sc, &src, 0.05, 16 ) ) FAIL( "no soil grid" );
        s.y[1] = 1;
        for ( int i = 0 ; i <= NCH ; i++ ) { s.p[i][0] = 0.4 + 0.12 * i; s.p[i][1] = 0.8; s.p[i][2] = 2.99; }
        stripLoad( &sc, &s, &c, 0.18, 0, zero, zero );
        if ( cas > 0 ) {
            for ( int i = 0 ; i < NCH ; i++ ) sc.chord[ NCH + i ] = sc.chord[i];
            for ( int i = 0 ; i < NCH ; i++ ) sc.chord[ cas == 1 ? NCH + i : i ].a[2] = sc.chord[ cas == 1 ? NCH + i : i ].b[2] = 2.995;
            sc.nchord *= 2;
        }
        soilContactSolve( &sc, &S );
        f[ cas ] = S.F[2];
        soilContactFree( &sc );
    }
    if ( !( f[0] > 0 ) || fabs( f[1] - f[0] ) > 1e-9 * f[0] || fabs( f[2] - f[0] ) > 1e-9 * f[0] )
        FAIL( "a cell under two chords pushes with %.6g or %.6g N, not the deeper one's %.6g", f[1], f[2], f[0] );

    if ( soilContactInit( &sc, &src, 0.05, 1 ) ) FAIL( "no soil grid" );
    double t[3];
    for ( int n = 0 ; n < 3 ; n++ ) {            // the same place twice, then the same cells of another tile
        SoilStats S;
        Strip s = { 0 };
        SoilColumn c = testColumn( 1e-4 );
        s.y[1] = 1;
        for ( int i = 0 ; i <= NCH ; i++ ) { s.p[i][0] = 0.4 + 0.1 * i + ( n == 2 ? 1.6 : 0 ); s.p[i][1] = 0.8; s.p[i][2] = 2.99; }
        stripLoad( &sc, &s, &c, 0.18, 0, u, zero );
        soilContactSolve( &sc, &S );
        t[n] = S.F[0];
        if ( !S.nCell || S.nVoid ) FAIL( "step %d found %d cells and %d without ground", n, S.nCell, S.nVoid );
    }
    if ( sc.grid.nEvict != 1 ) FAIL( "%ld tiles recycled, not the one this is about", sc.grid.nEvict );
    if ( !( fabs( t[1] ) > 1.001 * fabs( t[0] ) ) || fabs( t[2] - t[0] ) > 1e-6 * fabs( t[0] ) )
        FAIL( "new ground in a recycled tile answers with %.6g N, not a first touch's %.6g (a second step's is %.6g)", t[2], t[0], t[1] );
    soilContactFree( &sc );
    printf( "soil_test: cells: the deeper of two chords counts, once; a recycled tile starts clean\n" );
    return 0;
}

// The side edges. A rigid strip pressed into level ground slides sideways and
// spins, so cells come in under one edge and go out under the other all the
// time. Nothing here is integrated, so nothing hides: the work done on the
// ground must be what it holds plus what it lost.
static int checkEdges( void ) {
    static SoilContact sc;
    double off[3], edgeWork = 0, total = 0;
    for ( int r = 0 ; r < 3 ; r++ ) {
        Synth sy = { 3, 0.5, 0, 0 };
        TerrainSource src = synthSource( &sy );
        const double dt = 4e-4 / ( 1 << r ), hw = 0.18, T = 0.8;
        if ( soilContactInit( &sc, &src, 0.05, 64 ) ) FAIL( "no soil grid" );
        SoilColumn c = testColumn( dt );
        c.mu = 0;                                // the edges alone, with no friction loss to hide in
        double work = 0, loss = 0, gross = 0, edge = 0, u0 = 0, u1 = 0;
        const int N = (int)( T / dt + 0.5 );
        for ( int n = 0 ; n <= N ; n++ ) {
            const double t = n * dt, om[3] = { 0, 0, 1.5 }, yaw = 0.3 + om[2] * t;
            const double ce[3] = { 0.2 * t, 0.7 * t, 0 }, ve[3] = { 0.2, 0.7, 0 };
            Strip s;
            SoilStats S;
            s.y[0] = -sin( yaw ); s.y[1] = cos( yaw ); s.y[2] = 0;
            for ( int i = 0 ; i <= NCH ; i++ ) {
                const double l = ( i - NCH / 2 ) * 0.12;
                const double x = ce[0] + l * cos( yaw ), y = ce[1] + l * sin( yaw );
                s.p[i][0] = x; s.p[i][1] = y;
                // Level, 1 cm into level ground, turned up at the ends.
                s.p[i][2] = 3.0 - 0.01 + ( i == 0 || i == NCH ? 0.08 : 0 );
            }
            stripLoad( &sc, &s, &c, hw, 0, ve, om );
            for ( int i = 0 ; i < NCH ; i++ ) {
                SoilChord *k = &sc.chord[i];
                const double ra[3] = { k->a[0]-ce[0], k->a[1]-ce[1], 0 }, rb[3] = { k->b[0]-ce[0], k->b[1]-ce[1], 0 };
                double a[3], b[3];
                cross3( om, ra, a ); cross3( om, rb, b );
                for ( int d = 0 ; d < 3 ; d++ ) { k->ua[d] += a[d]; k->ub[d] += b[d]; }
            }
            if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
            // Trapezoid over the run.
            const double wt = n == 0 || n == N ? 0.5 * dt : dt;
            for ( int i = 0 ; i < NCH ; i++ ) for ( int d = 0 ; d < 3 ; d++ ) {
                const SoilChord *k = &sc.chord[i];
                work -= wt * ( k->fna[d] * k->ua[d] + k->fnb[d] * k->ub[d] + ( k->mn[d] + k->mt[d] ) * om[d] );
            }
            loss  += wt * S.loss;
            edge  += wt * S.edge;
            gross += wt * S.edgeGross;
            if ( n == 0 ) u0 = S.u;
            u1 = S.u;
        }
        off[r] = fabs( work - ( u1 - u0 ) - loss ) / gross;
        edgeWork = gross; total = fabs( edge );
        soilContactFree( &sc );
    }
    if ( off[2] > 0.01 || off[2] > 0.7 * off[0] + 1e-4 )
        FAIL( "cells crossing the side edges leave %.3g, %.3g, %.3g of their energy unaccounted for as dt halves", off[0], off[1], off[2] );
    printf( "soil_test: side edges: a strip sliding and spinning passed %.0f J in and out through them (%.0f J net), "
            "%.2f%% -> %.2f%% unaccounted for as dt goes 4e-4 -> 1e-4 s\n", edgeWork, total, 100 * off[0], 100 * off[2] );
    return 0;
}

// ---------------------------------------------------------------------------
// Rigid tracks in soil that yields
// ---------------------------------------------------------------------------

// A strip along x turned by 'yaw', at p[], with everything moving at u.
static void pushLoad( SoilContact *sc, const double p[][3], int n, const double y[3], const SoilColumn *c, double hw, const double u[3] ) {
    soilContactBegin( sc );
    sc->par[0][0] = *c;
    sc->npar = 1;
    for ( int i = 0 ; i + 1 < n ; i++ ) {
        SoilChord *k = &sc->chord[ sc->nchord++ ];
        memset( k, 0, sizeof *k );
        for ( int d = 0 ; d < 3 ; d++ ) { k->a[d] = p[i][d]; k->b[d] = p[ i+1 ][d]; k->y[d] = y[d]; k->ua[d] = k->ub[d] = u[d]; }
        k->hw = hw;
    }
}

// A rigid track pushed along at a fixed depth over fresh soil: 2.67 m flat with
// 23 degree ramps, no friction and no damper. Its load is the pressure curve
// integrated along the profile, and its drag -- compaction resistance, all of it
// from the nose pushing up and back -- is the work it leaves in the ground per
// metre. Then the same strip pushed SIDEWAYS, where that work can only come from
// the side edge.
// The shear's lever arm on a belt's chord. Turned as a rigid body the pad face must
// move as the body does, and for any motion at all the forces handed back must do
// the work the shear does there.
static int checkArm( void ) {
    double rigid = 0, work = 0, off = 0;
    for ( int n = 0 ; n < 2000 ; n++ ) {
        SoilChord c;
        memset( &c, 0, sizeof c );
        const double z = -0.03;
        double e[3], om[3], ob[3], t[3], r[3], ru[3], F[3], g[3], m[3], w[3], L = 0, dot = 0;
        for ( int k = 0 ; k < 3 ; k++ ) { c.y[k] = rndIn( -1, 1 ); e[k] = rndIn( -1, 1 ); }
        const double ly = sqrt( c.y[0]*c.y[0] + c.y[1]*c.y[1] + c.y[2]*c.y[2] );
        for ( int k = 0 ; k < 3 ; k++ ) { c.y[k] /= ly; }
        for ( int k = 0 ; k < 3 ; k++ ) dot += e[k] * c.y[k];
        for ( int k = 0 ; k < 3 ; k++ ) { e[k] = 0.05 * ( e[k] - dot * c.y[k] ); L += e[k] * e[k]; }   // across y, as a belt's is
        if ( L < 1e-5 ) continue;
        for ( int k = 0 ; k < 3 ; k++ ) {
            c.a[k] = rndIn( -1, 1 ); c.b[k] = c.a[k] + e[k];
            om[k] = rndIn( -2, 2 ); ob[k] = rndIn( -2, 2 ); F[k] = rndIn( -1, 1 );
        }
        cross3( om, c.y, c.uy );
        double spin[3];
        cross3( om, e, spin );
        for ( int k = 0 ; k < 3 ; k++ ) { c.ua[k] = 1.0; c.ub[k] = 1.0 + spin[k]; }
        soilBeltArm( &c, z, t, r, ru );
        cross3( om, r, w );
        double len = 0, side = 0;
        for ( int k = 0 ; k < 3 ; k++ ) { rigid = fmax( rigid, fabs( ru[k] - w[k] ) ); len += r[k] * r[k]; side += r[k] * e[k]; }
        off = fmax( off, fmax( fabs( sqrt( len ) + z ), fabs( side ) ) );
        cross3( t, c.y, w );                          // the chord's inside, away from the ground
        if ( r[0]*w[0] + r[1]*w[1] + r[2]*w[2] > 0 ) FAIL( "a belt's pad is on the wheels' side" );
        // Now bending as well: the ends move as they like.
        for ( int k = 0 ; k < 3 ; k++ ) c.ub[k] += ob[k];
        soilBeltArm( &c, z, t, r, ru );
        soilBeltArmBack( &c, z, F, g, m );
        double in = 0, out = 0;
        for ( int k = 0 ; k < 3 ; k++ ) { in += F[k] * ru[k]; out += g[k] * ( c.ub[k] - c.ua[k] ) + m[k] * om[k]; }
        work = fmax( work, fabs( in - out ) );
    }
    ModelBelt mb;
    memset( &mb, 0, sizeof mb );
    mb.padZ = -0.03;
    if ( soilBeltPad( &mb ) != 0 ) FAIL( "a belt with no stiffness was given a lever arm" );
    mb.d.EI = 1;
    if ( soilBeltPad( &mb ) != mb.padZ ) FAIL( "a belt's shear acts %g m from the pin line, not %g", soilBeltPad( &mb ), mb.padZ );
    if ( rigid > 1e-12 || off > 1e-12 ) FAIL( "a turning belt's pad face moves wrong by %.3g, sits wrong by %.3g", rigid, off );
    if ( work > 1e-12 ) FAIL( "the shear's arm gives back %.3g W more or less than it takes", work );
    printf( "soil_test: belt pad: turns with its chord to %.0e, and gives back the shear's work to %.0e\n", rigid, work );
    return 0;
}

static int checkPushed( void ) {
    static SoilContact sc;
    Synth sy = { 3, 0.5, 0, 0 };
    TerrainSource src = synthSource( &sy );
    const double hw = 0.18, L = 2.67, tn = tan( 23 * M_PI / 180 ), v = 2;
    const double DEPTH[ NSOIL ] = { 0.05, 0.01, 0.006, 0.3 };
    double wF = 0, wD = 0, wB = 0, wS = 0, drag[ NSOIL ];
    for ( int k = 0 ; k < NSOIL ; k++ ) for ( int way = 0 ; way < 3 ; way++ ) {
        const double z0 = DEPTH[k], yaw = way == 1 ? 17 * M_PI / 180 : 0, side = way == 2;
        if ( soilContactInit( &sc, &src, 0.05, 64 ) ) FAIL( "no soil grid" );
        const double y[3] = { -sin( yaw ), cos( yaw ), 0 };
        const double u[3] = { side ? 0 : v * cos( yaw ), side ? v : v * sin( yaw ), 0 };
        const double rise = z0 + 0.02, run = rise / tn;
        const double from = side ? 0.8 : L + 2 * z0 / tn + 0.3, end = from + 1.0;     // steady after a length, then 20 cells
        double F[3] = { 0, 0, 0 }, paid = 0, paidLate = 0, edge = 0, late = 0, dt;
        SoilColumn c = testSlick( k, 0 );
        // Behind the track the soil comes back up over a millimetre or two of
        // travel, and that is part of the drag: steps of 0.09 mm while measuring.
        for ( double t = 0 ; t * v < end ; t += dt ) {
            c.dt = dt = t * v < from ? 5e-4 : 4.5e-5;
            double p[4][3];
            const double sx[4] = { -0.5 * L - run, -0.5 * L, 0.5 * L, 0.5 * L + run };
            for ( int i = 0 ; i < 4 ; i++ ) {
                p[i][0] = sx[i] * cos( yaw ) + u[0] * t + 0.011;
                p[i][1] = sx[i] * sin( yaw ) + u[1] * t + 0.017;
                p[i][2] = 3.0 - z0 + ( i == 0 || i == 3 ? rise : 0 );
            }
            // Sideways, the flat alone: no ramps to share the work.
            SoilStats S;
            if ( side ) pushLoad( &sc, p + 1, 2, y, &c, hw, u );
            else pushLoad( &sc, p, 4, y, &c, hw, u );
            if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
            paid += dt * S.sink;
            if ( t * v < from ) continue;
            for ( int i = 0 ; i < 3 ; i++ ) F[i] += dt * S.F[i];
            paidLate += dt * S.sink;
            edge += dt * S.sinkEdge;
            late += dt;
        }
        const double Y = slowYield( k, z0 ), W = slowWork( k, z0 ), give = 0.5 * Y * Y / c.ku, D = W - give;
        const double along = ( F[0] * u[0] + F[1] * u[1] ) / v / late, Fz = F[2] / late;
        const SoilRuts R = soilRutsIn( &sc, -100, 100, 0 );
        if ( !side ) {
            const double want = 2 * hw * ( L * Y + ( W + give ) / tn );
            wF = fmax( wF, fabs( Fz / want - 1 ) );
            wD = fmax( wD, fabs( -along / ( 2 * hw * D ) - 1 ) );
            wB = fmax( wB, fabs( paidLate / ( late * v ) / ( 2 * hw * D ) - 1 ) );
            // It stands in the ground where it is, having sunk there at once at
            // the start: the flat was never paid for, so only the rest is.
            if ( way == 0 ) drag[k] = -along;
            if ( fabs( R.rutMax - ( z0 - Y / c.ku ) ) > 1e-9 ) FAIL( "%s: a rut %.4g m deep, not %.4g", SOIL[k].name, R.rutMax, z0 - Y / c.ku );
        } else {
            wS = fmax( wS, fabs( -along / ( L * D ) - 1 ) );
            wS = fmax( wS, fabs( edge / ( late * v ) / ( L * D ) - 1 ) );
            // The ground's own account of the whole run: the strip as it first
            // came down, unpaid, and all it swept after that.
            const double swept = R.work - 2 * hw * L * D;
            wS = fmax( wS, fabs( swept / paid - 1 ) );
        }
        soilContactFree( &sc );
    }
    // Back and forth sideways by less than a cell while sinking a little all the
    // time: most cells at the edges are pressed deeper while only partly covered.
    double wavy;
    {
        const double dt = 2e-5, y[3] = { 0, 1, 0 };
        SoilColumn c = testSlick( 1, dt );
        if ( soilContactInit( &sc, &src, 0.05, 64 ) ) FAIL( "no soil grid" );
        double paid = 0, down = 0, held = 0;
        for ( int n = 0 ; n < 50000 ; n++ ) {
            const double t = n * dt, w = 2 * M_PI * 3, z = 0.02 * t;
            const double u[3] = { 0, 0.03 * w * cos( w * t ), -0.02 };
            const double p[2][3] = { { 0.011, 0.03 * sin( w * t ), 3 - z }, { 1.011, 0.03 * sin( w * t ), 3 - z } };
            SoilStats S;
            pushLoad( &sc, p, 2, y, &c, hw, u );
            if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
            paid += dt * S.sink;
            down -= dt * ( S.F[1] * u[1] + S.F[2] * u[2] );
            held = S.u;
        }
        const SoilRuts R = soilRutsIn( &sc, -100, 100, 0 );
        wavy = fmax( fabs( R.work / paid - 1 ), fabs( ( down - held ) / paid - 1 ) );
        soilContactFree( &sc );
    }
    if ( wavy > 0.01 ) FAIL( "ground pressed deeper while half covered accounts for its work only to %.3g", wavy );
    if ( wF > 0.01 || wD > 0.01 || wB > 0.01 )
        FAIL( "a pushed track is off the integral by %.3g in load, %.3g in drag, %.3g in work", wF, wD, wB );
    if ( wS > 0.015 ) FAIL( "a track pushed sideways is off the work of the ground it covers by %.3g", wS );
    printf( "soil_test: pushed track: load within %.2f%% of the integral, compaction drag within %.2f%% (%.0f, %.0f, %.0f, %.0f N on "
            "sand, loam, clay, snow), pushed sideways within %.2f%%, "
            "weaving within %.2f%%\n", 100 * wF, 100 * fmax( wD, wB ), drag[0], drag[1], drag[2], drag[3], 100 * wS, 100 * wavy );
    return 0;
}

// THE SAME TRACK DRIVING. Its belt runs back under it at vt while it goes
// forward at v = ( 1 - slip ) vt, and the pull is the textbook integral along the
// profile: each point of ground meets the front ramp, then the flat, and is
// sheared by what the belt has moved over it since. On the ramp the belt comes
// down and back at vt along its slope, so even at no slip at all it passes the
// ground by vt ( 1 - cos ) along its face, and pulls. Behind, the ground is let go
// of within the millimetre it springs back.
static int checkPulled( void ) {
    static SoilContact sc;
    Synth sy = { 3, 0.5, 0, 0 };
    TerrainSource src = synthSource( &sy );
    const double hw = 0.18, L = 2.67, th = 23 * M_PI / 180, tn = tan( th ), v = 2;
    const double DEPTH[ NSOIL ] = { 0.05, 0.01, 0.006, 0.3 }, SLIP[4] = { 0, 0.05, 0.20, 0.40 };
    double worst = 0, still = 0, bare = 0, wz = 0, pull[ NSOIL ][4], coarse = 0;
    for ( int k = 0 ; k < NSOIL ; k++ ) for ( int m = 0 ; m < 4 ; m++ ) {
        const double z0 = DEPTH[k], vt = v / ( 1 - SLIP[m] ), rise = z0 + 0.02, run = rise / tn;
        const double y[3] = { 0, 1, 0 };
        if ( soilContactInit( &sc, &src, 0.05, 64 ) ) FAIL( "no soil grid" );
        SoilColumn c = testSoil( k, 0 );
        c.cn = 0;
        const double from = L + 2 * z0 / tn + 0.3, end = from + 0.5;
        double F[3] = { 0, 0, 0 }, late = 0, lo = 1e30, hi = -1e30;
        for ( double t = 0 ; t * v < end ; t += c.dt ) {
            // At no slip the nose does it all, and of that only what is past 'hold'.
            c.dt = !m ? 3e-5 : t * v < from ? 2.5e-4 : 4.5e-5;
            const double sx[4] = { -0.5 * L - run, -0.5 * L, 0.5 * L, 0.5 * L + run };
            double p[4][3];
            for ( int i = 0 ; i < 4 ; i++ ) {
                p[i][0] = sx[i] + v * t + 0.011;
                p[i][1] = 0.017;
                p[i][2] = 3.0 - z0 + ( i == 0 || i == 3 ? rise : 0 );
            }
            const double u0[3] = { 0, 0, 0 };
            pushLoad( &sc, p, 4, y, &c, hw, u0 );
            for ( int i = 0 ; i < 3 ; i++ ) {    // the belt's own motion, rear ramp to front
                const double a = i == 0 ? -th : i == 2 ? th : 0, u[3] = { v - vt * cos( a ), 0, -vt * sin( a ) };
                memcpy( sc.chord[i].ua, u, sizeof u );
                memcpy( sc.chord[i].ub, u, sizeof u );
            }
            SoilStats S;
            if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
            if ( t * v < from ) continue;
            for ( int i = 0 ; i < 3 ; i++ ) F[i] += c.dt * S.F[i];
            late += c.dt;
            lo = fmin( lo, S.F[0] ); hi = fmax( hi, S.F[0] );
        }
        // The integral, front to rear, nothing from soil.h.
        const double tph = tan( SOIL[k].phi * M_PI / 180 ), coh = 1e3 * SOIL[k].coh, Y = slowYield( k, z0 ), give = Y / c.ku;
        const double xf = z0 / tn, xb = give / tn;
        const int N = 200000;
        double Fx = 0, Fz = 0, Fs = 0, j = 0, el = 0, J = 0;
        for ( int i = 0 ; i < N ; i++ ) {
            const double h = ( xf + L + xb ) / N, x = ( i + 0.5 ) * h;
            const double z = x < xf ? x * tn : x < xf + L ? z0 : z0 - ( x - xf - L ) * tn;
            const double pr = x < xf + L ? slowYield( k, z ) : Y - c.ku * ( z0 - z );
            const double slope = x < xf ? tn : x < xf + L ? 0 : -tn;
            // Along the face: vt back, less the vehicle's own motion along it.
            j += ( vt - v * ( slope != 0 ? cos( th ) : 1 ) ) / v * h;
            if ( pr <= 10e3 ) j = J = 0;         // not held yet, or no longer
            const double sh = ( coh + pr * tph ) * ( 1 - exp( -j / SOIL[k].K ) );
            Fx += 2 * hw * h * ( sh - pr * slope );
            Fz += 2 * hw * h * ( pr + sh * slope );
            // The same with the ground's elastic give in series, which the
            // textbook leaves out: under a millimetre, but at no slip a nose
            // shears its ground by only a few.
            const double dj = ( vt / ( slope != 0 ? cos( th ) : 1 ) - v ) / v * h;
            const double lim = ( coh + pr * tph ) * ( 1 - exp( -J / SOIL[k].K ) ), over = c.kt * ( el + dj ) - lim;
            if ( over > 0 ) { J += over / c.kt * ( slope != 0 ? cos( th ) : 1 ); el = lim / c.kt; } else el += dj;
            Fs += 2 * hw * h * ( c.kt * el - pr * slope );
        }
        pull[k][m] = F[0] / late;
        if ( m == 0 ) { bare = fmax( bare, fabs( F[0] / late / Fx - 1 ) ); still = fmax( still, fabs( F[0] / late / Fs - 1 ) ); }
        else worst = fmax( worst, fabs( F[0] / late / Fx - 1 ) );
        wz = fmax( wz, fabs( F[2] / late / Fz - 1 ) );
        coarse = fmax( coarse, ( hi - lo ) / Fz );
        soilContactFree( &sc );
    }
    if ( worst > 0.01 || still > 0.01 || wz > 0.01 )
        FAIL( "a driving track is off the integral by %.3g in pull, %.3g at no slip, %.3g in load", worst, still, wz );
    printf( "soil_test: driving track: pull within %.2f%% of the textbook integral at 5, 20 and 40%% slip; at none within %.2f%%, "
            "or %.2f%% with the ground's elastic give; at 0, 5, 20, 40%%", 100 * worst, 100 * bare, 100 * still );
    for ( int k = 0 ; k < NSOIL ; k++ ) printf( "; %s %.0f %.0f %.0f %.0f N", SOIL[k].name, pull[k][0], pull[k][1], pull[k][2], pull[k][3] );
    printf( "; ripple up to %.1f%% of the load\n", 100 * coarse );
    return 0;
}

// A rut is still there when the vehicle comes back, though its tile has been
// recycled many times over; and it has to be pressed DEEPER to cost anything.
static int checkReturn( void ) {
    static SoilContact sc;
    Synth sy = { 3, 0.5, 0, 0 };
    TerrainSource src = synthSource( &sy );
    if ( soilContactInit( &sc, &src, 0.05, 3 ) ) FAIL( "no soil grid" );
    const double y[3] = { 0, 1, 0 }, u[3] = { 0, 0, 0 };
    SoilColumn c = testSoil( 1, 1e-4 );
    c.cn = 0;                                    // it is moved in jumps
    double F[4], sink[4], work[2];
    for ( int n = 0 ; n < 4 + 40 ; n++ ) {
        // Down 10 mm and up half a millimetre at the origin; twenty tiles away and
        // back; the same spot at the height it was left; and deeper.
        const int k = n < 2 ? n : n < 42 ? -1 : n - 40;
        const double x = k >= 0 ? 0.3 : 1.6 * ( n - 1 ) + 0.3, z = k == 0 ? 0.010 : k == 3 ? 0.012 : 0.0095;
        const double p[2][3] = { { x, 0.61, 3 - z }, { x + 1.0, 0.61, 3 - z } };
        SoilStats S;
        pushLoad( &sc, p, 2, y, &c, 0.18, u );
        if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
        if ( S.nVoid ) FAIL( "step %d found cells without ground", n );
        if ( k < 0 ) continue;
        F[k] = S.F[2];
        sink[k] = S.sink;
        if ( k == 1 || k == 2 ) work[ k - 1 ] = soilRutsIn( &sc, 0, 1.5, 0 ).work;
    }
    if ( sc.grid.nEvict < 30 || sc.lost ) FAIL( "%ld tiles recycled, %d ruts lost: not a test", sc.grid.nEvict, sc.lost );
    // To the resolution ruts are put away with: 0.01 mm of 4e7 Pa/m, over 0.36 m^2.
    if ( fabs( F[2] - F[1] ) > 1e-5 * c.ku * 0.36 || sink[2] > 0 || fabs( work[1] / work[0] - 1 ) > 2e-3 )
        FAIL( "a rut came back pushing with %.0f N, not %.0f, holding %.4g J, not %.4g", F[2], F[1], work[1], work[0] );
    if ( F[3] < F[0] ) FAIL( "a rut pressed deeper pushes back less" );
    printf( "soil_test: ruts: one comes back after its tile was recycled (%d put away), %.0f N against %.0f N before\n", sc.nsaved, F[2], F[1] );
    soilContactFree( &sc );
    return 0;
}

// ---------------------------------------------------------------------------
// Looking, saving, editing (soil_engine.h)
// ---------------------------------------------------------------------------

#define WALK_N    400
#define WALK_SAVE 230
#define WALK_TI   8          // the walk's tiles are 0 .. WALK_TI-1, in one row

// Step n of a shoe pressed in and dragged along over a patchwork of loam, clay and
// rigid ground, out over six tiles and back through its own ruts, with room for
// three of them. It rides on its positions, so it leans on what the last step left.
static int walkStep( SoilContact *sc, int n, int keep, SoilStats *S ) {
    const double y[3] = { 0, 1, 0 }, u[3] = { 0, 0, 0 };
    const double x = 0.3 + 0.045 * ( n < WALK_N / 2 ? n : WALK_N - n ), e = 0.61 + 0.02 * sin( 0.21 * n ), z = 0.006 + 0.005 * sin( 0.37 * n );
    const double p[2][3] = { { x, e, 3 - z }, { x + 0.8, e + 0.05, 3 - 0.7 * z } };
    SoilColumn c = testColumn( 1e-3 );
    c.cn = 0;                                    // it moves in jumps
    pushLoad( sc, p, 2, y, &c, 0.18, u );
    sc->chord[0].rides = 1;
    for ( int k = 1 ; k < 3 ; k++ ) {
        sc->par[0][k] = testSoil( k, 1e-3 );
        sc->par[0][k].cn = 0;
        sc->par[0][k].keep = keep;
        sc->soilOf[k] = (unsigned char)k;
    }
    return soilContactSolve( sc, S );
}

static size_t walkSave( const SoilContact *sc, unsigned char **buf ) {
    SoilOut o = { NULL, 0, 0 };
    soilSave( sc, &o );
    *buf = (unsigned char *)malloc( o.n );
    o.p = *buf;
    o.cap = o.n;
    o.n = 0;
    if ( *buf ) soilSave( sc, &o );
    return o.n;
}

// The ground as an engine has it: only what it was told had changed.
typedef struct { float rut[ WALK_TI ][ HF_TILE * HF_TILE ]; int told, never; } Mirror;

static int mirrorUpdate( SoilContact *sc, Mirror *m ) {
    static HfTile scratch;
    static SoilView v;
    int t[2][2], n;
    while ( ( n = soilTakeChanged( sc, t, 2 ) ) > 0 ) for ( int i = 0 ; i < n ; i++ ) {
        if ( t[i][0] < 0 || t[i][0] >= WALK_TI || t[i][1] != 0 || soilViewTile( sc, t[i][0], 0, &scratch, &v ) ) return 1;
        memcpy( m->rut[ t[i][0] ], v.rut, sizeof v.rut );
        m->told++;
    }
    return 0;
}

// True to what putting a tile away rounds, which is not worth a redraw.
static int mirrorIsTrue( SoilContact *sc, const Mirror *m ) {
    static HfTile scratch;
    static SoilView v;
    for ( int t = 0 ; t < WALK_TI ; t++ ) {
        if ( soilViewTile( sc, t, 0, &scratch, &v ) ) return 0;
        for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) if ( fabs( v.rut[q] - m->rut[t][q] ) > 0.51 * SOIL_ZM ) return 0;
    }
    return 1;
}

// A walk saved in the middle and taken up again, by the same ground or by another,
// ends as the one that was never interrupted: its whole save is the same bytes. So
// does one that is watched. And whoever draws only the tiles listed as changed has
// the ground right all along, over a restore too.
static int checkSave( void ) {
    static SoilContact plain, seen, other;
    static Mirror ma, mb;
    Synth sy = { 3, 0.5, 0, 0 };
    const TerrainSource src = synthSource( &sy );
    size_t nMid = 0;
    int nDrawn = 0;
    for ( int keep = 0 ; keep < 2 ; keep++ ) {
        unsigned char *mid, *soon, *end, *b;
        size_t nSoon = 0;
        SoilStats S;
        memset( &ma, 0, sizeof ma );
        memset( &mb, 0, sizeof mb );
        if ( soilContactInit( &plain, &src, 0.05, 3 ) || soilContactInit( &seen, &src, 0.05, 3 ) || soilContactInit( &other, &src, 0.05, 3 ) )
            FAIL( "no soil grid" );
        for ( int n = 0 ; n < WALK_N ; n++ ) {
            if ( walkStep( &plain, n, keep, &S ) || S.nVoid ) FAIL( "the walk lost its ground" );
            if ( n == WALK_SAVE + 2 ) nSoon = walkSave( &plain, &soon );     // before what was loaded then is forgotten
        }
        if ( plain.grid.nEvict < 6 || plain.nsaved < 5 ) FAIL( "the walk put %d tiles away: not a test", plain.nsaved );
        const size_t nEnd = walkSave( &plain, &end );

        for ( int n = 0 ; n < WALK_SAVE ; n++ ) if ( walkStep( &seen, n, keep, &S ) || mirrorUpdate( &seen, &ma ) ) FAIL( "watching the walk failed" );
        nMid = walkSave( &seen, &mid );
        for ( int again = 0 ; again < 4 ; again++ ) {
            // On from there; back, by the same ground; by another, already walked on;
            // and with the terrain away while it is restored.
            SoilContact *sc = again < 2 ? &seen : &other;
            Mirror *m = again < 2 ? &ma : &mb;
            if ( again == 2 ) for ( int n = 0 ; n < 60 ; n++ ) if ( walkStep( sc, 60 + n, keep, &S ) || ( n < 50 && mirrorUpdate( sc, m ) ) ) FAIL( "the other walk failed" );
            sy.refuse = again == 3;
            if ( again ) {
                SoilIn in = { mid, 0, nMid }, in2 = in;
                if ( soilRestore( sc, &in, 0 ) || in.n != nMid || soilRestore( sc, &in2, 1 ) || in2.n != nMid ) FAIL( "a save was refused" );
            }
            sy.refuse = 0;
            if ( mirrorUpdate( sc, m ) || !mirrorIsTrue( sc, m ) ) FAIL( "what is drawn is not the ground, restored for the %d. time", again );
            for ( int n = WALK_SAVE ; n < WALK_N ; n++ ) {
                if ( walkStep( sc, n, keep, &S ) || ( n % 7 == 0 && mirrorUpdate( sc, m ) ) ) FAIL( "the walk failed" );
                if ( n != WALK_SAVE + 2 ) continue;
                if ( walkSave( sc, &b ) != nSoon || memcmp( b, soon, nSoon ) ) FAIL( "a walk taken up again (%d) is elsewhere three steps on", again );
                free( b );
            }
            if ( walkSave( sc, &b ) != nEnd || memcmp( b, end, nEnd ) ) FAIL( "a walk taken up again (%d) ended up elsewhere", again );
            free( b );
            if ( mirrorUpdate( sc, m ) || !mirrorIsTrue( sc, m ) ) FAIL( "what is drawn is not the ground at the end of walk %d", again );
        }
        nDrawn = ma.told;
        // Cut short anywhere it is refused, and refusing it touches nothing.
        for ( size_t cut = 0 ; cut < nMid ; cut += 1 + cut / 40 ) {
            SoilIn in = { mid, 0, cut };
            if ( !soilRestore( &seen, &in, 0 ) ) FAIL( "a save cut to %zu of %zu bytes was accepted", cut, nMid );
        }
        if ( walkSave( &seen, &b ) != nEnd || memcmp( b, end, nEnd ) ) FAIL( "a refused save left its mark" );
        free( b );
        soilContactFree( &plain );
        soilContactFree( &other );
        soilContactFree( &seen );
        if ( soilContactInit( &other, &src, 0.05, 4 ) ) FAIL( "no soil grid" );
        SoilIn in = { mid, 0, nMid };
        if ( !soilRestore( &other, &in, 0 ) ) FAIL( "a save of 3 tiles was accepted by a pool of 4" );
        soilContactFree( &other );
        free( mid );
        free( soon );
        free( end );
    }
    printf( "soil_test: a walk saved (%.0f KB) and taken up again ends on the same bits, watched or not; %d tiles drawn keep it true\n",
            nMid / 1024.0, nDrawn );
    return 0;
}

// Terrain raised under a track and beside it. The ruts ride up with it, or are gone
// where the ground is new, put away or not; and the damper does not take the jump
// for a speed.
static int checkEdits( void ) {
    static SoilContact sc;
    static HfTile scratch;
    static SoilView v0, v1;
    const double y[3] = { 0, 1, 0 }, u[3] = { 0, 0, 0 };
    for ( int fresh = 0 ; fresh < 2 ; fresh++ ) for ( int away = 0 ; away < 2 ; away++ ) {
        Synth sy = { 3, 0.5, 0, 0 };
        const TerrainSource src = synthSource( &sy );
        SoilColumn c = testSoil( 1, 1e-4 );
        SoilStats S;
        double low = 1e30, high = 0;
        if ( soilContactInit( &sc, &src, 0.05, 6 ) ) FAIL( "no soil grid" );
        // A rut from 1.7 to 2.9 m, all in the second tile, and off it again.
        const double p[2][3] = { { 1.7, 0.61, 2.98 }, { 2.9, 0.61, 2.98 } };
        const double off[2][3] = { { 41.7, 0.61, 2.98 }, { 42.9, 0.61, 2.98 } };
        pushLoad( &sc, p, 2, y, &c, 0.18, u );
        if ( soilContactSolve( &sc, &S ) || S.F[2] < 1e4 || soilViewTile( &sc, 1, 0, &scratch, &v0 ) ) FAIL( "no rut" );
        for ( int k = 0 ; away && k < 8 ; k++ ) { tileGridBeginStep( &sc.grid ); int slot; soilTileGet( &sc, 30 + k, 0, &slot ); }
        if ( ( tileFind( &sc.grid, 1, 0 ) < 0 ) != away ) FAIL( "the tile is not where it should be" );
        int beside;                              // whose surface bends for a post past its end
        if ( !away ) soilTileGet( &sc, 0, 0, &beside );
        int t[4][2];
        soilTakeChanged( &sc, t, 4 );
        sy.bump = 0.004;
        soilTerrainEdited( &sc, 2, -100, 100, 100, fresh );
        if ( soilTakeChanged( &sc, t, 4 ) != fresh || soilViewTile( &sc, 1, 0, &scratch, &v1 ) ) FAIL( "an edit was not passed on" );
        for ( int q = 0 ; q < HF_TILE * HF_TILE ; q++ ) {
            const double x = 1.6 + ( q % HF_TILE + 0.5 ) * 0.05, want = fresh && x >= 2 ? 0 : v0.rut[q];
            if ( fabs( v1.rut[q] - want ) > 1.1e-5 ) FAIL( "an edit left a rut of %.4g m at x %.3f, not %.4g", v1.rut[q], x, want );
            if ( x > 2.5 && fabs( v1.z0 + v1.h[q] - 3.004 ) > 1e-6 ) FAIL( "the raised ground is at %.6g m", v1.z0 + v1.h[q] );
        }
        if ( away ) { soilContactFree( &sc ); continue; }
        scratch.ti = scratch.tj = 0;
        const HfTile *t0 = &sc.grid.tile[ beside ];
        if ( hfFillTile( &sc.grid, &scratch ) || fabsf( scratch.cell[ HF_TILE - 1 ].gx ) < 1e-6f ) FAIL( "the tile beside does not bend: not a test" );
        if ( t0->zBase != scratch.zBase || memcmp( t0->cell, scratch.cell, sizeof scratch.cell ) ) FAIL( "an edit left the tile beside it as it was" );
        // The track has not moved. On rigid ground it now meets a spring 24 mm in, no more.
        SoilColumn hard = testColumn( 1e-4 );
        pushLoad( &sc, off, 2, y, &hard, 0.18, u );
        sy.bump = 0;
        soilTerrainEdited( &sc, 40, -100, 50, 100, 0 );
        for ( int n = 0 ; n < 2 ; n++ ) {
            pushLoad( &sc, off, 2, y, &hard, 0.18, u );
            if ( n ) { sy.bump = 0.004; soilTerrainEdited( &sc, 40, -100, 50, 100, 0 ); }
            if ( soilContactSolve( &sc, &S ) ) FAIL( "out of memory" );
            for ( int h = 0 ; h < sc.nhit ; h++ ) { low = fmin( low, sc.hit[h].p / hard.ku ); high = fmax( high, sc.hit[h].p / hard.ku ); }
            if ( fabs( low - 0.020 ) > 1e-6 || fabs( high - ( n ? 0.024 : 0.020 ) ) > 1e-6 ) FAIL( "raised ground pushes back as if %.4g m deep", high );
        }
        soilContactFree( &sc );
    }
    printf( "soil_test: edited terrain carries its ruts, or has none where it is new, and is not taken for a moving track\n" );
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
    writeText( G, "ground\nplane 0 0 1 0\nsoil 0 n 0.7 kc 5.27 kphi 1515.04 c 1.72 phi 29 K 0.025\nsoil 3 kphi 700 ku 5e4 kc -1 n 1 # clay\n" );
    if ( modelLoadGround( G, &g, err, sizeof err ) ) FAIL( "%s", err );
    if ( g.nsoil != 2 || g.soil[0].mat != 0 || g.soil[0].n != 0.7 || fabs( g.soil[0].kc - 5270 ) > 1e-9 || fabs( g.soil[0].kphi - 1515040 ) > 1e-6
      || g.soil[0].ku != 4e7 || g.soil[1].mat != 3 || g.soil[1].ku != 5e7 || g.soil[1].kc != -1000
      || g.soil[0].K != 0.025 || fabs( g.soil[0].c - 1720 ) > 1e-9 || fabs( g.soil[0].phi - 29 * M_PI / 180 ) > 1e-12 || g.soil[1].K != 0 ) FAIL( "the soil key was misread" );
    static Model gm;
    gm.ground = g;
    gm.ground.kn = 1e5;
    if ( !groundContactCheckModel( &gm, err, sizeof err ) ) FAIL( "the pad engine accepted soil it cannot sink into" );
    // As a track 0.36 m wide meets them: kc over the width, and the model's own
    // ground where no soil is named.
    static SoilContact sc;
    GroundContactParams gp;
    memset( &gp, 0, sizeof gp );
    gp.gain = gp.mEff = 1;
    soilSetParams( &sc, &gm, &gp, 0.154, 0.36 );
    const SoilColumn *par = sc.par[0];
    if ( par[0].B != 0 || fabs( par[0].ku * 0.154 * 0.36 / 4 - 1e5 ) > 1e-6 || fabs( par[1].B / soilB( 1 ) - 1 ) > 1e-12 || par[1].n != 0.7
      || fabs( par[1].ku / 4e7 - 1 ) > 1e-12 || fabs( par[2].B / ( 7e5 - 1e3 / 0.36 ) - 1 ) > 1e-12 ) FAIL( "soils reach the columns wrong" );
    if ( par[1].mu != 0 || par[1].coh != 0 ) FAIL( "soil has shear strength with friction off" );
    gm.ground.mu = 0.8;
    gp.enableFriction = 1;
    gp.ktFrac = 1;
    soilSetParams( &sc, &gm, &gp, 0.154, 0.36 );
    if ( par[0].mu != 0.8 || par[0].K != 0 || fabs( par[1].mu - tan( 29 * M_PI / 180 ) ) > 1e-12 || fabs( par[1].coh - 1720 ) > 1e-9
      || par[1].K != 0.025 || par[2].mu != 0.8 || par[2].K != 0 || par[2].coh != 0 ) FAIL( "shear strengths reach the columns wrong" );
    if ( soilContactCheckModel( &gm, 0.05, err, sizeof err ) ) FAIL( "%s", err );
    gm.ntrack = 1;
    gm.track[0].hasPad = gm.track[0].hasFext = 1;
    gm.track[0].padWid = 0.36;
    if ( soilContactCheckModel( &gm, 0.05, err, sizeof err ) ) FAIL( "%s", err );
    gm.ground.soil[1].kphi = 6e7;
    if ( !soilContactCheckModel( &gm, 0.05, err, sizeof err ) ) FAIL( "soil stiffer going down than coming back up was accepted" );
    const char *BADG[] = { "ground\nsoil\n", "ground\nsoil 0 n 0.7 kc 5\n", "ground\nsoil 0 n 0.7 kc 5 kphi\n", "ground\nsoil 256 n 1 kc 1 kphi 1\n",
                           "ground\nsoil 0 n 0 kc 1 kphi 1\n", "ground\nsoil 0 n 1 kc 1 kphi 1 ku 0\n", "ground\nsoil 0 n 1 kc 1 kphi 1 mu 1\n",
                           "ground\nsoil 0 n 1 kc 1 kphi 1 c 1 phi 20\n", "ground\nsoil 0 n 1 kc 1 kphi 1 K 0.01\n",
                           "ground\nsoil 0 n 1 kc 1 kphi 1 c 1 phi 20 K 0\n", "ground\nsoil 0 n 1 kc 1 kphi 1 c -1 phi 20 K 0.01\n",
                           "ground\nsoil 0 n 1 kc 1 kphi 1 c 1 phi 80 K 0.01\n", "ground\nsoil 0 n 1 kc 1 kphi 1 c 0 phi 0 K 0.01\n",
                           "ground\nsoil 0 c 1 phi 20 K 0.01\n",
                           "ground\nsoil 0 n 1 kc 1 kphi 1\nsoil 0 n 1 kc 1 kphi 1\n",
                           "ground\nheightfield a.hgt 0 0\n", "ground\nheightfield a.hgt 0 0 0\n", "ground\nheightfield a.hgt 0 0 -1\n",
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

    // The pad engine cannot stand on it, and one that tried would see no ground.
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
    if ( checkBekker() )      return 1;
    if ( checkColumn() )      return 1;
    if ( checkJanosi() )      return 1;
    if ( checkHold() )        return 1;
    if ( checkChords() )      return 1;
    if ( checkCells() )       return 1;
    if ( checkEdges() )       return 1;
    if ( checkArm() )         return 1;
    if ( checkPushed() )      return 1;
    if ( checkPulled() )      return 1;
    if ( checkReturn() )      return 1;
    if ( checkSave() )        return 1;
    if ( checkEdits() )       return 1;
    if ( checkFiles() )       return 1;
    if ( argc > 1 && checkCourse( argv[1] ) ) return 1;
    printf( "soil_test: PASS\n" );
    return 0;
}
