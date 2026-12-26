// The engine's interface, used as an engine would: from C++, through
// track_engine.h and nothing else of this project.
//
//     engine_test.exe <model.mech> <courses folder> <path file> [path|stack|save|places|time]
//
// <path file> is what belt_sim leaves of this very run:
//
//     belt_sim_m113_ale.exe m113_ale.mech --ground loam.ground --drive 1500 --steer 3000 --time 3 --save-path <path file>
//
// build.bat runs both. A last word runs that part alone; 'time' wants the machine to
// itself. The gates:
//   - the same vehicle driven through the interface is where belt_sim had it, every
//     100th step, to the bit. The step here is a copy of that harness's, and this is
//     what lets it stand on that harness's checks of energy, ruts and pull;
//   - on rolling soil a step takes less time than it stands for, on average. The
//     worst step and the worst 60 Hz frame are printed;
//   - a run saved, restored and run again is the same run, to the last byte of the
//     whole state: with tiles being recycled, watched or not, by the same vehicle or
//     another. Damaged and foreign saves are refused and change nothing;
//   - an engine that draws only the tiles it is told have changed has the ground right;
//   - it can stand and drive far from the origin, high up, on a slope, any way round;
//   - terrain raised under it lifts it and no more, terrain that is missing is
//     reported, and a thread with too little stack is refused instead of dying.

#include <windows.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include "track_engine.h"

#define FAIL( ... ) do { printf( "engine_test: FAIL: " __VA_ARGS__ ); printf( "\n" ); return 1; } while ( 0 )

static std::string model, courses;
static char err[ 256 ];

struct Vehicle {                                 // closed when it goes out of sight
    TrackEngine *e;
    Vehicle( const char *ground, const TerrainSource *src = nullptr, int tiles = 0 ) {
        TrkConfig cf = {};
        cf.tiles = tiles;
        e = trkCreate( model.c_str(), ( courses + ground ).c_str(), src, &cf, err, sizeof err );
        if ( !e ) printf( "engine_test: %s\n", err );
    }
    ~Vehicle() { trkDestroy( e ); }
    operator TrackEngine *() const { return e; }
    TrkState state() const { TrkState s; trkGetState( e, &s ); return s; }
};

static double now() {
    LARGE_INTEGER t, f;
    QueryPerformanceCounter( &t );
    QueryPerformanceFrequency( &f );
    return 1e6 * (double)t.QuadPart / (double)f.QuadPart;
}

static std::vector<unsigned char> save( TrackEngine *e ) {
    std::vector<unsigned char> b( trkSave( e, nullptr, 0 ) );
    if ( trkSave( e, b.data(), b.size() ) != b.size() ) b.clear();
    return b;
}

// An engine's landscape: hills, wherever they are asked for, that can be raised or
// be missing.
struct Land {
    double z0 = 0, height = 0, raised = 0;
    bool   gone = false;
    int    mat = 0;                              // 0 is loam in loam.ground, any other rigid
    static constexpr double DX = 1.0;
    double at( double x, double y ) const { return z0 + height * sin( x / 7.0 ) * cos( y / 9.0 ) + raised; }
    static int posts( void *user, int i0, int j0, int ni, int nj, float *h, unsigned char *mat ) {
        const Land *l = (const Land *)user;
        if ( l->gone ) return 1;
        for ( int j = 0 ; j < nj ; j++ ) for ( int i = 0 ; i < ni ; i++ ) {
            h[ i + ni*j ] = (float)l->at( ( i0 + i ) * DX, ( j0 + j ) * DX );
            mat[ i + ni*j ] = (unsigned char)l->mat;
        }
        return 0;
    }
    TerrainSource source() { TerrainSource s = { this, 0, 0, DX, posts }; return s; }
};

// ---------------------------------------------------------------------------

static int checkPath( const char *path ) {
    Vehicle v( "loam.ground" );
    TrkControls c = {};
    if ( !v ) return 1;
    if ( trkStep( v, &c, 0.01 ) != -1 ) FAIL( "a vehicle that is nowhere was stepped" );
    if ( trkPlace( v, 0, 0, 0 ) ) FAIL( "%s", trkError( v ) );
    double pin[1][3];
    for ( int b = 0 ; b < 2 ; b++ ) {
        if ( trkBelt( v, b, pin, 1 ) < 2 ) FAIL( "belt %d has no points", b );
        c.torque[b] = 1500 + ( pin[0][1] < 0 ? 3000 : -3000 );
    }
    FILE *f = fopen( path, "r" );
    if ( !f ) FAIL( "cannot open %s", path );
    int at, n = 0, points = 0;
    double p[3];
    TrkState s = {};
    while ( fscanf( f, "%d %la %la %la", &at, p, p + 1, p + 2 ) == 4 ) {
        for ( ; n < at ; n++ ) if ( trkStep( v, &c, trkDt( v ) ) != 1 ) { fclose( f ); FAIL( "step %d: %s", n, trkError( v ) ); }
        s = v.state();
        for ( int k = 0 ; k < 3 ; k++ ) if ( s.hull.p[k] != p[k] ) { fclose( f ); FAIL( "after %d steps the hull is %.3g m from where belt_sim has it", n, s.hull.p[k] - p[k] ); }
        points++;
    }
    fclose( f );
    if ( points < 100 || fabs( s.hull.p[0] ) < 0.3 || fabs( s.hull.R[1][0] ) < 0.1 ) FAIL( "%d points, %.2f m on: not a test", points, s.hull.p[0] );
    printf( "engine_test: %d steps, turning on loam: the hull is where belt_sim has it, to the bit, at all %d points\n", n, points );
    return 0;
}

// ---------------------------------------------------------------------------

struct OnThread { TrackEngine *e; int answer; };
static DWORD WINAPI stepThere( void *p ) {
    OnThread *t = (OnThread *)p;
    TrkControls c = {};
    t->answer = trkStep( t->e, &c, 0.01 );
    return 0;
}

static int checkStack() {
    Vehicle v( "loam.ground" );
    if ( !v || trkPlace( v, 0, 0, 0 ) ) FAIL( "no vehicle" );
    const std::vector<unsigned char> before = save( v );
    for ( int mb = 1 ; mb <= 4 ; mb += 3 ) {
        OnThread t = { v, -2 };
        HANDLE h = CreateThread( nullptr, (SIZE_T)mb << 20, stepThere, &t, STACK_SIZE_PARAM_IS_A_RESERVATION, nullptr );
        if ( !h ) FAIL( "no thread" );
        WaitForSingleObject( h, INFINITE );
        CloseHandle( h );
        if ( mb == 1 && ( t.answer != -1 || save( v ) != before ) ) FAIL( "a thread with 1 MB of stack was let through" );
        if ( mb == 4 && t.answer < 50 ) FAIL( "a thread with 4 MB of stack was refused: %s", trkError( v ) );
    }
    printf( "engine_test: a thread with 1 MB of stack is refused, one with 4 MB is not\n" );
    return 0;
}

// ---------------------------------------------------------------------------

// The same 8 s three times over, from one save. What the steps themselves cost is
// the least of the three, step by step; what is above that is the machine's.
static int checkTime() {
    Vehicle v( "rolling_loam.ground" );
    if ( !v || trkPlace( v, 0, 0, 0 ) ) FAIL( "no vehicle" );
    const double dt = trkDt( v );
    const int n = (int)( 8.0 / dt ), frame = (int)ceil( 1 / 60.0 / dt );
    const std::vector<unsigned char> start = save( v );
    std::vector<double> least( n, 1e30 ), us( n );
    std::vector<unsigned char> end;
    double mean = 0, worst = 0, worstFrame = 0;
    for ( int run = 0 ; run < 3 ; run++ ) {
        TrkControls c = { { 2500, 2500 }, 0 };
        if ( trkRestore( v, start.data(), start.size() ) ) FAIL( "%s", trkError( v ) );
        double all = 0;
        for ( int k = 0 ; k < n ; k++ ) {
            const double t = now();
            if ( trkStep( v, &c, dt ) != 1 ) FAIL( "%s", trkError( v ) );
            us[k] = now() - t;
            all += us[k];
            least[k] = fmin( least[k], us[k] );
            worst = fmax( worst, us[k] );
        }
        mean = run ? fmin( mean, all / n ) : all / n;
        for ( int k = 0 ; k + frame <= n ; k += frame ) {
            double f = 0;
            for ( int i = 0 ; i < frame ; i++ ) f += us[ k+i ];
            worstFrame = fmax( worstFrame, f );
        }
        const std::vector<unsigned char> b = save( v );
        if ( run && b != end ) FAIL( "run %d of the same drive ended elsewhere", run );
        end = b;
    }
    int at = 0, over = 0;
    double ownFrame = 0;
    for ( int k = 0 ; k + frame <= n ; k += frame ) {
        double f = 0;
        for ( int i = 0 ; i < frame ; i++ ) f += least[ k+i ];
        ownFrame = fmax( ownFrame, f );
    }
    for ( int k = 0 ; k < n ; k++ ) { if ( least[k] > least[ at ] ) at = k; over += least[k] > 1e6 * dt; }
    const TrkState s = v.state();
    if ( s.hull.p[0] < 20 || s.lostTiles || s.noGround ) FAIL( "the vehicle got %.1f m, with %d cells of missing ground", s.hull.p[0], s.noGround );
    printf( "engine_test: %.0f m over rolling loam: %.1f us a step of %.1f us, %.2fx real time (best of 3 runs)\n", s.hull.p[0], mean, 1e6 * dt, 1e6 * dt / mean );
    printf( "engine_test: worst step %.0f us, by itself %.0f us (step %d; %d of %d take longer than they stand for); worst 60 Hz frame %.1f ms, by itself %.1f, of %.1f\n",
            worst, least[ at ], at, over, n, 1e-3 * worstFrame, 1e-3 * ownFrame, 1e3 * frame * dt );
    double t = now();
    const std::vector<unsigned char> b = save( v );
    const double tSave = now() - t;
    t = now();
    if ( trkRestore( v, b.data(), b.size() ) ) FAIL( "%s", trkError( v ) );
    printf( "engine_test: a save of it is %.1f MB, takes %.1f ms and %.1f ms to restore\n", b.size() / 1048576.0, 1e-3 * tSave, 1e-3 * ( now() - t ) );
    if ( !( mean < 1e6 * dt ) ) FAIL( "that is slower than real time" );
    return 0;
}

// ---------------------------------------------------------------------------

struct Drawn {                                   // the ground as an engine has drawn it
    std::map< std::pair<int,int>, std::vector<float> > rut;
    int told = 0;
    int update( TrackEngine *e ) {
        int t[4][2], n;
        static TrkTile tile;
        do {
            n = trkChangedTiles( e, t, 4 );
            for ( int i = 0 ; i < n ; i++, told++ ) {
                if ( trkReadTile( e, t[i][0], t[i][1], &tile ) ) return 1;
                rut[ { t[i][0], t[i][1] } ].assign( tile.rut, tile.rut + TRK_TILE * TRK_TILE );
            }
        } while ( n == 4 );
        return 0;
    }
    // Against every tile for 'r' tiles around, to what putting one away rounds.
    int wrong( TrackEngine *e, int r, double *deepest ) const {
        static TrkTile tile;
        int bad = 0;
        *deepest = 0;
        for ( int j = -r ; j <= r ; j++ ) for ( int i = -r ; i <= r ; i++ ) {
            if ( trkReadTile( e, i, j, &tile ) ) return 1;
            const auto d = rut.find( { i, j } );
            for ( int q = 0 ; q < TRK_TILE * TRK_TILE ; q++ ) {
                *deepest = fmax( *deepest, tile.rut[q] );
                bad += fabs( tile.rut[q] - ( d == rut.end() ? 0 : d->second[q] ) ) > 1.1e-5;
            }
        }
        return bad;
    }
};

static int drive( TrackEngine *e, double seconds, Drawn *d ) {
    TrkState s;
    trkGetState( e, &s );
    const double end = s.time + seconds;
    while ( s.time < end ) {
        TrkControls c = { { 2500 + 1500 * sin( 3 * s.time ), 2500 - 1500 * sin( 3 * s.time ) }, 0 };
        if ( trkStep( e, &c, 1 / 60.0 ) < 1 ) FAIL( "%s", trkError( e ) );
        if ( d && d->update( e ) ) FAIL( "%s", trkError( e ) );
        trkGetState( e, &s );
    }
    return 0;
}

static int checkSave() {
    const int TILES = 14;                        // barely what is under it, so tiles are recycled all the time
    Vehicle a( "rolling_loam.ground", nullptr, TILES ), b( "rolling_loam.ground", nullptr, TILES ), roomy( "rolling_loam.ground" ), sand( "sand.ground", nullptr, TILES );
    if ( !a || !b || !roomy || !sand ) return 1;
    if ( trkPlace( a, 0, 0, 0 ) || trkPlace( b, 5, 2, 1 ) || trkPlace( roomy, 0, 0, 0 ) || trkPlace( sand, 0, 0, 0 ) ) FAIL( "could not place them" );
    Drawn da, db;
    double deep;
    if ( drive( a, 3.0, &da ) || drive( b, 0.5, &db ) ) return 1;
    const std::vector<unsigned char> mid = save( a );
    if ( drive( a, 2.0, &da ) ) return 1;
    const std::vector<unsigned char> end = save( a );
    if ( da.wrong( a, 24, &deep ) || deep < 0.02 ) FAIL( "%d cells are not drawn as they are, ruts to %.3f m", da.wrong( a, 24, &deep ), deep );

    for ( int k = 0 ; k < 2 ; k++ ) {            // again by itself, unwatched; and by one that was somewhere else
        TrackEngine *e = k ? b : a;
        Drawn &d = k ? db : da;
        if ( trkRestore( e, mid.data(), mid.size() ) ) FAIL( "%s", trkError( e ) );
        if ( save( e ) != mid ) FAIL( "a restored vehicle does not save as it was" );
        if ( d.update( e ) || d.wrong( e, 24, &deep ) ) FAIL( "a restored ground is not drawn as it is" );
        if ( drive( e, 2.0, k ? &d : nullptr ) ) return 1;
        if ( save( e ) != end ) FAIL( "a run taken up from a save ended elsewhere" );
    }

    int refused = 0;
    for ( size_t cut = 0 ; cut < mid.size() ; cut += 1 + cut / 3 ) refused += trkRestore( a, mid.data(), cut ) == -1;
    std::vector<unsigned char> hurt = mid;
    for ( size_t at = 0 ; at < mid.size() ; at += 1 + at / 3 ) {
        hurt[ at ] ^= 0x10;
        if ( trkRestore( a, hurt.data(), hurt.size() ) != -1 ) FAIL( "a save with byte %zu wrong was accepted", at );
        hurt[ at ] = mid[ at ];
        refused++;
    }
    if ( save( a ) != end ) FAIL( "a refused save left its mark" );
    if ( trkRestore( roomy, mid.data(), mid.size() ) != -1 || trkRestore( sand, mid.data(), mid.size() ) != -1 ) FAIL( "a save of another vehicle was accepted" );
    printf( "engine_test: a run on %d tiles, saved and taken up again, ends on the same %.1f MB, by itself or by another; %d damaged saves refused; "
            "%d tiles drawn keep ruts to %.0f mm true\n", TILES, end.size() / 1048576.0, refused, da.told, 1e3 * deep );
    return 0;
}

// ---------------------------------------------------------------------------

// Parked for a while. The load is averaged over the second half, and so, if it is
// asked for, is the hull's place: it bobs on its suspension for some seconds.
static int settle( const Vehicle &v, double seconds, double *load, double *fastest, double *where = nullptr ) {
    TrkControls c = {};
    c.park = 1;
    double sum = 0, at[3] = { 0, 0, 0 };
    int n = 0;
    *fastest = 0;
    for ( int k = 0 ; k < (int)( 60 * seconds ) ; k++ ) {
        if ( trkStep( v, &c, 1 / 60.0 ) < 1 ) FAIL( "%s", trkError( v ) );
        const TrkState s = v.state();
        *fastest = fmax( *fastest, fabs( s.vel[2] ) );
        if ( k >= (int)( 60 * seconds ) / 2 ) { sum += s.load; for ( int i = 0 ; i < 3 ; i++ ) at[i] += s.hull.p[i]; n++; }
    }
    *load = sum / n;
    for ( int i = 0 ; where && i < 3 ; i++ ) where[i] = at[i] / n;
    return 0;
}

static int checkPlaces() {
    Land flat, hills;
    hills.height = 1.0;
    hills.z0 = 1500;
    const TerrainSource fs = flat.source(), hs = hills.source();
    Vehicle level( "loam.ground", &fs ), v( "loam.ground", &hs );
    if ( !level || !v ) return 1;
    double W, load, fast;
    if ( trkPlace( level, 0, 0, 0 ) || settle( level, 2.0, &W, &fast ) ) return 1;

    // Any heading, half a turn and more included: it points there, stands on the
    // slope and touches the ground.
    const double X = 8000.3, Y = -5000.7;
    for ( double yaw = -7 ; yaw < 7 ; yaw += 0.7853981633974483 ) {
        if ( trkPlace( v, X, Y, yaw ) ) FAIL( "%s", trkError( v ) );
        const TrkState s = v.state();
        double worst = fmax( fabs( s.hull.p[0] - X ), fabs( s.hull.p[1] - Y ) );
        worst = fmax( worst, fabs( remainder( atan2( s.hull.R[1][0], s.hull.R[0][0] ) - yaw, 6.283185307179586 ) ) );
        for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) {
            double d = 0;
            for ( int r = 0 ; r < 3 ; r++ ) d += s.hull.R[r][i] * s.hull.R[r][k];
            worst = fmax( worst, fabs( d - ( i == k ) ) );
        }
        double pins[ 256 ][3], low = 1e30;
        for ( int b = 0 ; b < s.belts ; b++ ) for ( int k = 0, n = trkBelt( v, b, pins, 256 ) ; k < n ; k++ )
            low = fmin( low, pins[k][2] - hills.at( pins[k][0], pins[k][1] ) );
        // The pads are 3 cm outside the pins; a posted hill is within a centimetre or so of a real one.
        if ( worst > 1e-9 || low < 0.0 || low > 0.08 ) FAIL( "placed at yaw %.2f it is off by %.3g, its lowest pin %.3f m over the ground", yaw, worst, low );
    }
    if ( trkPlace( v, X, Y, 2.5 ) ) FAIL( "%s", trkError( v ) );
    const TrkState s0 = v.state();
    double w0[3], w1[3];
    if ( settle( v, 2.0, &load, &fast, w0 ) || settle( v, 2.0, &load, &fast, w1 ) ) return 1;
    const TrkState s1 = v.state();
    const double creep = hypot( w1[0] - w0[0], w1[1] - w0[1] ) / 2.0;    // the means are 2 s apart
    const double moved = hypot( s1.hull.p[0] - s0.hull.p[0], s1.hull.p[1] - s0.hull.p[1] );
    const double grade = hypot( s0.hull.R[0][2], s0.hull.R[1][2] ) / s0.hull.R[2][2];
    if ( fabs( load / W - 1 ) > 0.01 || moved > 0.05 || creep > 2e-3 || grade < 0.03 )
        FAIL( "parked on a %.0f%% grade it moved %.3f m, creeps at %.1f mm/s and carries %.4f of its weight", 100 * grade, moved, 1e3 * creep, load / W );
    TrkControls c = { { 4000, 4000 }, 0 };
    for ( int k = 0 ; k < 120 ; k++ ) if ( trkStep( v, &c, 1 / 60.0 ) < 1 ) FAIL( "%s", trkError( v ) );
    const TrkState s2 = v.state();
    const double ahead = cos( 2.5 ) * ( s2.hull.p[0] - s1.hull.p[0] ) + sin( 2.5 ) * ( s2.hull.p[1] - s1.hull.p[1] );
    const double aside = cos( 2.5 ) * ( s2.hull.p[1] - s1.hull.p[1] ) - sin( 2.5 ) * ( s2.hull.p[0] - s1.hull.p[0] );
    if ( ahead < 0.5 || fabs( aside ) > 0.2 * ahead ) FAIL( "driven off it went %.2f m ahead and %.2f aside", ahead, aside );
    const double asked = 6.0;                    // 360 frames in all, less than a step short
    if ( !( s2.time <= asked + 1e-9 && s2.time > asked - trkDt( v ) ) ) FAIL( "after %.2f s of frames its clock says %.6f", asked, s2.time );
    printf( "engine_test: 9.4 km out and 1500 m up it stands on a %.0f%% grade (sat down %.0f mm along it, creeps at %.2f mm/s, load %.4f of the weight) and drives off the way it points\n",
            100 * grade, 1e3 * moved, 1e3 * creep, load / W );

    // The ground comes up 5 cm at once under one standing on the level. Rigid
    // ground lifts it that much. Soil is pressed down again, for the most part: it
    // is new depth of the same rut, and what bears a vehicle at 5 cm bears it there.
    double up[2];
    for ( int rigid = 0 ; rigid < 2 ; rigid++ ) {
        flat.mat = rigid ? 9 : 0;
        flat.raised = 0;
        if ( trkTerrainEdited( level, -100, -100, 100, 100, 1 ) || trkPlace( level, 0, 0, 0 ) || settle( level, 2.0, &load, &fast, w0 ) ) return 1;
        flat.raised = 0.05;
        if ( trkTerrainEdited( level, -100, -100, 100, 100, 0 ) || settle( level, 2.0, &load, &fast, w1 ) ) return 1;
        up[ rigid ] = w1[2] - w0[2];
        const double least = rigid ? 0.045 : 0.001, most = rigid ? 0.055 : 0.045;
        if ( up[ rigid ] < least || up[ rigid ] > most || fabs( load / W - 1 ) > 0.02 || fast > ( rigid ? 3.0 : 0.5 ) )
            FAIL( "%s ground raised 50 mm lifted it %.0f mm, at up to %.1f m/s, load %.3f", rigid ? "rigid" : "soft", 1e3 * up[ rigid ], fast, load / W );
    }
    // And goes missing: it falls, and says why.
    flat.gone = true;
    trkTerrainEdited( level, -100, -100, 100, 100, 0 );
    if ( trkStep( level, &c, 0.2 ) < 1 ) FAIL( "%s", trkError( level ) );
    const TrkState g1 = level.state();
    if ( !g1.noGround || g1.load != 0 || g1.vel[2] > -0.5 ) FAIL( "missing ground was not reported (%d cells) or still carries %.0f N", g1.noGround, g1.load );
    if ( trkPlace( level, 3, 0, 0 ) != -1 ) FAIL( "it was placed where there is no ground" );
    flat.gone = false;
    if ( trkPlace( level, 0, 0, 0 ) || settle( level, 1.5, &load, &fast ) ) FAIL( "%s", trkError( level ) );
    if ( fabs( load / W - 1 ) > 0.02 ) FAIL( "back on the ground it carries %.3f of its weight", load / W );
    printf( "engine_test: ground raised 50 mm under it lifts it %.0f mm if rigid, %.0f mm if loam; missing ground is reported, and asked for again\n", 1e3 * up[1], 1e3 * up[0] );
    return 0;
}

int main( int argc, char **argv ) {
    if ( argc < 4 ) { fprintf( stderr, "usage: engine_test <model.mech> <courses folder> <path file from belt_sim>\n" ); return 1; }
    model = argv[1];
    courses = std::string( argv[2] ) + "/";
    setvbuf( stdout, nullptr, _IONBF, 0 );
    const std::string only = argc > 4 ? argv[4] : "";
    const auto wanted = [&]( const char *part ) { return only.empty() || only == part; };
    if ( wanted( "path" )   && checkPath( argv[3] ) ) return 1;
    if ( wanted( "stack" )  && checkStack() )  return 1;
    if ( wanted( "save" )   && checkSave() )   return 1;
    if ( wanted( "places" ) && checkPlaces() ) return 1;
    if ( wanted( "time" )   && checkTime() )   return 1;
    printf( "engine_test: PASS\n" );
    return 0;
}
