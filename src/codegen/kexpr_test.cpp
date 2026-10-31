// Unit tests for the Kane expression core (kexpr.h).
//
//     kexpr_test.exe <emit-check.c>
//
// Checks interning and the local simplifier, derivatives against hand-written
// closed forms (to 1e-13) and against central differences on random DAGs,
// substitution, and finally EMISSION: it writes <emit-check.c>, a standalone C
// program whose function body is exactly what KEmitter writes for a batch of
// random roots, with the values keval() expects baked in. build.bat compiles
// and runs that file, so what is tested is the emitted C as the compiler sees
// it, not a second interpretation of the DAG.

#include <stdio.h>
#include <stdlib.h>
#include <random>
#include "kexpr.h"

static int failures = 0;

#define CHECK( cond, ... ) do { if ( !( cond ) ) { printf( "FAIL %s:%d: ", __FILE__, __LINE__ ); printf( __VA_ARGS__ ); printf( "\n" ); failures++; } } while ( 0 )

static void testSimplify() {
    Kx x = ksym( "x" ), y = ksym( "y" );

    CHECK( ksym( "x" ) == x, "symbols intern" );
    CHECK( ksin( x ) + 1.0 == ksin( x ) + 1.0, "compound expressions intern" );
    CHECK( x * y == y * x, "commutative mul interns to one node" );
    CHECK( x + y == y + x, "commutative add interns to one node" );
    CHECK( x * 1.0 + 0.0 == x, "x*1 + 0 = x" );
    CHECK( kIsC( x - x, 0.0 ), "x - x = 0" );
    CHECK( kIsC( x * 0.0, 0.0 ), "x*0 = 0" );
    CHECK( -( -x ) == x, "--x = x" );
    CHECK( kIsC( kc( 2.0 ) * kc( 3.0 ), 6.0 ), "2*3 folds" );
    CHECK( x + x == 2.0 * x, "x + x = 2x" );
    CHECK( 2.0 * x + 3.0 * x == 5.0 * x, "2x + 3x = 5x" );
    CHECK( kIsC( 2.0 * x - 2.0 * x, 0.0 ), "2x - 2x = 0" );
    CHECK( ( -x ) * y == -( x * y ), "negation pulled out of a product" );
    CHECK( 2.0 * ( 3.0 * x ) == 6.0 * x, "constant chains fold" );
    CHECK( kIsC( x / x, 1.0 ), "x/x = 1" );
    CHECK( kcos( -x ) == kcos( x ), "cos is even" );
    CHECK( ksin( -x ) == -ksin( x ), "sin is odd" );
    CHECK( kc( -0.0 ) == kc( 0.0 ), "-0 interns with 0" );
    CHECK( kIsC( kdiff( ksin( y ), x ), 0.0 ), "derivative of an independent term is a structural zero" );

    KVec3 z;
    CHECK( z.isZero(), "default KVec3 is zero" );
    KLin<KVec3> lin;
    CHECK( lin.coef( 7 ).isZero(), "missing KLin coefficient reads zero" );
}

// Derivatives against closed forms written by hand.
static void testDiffAnalytic() {
    Kx x = ksym( "x" ), y = ksym( "y" );
    // f = sin(x) cos(y) / sqrt(x^2 + y^2 + 1) + atan2(y, x)
    Kx r = ksqrt( x * x + y * y + 1.0 );
    Kx f = ksin( x ) * kcos( y ) / r + katan2( y, x );
    Kx fx = kdiff( f, x ), fy = kdiff( f, y );

    std::mt19937_64 rng( 1 );
    std::uniform_real_distribution<double> U( -2.0, 2.0 );
    double worst = 0.0;
    for ( int t = 0 ; t < 200 ; t++ ) {
        double xv = U( rng ), yv = U( rng );
        unordered_map<string, double> env{ { "x", xv }, { "y", yv } };
        double R = sqrt( xv * xv + yv * yv + 1.0 );
        double ex = cos( xv ) * cos( yv ) / R - sin( xv ) * cos( yv ) * xv / ( R * R * R ) - yv / ( xv * xv + yv * yv );
        double ey = -sin( xv ) * sin( yv ) / R - sin( xv ) * cos( yv ) * yv / ( R * R * R ) + xv / ( xv * xv + yv * yv );
        double gx = keval( fx, env ), gy = keval( fy, env );
        worst = fmax( worst, fabs( gx - ex ) / ( 1.0 + fabs( ex ) ) );
        worst = fmax( worst, fabs( gy - ey ) / ( 1.0 + fabs( ey ) ) );
    }
    CHECK( worst < 1e-13, "analytic derivative mismatch %.3e", worst );
    printf( "kexpr: analytic derivatives, worst rel err %.2e over 200 points\n", worst );
}

// Random DAGs over three symbols. Domain-safe by construction: sqrt and the
// divisor only ever see (something)^2 + 1.
static Kx randomExpr( std::mt19937_64 &rng, vector<Kx> &pool, int ops ) {
    std::uniform_int_distribution<int> pick( 0, 7 );
    for ( int k = 0 ; k < ops ; k++ ) {
        std::uniform_int_distribution<size_t> any( 0, pool.size() - 1 );
        Kx a = pool[ any( rng ) ], b = pool[ any( rng ) ];
        Kx e;
        switch ( pick( rng ) ) {
            case 0: e = a + b; break;
            case 1: e = a - b; break;
            case 2: e = a * b; break;
            case 3: e = a / ( b * b + 1.0 ); break;
            case 4: e = ksin( a ); break;
            case 5: e = kcos( a ) * 0.5; break;
            case 6: e = ksqrt( a * a + 1.0 ); break;
            default: e = katan2( a, b * b + 1.0 ); break;
        }
        pool.push_back( e );
    }
    return pool.back();
}

// Derivatives of random DAGs against central differences, and substitution
// against direct evaluation.
static void testDiffRandom() {
    std::mt19937_64 rng( 2 );
    std::uniform_real_distribution<double> U( -1.5, 1.5 );
    Kx sx = ksym( "x" ), sy = ksym( "y" ), sz = ksym( "z" );
    double worstFd = 0.0, worstSubs = 0.0;
    for ( int t = 0 ; t < 100 ; t++ ) {
        vector<Kx> pool{ sx, sy, sz, kc( 0.7 ) };
        Kx f = randomExpr( rng, pool, 12 );
        Kx fx = kdiff( f, sx );
        double xv = U( rng ), yv = U( rng ), zv = U( rng );
        unordered_map<string, double> env{ { "x", xv }, { "y", yv }, { "z", zv } };
        const double h = 1e-5;
        auto at = [&]( double xx ) {
            unordered_map<string, double> e = env;
            e[ "x" ] = xx;
            return keval( f, e );
        };
        double fd = ( at( xv + h ) - at( xv - h ) ) / ( 2.0 * h );
        double an = keval( fx, env );
        worstFd = fmax( worstFd, fabs( an - fd ) / ( 1.0 + fabs( fd ) ) );

        // Substituting y := z^2 + x must agree with evaluating at that y.
        unordered_map<int, Kx> rep{ { sy.id, sz * sz + sx } };
        Kx g = ksubs( f, rep );
        unordered_map<string, double> e2 = env;
        e2[ "y" ] = zv * zv + xv;
        worstSubs = fmax( worstSubs, fabs( keval( g, env ) - keval( f, e2 ) ) );
    }
    CHECK( worstFd < 1e-7, "random-DAG derivative vs central difference %.3e", worstFd );
    CHECK( worstSubs < 1e-14, "substitution mismatch %.3e", worstSubs );
    printf( "kexpr: random DAGs, derivative vs FD worst %.2e, substitution worst %.2e\n", worstFd, worstSubs );

    // Substituting a constant folds through: d/dx (x*y) at y = 0 is a
    // structural zero, not a temp that happens to evaluate to zero.
    Kx d = kdiff( sx * sy, sx );
    CHECK( kIsC( ksubs( d, { { sy.id, kc( 0.0 ) } } ), 0.0 ), "constant substitution folds to a structural zero" );
}

// Writes a C program that recomputes a batch of random roots through emitted
// temps and compares each against keval's value.
static void writeEmitCheck( const char *path ) {
    FILE *f = fopen( path, "w" );
    if ( !f ) {
        printf( "FAIL cannot write %s\n", path );
        failures++;
        return;
    }
    prln_file = f;
    prln( "// Generated by kexpr_test.exe: emitted temps vs keval()." );
    prln( "#include <stdio.h>" );
    prln( "#include <math.h>" );
    prln( "int main( void ) {" );
    prln_indent_level = 1;

    std::mt19937_64 rng( 3 );
    Kx sx = ksym( "x" ), sy = ksym( "y" ), sz = ksym( "z" );
    unordered_map<string, double> env{ { "x", 0.31 }, { "y", -1.17 }, { "z", 0.83 } };
    prln( "double x = 0.31, y = -1.17, z = 0.83;" );
    prln( "int bad = 0;" );

    // One shared pool of building blocks, so later roots reuse earlier
    // subexpressions and the emitter's CSE is actually exercised.
    vector<Kx> pool{ sx, sy, sz, kc( 0.7 ), kc( -2.5 ) };
    KEmitter em( "t" );
    int nroots = 0;
    for ( int r = 0 ; r < 40 ; r++ ) {
        Kx root = randomExpr( rng, pool, 6 );
        Kx droot = kdiff( root, sy );
        for ( Kx e : { root, droot } ) {
            string s = em.emit( e );
            double expect = keval( e, env );
            prln( "if ( fabs( (%s) - (%.17e) ) > 1e-12 * ( 1.0 + fabs( %.17e ) ) ) { printf( \"root %d: got %%.17g, want %%.17g\\n\", (double)(%s), %.17e ); bad++; }",
                  s.c_str(), expect, expect, nroots, s.c_str(), expect );
            nroots++;
        }
    }
    prln( "printf( \"kexpr emit check: %d roots, %d temps, %%d mismatches\\n\", bad );", nroots, em.count );
    prln( "return bad ? 1 : 0;" );
    prln_indent_level = 0;
    prln( "}" );
    fclose( f );
}

int main( int argc, char **argv ) {
    testSimplify();
    testDiffAnalytic();
    testDiffRandom();
    if ( argc > 1 ) writeEmitCheck( argv[ 1 ] );
    printf( "kexpr: %d node(s) interned, %d failure(s)\n", (int)kpool.nodes.size(), failures );
    return failures ? 1 : 0;
}
