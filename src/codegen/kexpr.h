#pragma once

// Kane's-method expression core: a hash-consed expression DAG with symbolic
// differentiation, substitution, numeric evaluation, and emission as named C
// temps.
//
// WHY NOT symmath.h. The string algebra there is enough for Featherstone's
// recursions, which only ever multiply known quantities together. Kane's
// method needs three things strings cannot do: take a derivative (the
// convective and dM/dq terms of a belt's material acceleration), pull out the
// coefficient of a generalized speed (a partial velocity), and recognize that
// two routes to the same subexpression are the same subexpression. Here every
// node is interned, so structurally equal expressions are the same node id,
// and emitting a set of roots writes each shared subexpression exactly once --
// AutoSim's "introduced variables", for free.
//
// SIMPLIFICATION is deliberately local: constant folding, the 0/1 identities,
// x + -x = 0, c1*x + c2*x = (c1 + c2)*x, and canonical operand order for the
// commutative ops (so a*b and b*a intern to one node). That is what keeps the
// derivative of a quadrature-weighted kinetic energy from swelling into zero
// terms; anything stronger belongs to the compiler.
//
// Expressions live in one global pool (the generator is single-threaded, and
// prln_file is global for the same reason). A Kx is just a node id.

#include <string>
#include <vector>
#include <unordered_map>
#include <format>
#include <math.h>
#include <string.h>
#include <assert.h>
#include "symmath.h"
#include "prln.h"

using namespace std;

enum KOp : uint8_t { K_CONST, K_SYM, K_ADD, K_MUL, K_NEG, K_DIV, K_SIN, K_COS, K_SQRT, K_ATAN2 };

struct KNode {
    KOp    op;
    double c;        // K_CONST value
    string name;     // K_SYM: the C identifier it stands for
    int    a, b;     // operands (-1 when unused)
};

struct KPool {
    vector<KNode> nodes;
    unordered_map<string, int> intern;
};
static KPool kpool;

static int kZeroId();

// A default-constructed Kx is the constant 0, so KVec3/KLin coefficients that
// were never assigned read as structural zeros.
struct Kx {
    int id;
    Kx() : id( kZeroId() ) {}
    explicit Kx( int i ) : id( i ) {}
    const KNode &n() const { return kpool.nodes[ id ]; }
    bool operator==( const Kx &o ) const { return id == o.id; }
    bool operator!=( const Kx &o ) const { return id != o.id; }
};

static int kMake( KOp op, double c, const string &name, int a, int b ) {
    uint64_t bits;
    memcpy( &bits, &c, sizeof bits );
    string key = format( "{}|{}|{}|{}|{}", (int)op, bits, name, a, b );
    auto it = kpool.intern.find( key );
    if ( it != kpool.intern.end() ) return it->second;
    int id = (int)kpool.nodes.size();
    kpool.nodes.push_back( KNode{ op, c, name, a, b } );
    kpool.intern.emplace( std::move( key ), id );
    return id;
}

static Kx kc( double v ) {
    if ( v == 0.0 ) v = 0.0;   // -0.0 interns with 0.0
    return Kx( kMake( K_CONST, v, "", -1, -1 ) );
}
static int kZeroId() {
    static int z = kMake( K_CONST, 0.0, "", -1, -1 );
    return z;
}
static Kx ksym( const string &name ) { return Kx( kMake( K_SYM, 0.0, name, -1, -1 ) ); }

static bool kIsC( Kx x )               { return x.n().op == K_CONST; }
static bool kIsC( Kx x, double v )     { return x.n().op == K_CONST && x.n().c == v; }
static double kCv( Kx x )              { return x.n().c; }

Kx operator-( Kx a );
Kx operator*( Kx a, Kx b );

// Splits x into (constant coefficient, remaining factor): 3*y -> (3, y),
// -y -> (-1, y), y -> (1, y). Lets addition merge like terms.
static void kSplitCoef( Kx x, double &coef, Kx &rest ) {
    const KNode &n = x.n();
    if ( n.op == K_MUL && kpool.nodes[ n.a ].op == K_CONST ) { coef = kpool.nodes[ n.a ].c; rest = Kx( n.b ); return; }
    if ( n.op == K_NEG ) {
        kSplitCoef( Kx( n.a ), coef, rest );
        coef = -coef;
        return;
    }
    coef = 1.0;
    rest = x;
}

Kx operator+( Kx a, Kx b ) {
    if ( kIsC( a ) && kIsC( b ) ) return kc( kCv( a ) + kCv( b ) );
    if ( kIsC( a, 0.0 ) ) return b;
    if ( kIsC( b, 0.0 ) ) return a;
    double ca, cb;
    Kx ra, rb;
    kSplitCoef( a, ca, ra );
    kSplitCoef( b, cb, rb );
    if ( ra == rb && !kIsC( ra ) ) return kc( ca + cb ) * ra;
    if ( a.id > b.id ) swap( a, b );
    return Kx( kMake( K_ADD, 0.0, "", a.id, b.id ) );
}

Kx operator-( Kx a ) {
    const KNode &n = a.n();
    if ( n.op == K_CONST ) return kc( -n.c );
    if ( n.op == K_NEG )   return Kx( n.a );
    if ( n.op == K_MUL && kpool.nodes[ n.a ].op == K_CONST ) {
        // Copy before kc() can grow the pool and invalidate n.
        double c = kpool.nodes[ n.a ].c;
        Kx rest( n.b );
        return kc( -c ) * rest;
    }
    return Kx( kMake( K_NEG, 0.0, "", a.id, -1 ) );
}

Kx operator-( Kx a, Kx b ) { return a + ( -b ); }

Kx operator*( Kx a, Kx b ) {
    if ( kIsC( a ) && kIsC( b ) ) return kc( kCv( a ) * kCv( b ) );
    if ( kIsC( a, 0.0 ) || kIsC( b, 0.0 ) ) return kc( 0.0 );
    if ( kIsC( a, 1.0 ) ) return b;
    if ( kIsC( b, 1.0 ) ) return a;
    if ( kIsC( a, -1.0 ) ) return -b;
    if ( kIsC( b, -1.0 ) ) return -a;
    // Pull negations out, so -x*y and x*-y are one node under a K_NEG.
    if ( a.n().op == K_NEG ) return -( Kx( a.n().a ) * b );
    if ( b.n().op == K_NEG ) return -( a * Kx( b.n().a ) );
    // Constants go first, and a constant times (constant * x) folds.
    if ( kIsC( b ) ) swap( a, b );
    if ( kIsC( a ) ) {
        const KNode &nb = b.n();
        if ( nb.op == K_MUL && kpool.nodes[ nb.a ].op == K_CONST ) {
            double c = kCv( a ) * kpool.nodes[ nb.a ].c;
            Kx rest( nb.b );
            return kc( c ) * rest;
        }
        return Kx( kMake( K_MUL, 0.0, "", a.id, b.id ) );
    }
    if ( a.id > b.id ) swap( a, b );
    return Kx( kMake( K_MUL, 0.0, "", a.id, b.id ) );
}

Kx operator/( Kx a, Kx b ) {
    assert( !kIsC( b, 0.0 ) );
    if ( kIsC( a ) && kIsC( b ) ) return kc( kCv( a ) / kCv( b ) );
    if ( kIsC( a, 0.0 ) ) return kc( 0.0 );
    if ( kIsC( b, 1.0 ) ) return a;
    if ( kIsC( b, -1.0 ) ) return -a;
    if ( a == b ) return kc( 1.0 );
    if ( a.n().op == K_NEG ) return -( Kx( a.n().a ) / b );
    if ( b.n().op == K_NEG ) return -( a / Kx( b.n().a ) );
    return Kx( kMake( K_DIV, 0.0, "", a.id, b.id ) );
}

Kx operator+( Kx a, double b ) { return a + kc( b ); }
Kx operator+( double a, Kx b ) { return kc( a ) + b; }
Kx operator-( Kx a, double b ) { return a - kc( b ); }
Kx operator-( double a, Kx b ) { return kc( a ) - b; }
Kx operator*( Kx a, double b ) { return a * kc( b ); }
Kx operator*( double a, Kx b ) { return kc( a ) * b; }
Kx operator/( Kx a, double b ) { return a / kc( b ); }
Kx operator/( double a, Kx b ) { return kc( a ) / b; }
Kx &operator+=( Kx &a, Kx b ) { a = a + b; return a; }
Kx &operator-=( Kx &a, Kx b ) { a = a - b; return a; }
Kx &operator*=( Kx &a, Kx b ) { a = a * b; return a; }

static Kx ksin( Kx a ) {
    if ( kIsC( a ) ) return kc( sin( kCv( a ) ) );
    if ( a.n().op == K_NEG ) return -ksin( Kx( a.n().a ) );
    return Kx( kMake( K_SIN, 0.0, "", a.id, -1 ) );
}
static Kx kcos( Kx a ) {
    if ( kIsC( a ) ) return kc( cos( kCv( a ) ) );
    if ( a.n().op == K_NEG ) return kcos( Kx( a.n().a ) );
    return Kx( kMake( K_COS, 0.0, "", a.id, -1 ) );
}
static Kx ksqrt( Kx a ) {
    if ( kIsC( a ) ) return kc( sqrt( kCv( a ) ) );
    return Kx( kMake( K_SQRT, 0.0, "", a.id, -1 ) );
}
static Kx katan2( Kx y, Kx x ) {
    if ( kIsC( y ) && kIsC( x ) ) return kc( atan2( kCv( y ), kCv( x ) ) );
    return Kx( kMake( K_ATAN2, 0.0, "", y.id, x.id ) );
}

// ---------------------------------------------------------------------------
// Differentiation, substitution, evaluation. Each walks the DAG once with a
// memo keyed by node id, so shared subexpressions cost one visit -- without
// the memo a derivative of a deep DAG is exponential in its depth.
// ---------------------------------------------------------------------------

static Kx kDiffRec( Kx e, int sym, unordered_map<int, Kx> &memo ) {
    auto it = memo.find( e.id );
    if ( it != memo.end() ) return it->second;
    const KNode n = e.n();   // copy: the pool may grow under us
    Kx a = Kx( n.a >= 0 ? n.a : kZeroId() ), b = Kx( n.b >= 0 ? n.b : kZeroId() );
    Kx d;
    switch ( n.op ) {
        case K_CONST: d = kc( 0.0 ); break;
        case K_SYM:   d = kc( e.id == sym ? 1.0 : 0.0 ); break;
        case K_ADD:   d = kDiffRec( a, sym, memo ) + kDiffRec( b, sym, memo ); break;
        case K_MUL:   d = kDiffRec( a, sym, memo ) * b + a * kDiffRec( b, sym, memo ); break;
        case K_NEG:   d = -kDiffRec( a, sym, memo ); break;
        case K_DIV:   d = ( kDiffRec( a, sym, memo ) - e * kDiffRec( b, sym, memo ) ) / b; break;
        case K_SIN:   d = kcos( a ) * kDiffRec( a, sym, memo ); break;
        case K_COS:   d = -( ksin( a ) * kDiffRec( a, sym, memo ) ); break;
        case K_SQRT:  d = kDiffRec( a, sym, memo ) / ( 2.0 * e ); break;
        case K_ATAN2: {
            // d atan2(y, x) = (x dy - y dx) / (x^2 + y^2)
            Kx dy = kDiffRec( a, sym, memo ), dx = kDiffRec( b, sym, memo );
            d = ( b * dy - a * dx ) / ( a * a + b * b );
            break;
        }
    }
    memo.emplace( e.id, d );
    return d;
}

// d e / d s, where s must be a symbol.
static Kx kdiff( Kx e, Kx s ) {
    assert( s.n().op == K_SYM );
    unordered_map<int, Kx> memo;
    return kDiffRec( e, s.id, memo );
}

static Kx kSubsRec( Kx e, const unordered_map<int, Kx> &rep, unordered_map<int, Kx> &memo ) {
    auto it = memo.find( e.id );
    if ( it != memo.end() ) return it->second;
    const KNode n = e.n();
    Kx r;
    switch ( n.op ) {
        case K_CONST: r = e; break;
        case K_SYM: {
            auto f = rep.find( e.id );
            r = f == rep.end() ? e : f->second;
            break;
        }
        case K_ADD:   r = kSubsRec( Kx( n.a ), rep, memo ) + kSubsRec( Kx( n.b ), rep, memo ); break;
        case K_MUL:   r = kSubsRec( Kx( n.a ), rep, memo ) * kSubsRec( Kx( n.b ), rep, memo ); break;
        case K_NEG:   r = -kSubsRec( Kx( n.a ), rep, memo ); break;
        case K_DIV:   r = kSubsRec( Kx( n.a ), rep, memo ) / kSubsRec( Kx( n.b ), rep, memo ); break;
        case K_SIN:   r = ksin( kSubsRec( Kx( n.a ), rep, memo ) ); break;
        case K_COS:   r = kcos( kSubsRec( Kx( n.a ), rep, memo ) ); break;
        case K_SQRT:  r = ksqrt( kSubsRec( Kx( n.a ), rep, memo ) ); break;
        case K_ATAN2: r = katan2( kSubsRec( Kx( n.a ), rep, memo ), kSubsRec( Kx( n.b ), rep, memo ) ); break;
    }
    memo.emplace( e.id, r );
    return r;
}

// Replaces symbols by expressions (rebuilt through the simplifying
// constructors, so substituting a constant folds everything downstream).
// Keys are symbol node ids.
static Kx ksubs( Kx e, const unordered_map<int, Kx> &rep ) {
    unordered_map<int, Kx> memo;
    return kSubsRec( e, rep, memo );
}

static double kEvalRec( Kx e, const unordered_map<string, double> &env, unordered_map<int, double> &memo ) {
    auto it = memo.find( e.id );
    if ( it != memo.end() ) return it->second;
    const KNode &n = e.n();
    double v = 0.0;
    switch ( n.op ) {
        case K_CONST: v = n.c; break;
        case K_SYM: {
            auto f = env.find( n.name );
            assert( f != env.end() && "kEval: unbound symbol" );
            v = f->second;
            break;
        }
        case K_ADD:   v = kEvalRec( Kx( n.a ), env, memo ) + kEvalRec( Kx( n.b ), env, memo ); break;
        case K_MUL:   v = kEvalRec( Kx( n.a ), env, memo ) * kEvalRec( Kx( n.b ), env, memo ); break;
        case K_NEG:   v = -kEvalRec( Kx( n.a ), env, memo ); break;
        case K_DIV:   v = kEvalRec( Kx( n.a ), env, memo ) / kEvalRec( Kx( n.b ), env, memo ); break;
        case K_SIN:   v = sin( kEvalRec( Kx( n.a ), env, memo ) ); break;
        case K_COS:   v = cos( kEvalRec( Kx( n.a ), env, memo ) ); break;
        case K_SQRT:  v = sqrt( kEvalRec( Kx( n.a ), env, memo ) ); break;
        case K_ATAN2: v = atan2( kEvalRec( Kx( n.a ), env, memo ), kEvalRec( Kx( n.b ), env, memo ) ); break;
    }
    memo.emplace( e.id, v );
    return v;
}

static double keval( Kx e, const unordered_map<string, double> &env ) {
    unordered_map<int, double> memo;
    return kEvalRec( e, env, memo );
}

// ---------------------------------------------------------------------------
// Emission. A KEmitter owns one C scope: every non-leaf node it is asked for
// becomes `double <prefix><k> = ...;`, written once, after its operands. Asking
// for a node again -- from another root, or from inside another expression --
// returns the same temp name, which is the common-subexpression elimination.
// Leaves (constants, symbols) are written inline, as Svec::emit() does for 0
// and 1, so they never cost a temp.
// ---------------------------------------------------------------------------

struct KEmitter {
    string prefix;
    unordered_map<int, string> done;
    int count = 0;

    explicit KEmitter( string p ) : prefix( std::move( p ) ) {}

    // An operand as it should appear inside a product or quotient: a leading
    // minus (a negative literal) is parenthesized so "a*-2" never appears.
    string operand( Kx x ) {
        string s = emit( x );
        return s[ 0 ] == '-' ? "(" + s + ")" : s;
    }

    string emit( Kx x ) {
        const KNode &n = x.n();
        if ( n.op == K_CONST ) return numStr( n.c );
        if ( n.op == K_SYM )   return n.name;
        auto it = done.find( x.id );
        if ( it != done.end() ) return it->second;

        // Operands first, so they are declared before this temp uses them.
        // Copy the fields: emitting operands may grow nothing, but be safe.
        KOp op = n.op;
        int a = n.a, b = n.b;
        string rhs;
        switch ( op ) {
            case K_ADD: {
                // x + -y is written x - y without spending a temp on -y
                // (unless -y is wanted elsewhere, when emit() makes one).
                Kx ka( a ), kb( b );
                if ( ka.n().op == K_NEG && kb.n().op != K_NEG ) swap( ka, kb );
                string sa = emit( ka );
                if ( kb.n().op == K_NEG ) {
                    rhs = format( "{} - {}", sa, operand( Kx( kb.n().a ) ) );
                } else {
                    string sb = emit( kb );
                    rhs = sb[ 0 ] == '-' ? format( "{} - {}", sa, sb.substr( 1 ) ) : format( "{} + {}", sa, sb );
                }
                break;
            }
            case K_MUL:   rhs = format( "{}*{}", operand( Kx( a ) ), operand( Kx( b ) ) ); break;
            case K_NEG:   rhs = format( "-{}", operand( Kx( a ) ) ); break;
            case K_DIV:   rhs = format( "{}/{}", operand( Kx( a ) ), operand( Kx( b ) ) ); break;
            case K_SIN:   rhs = format( "sin( {} )", emit( Kx( a ) ) ); break;
            case K_COS:   rhs = format( "cos( {} )", emit( Kx( a ) ) ); break;
            case K_SQRT:  rhs = format( "sqrt( {} )", emit( Kx( a ) ) ); break;
            case K_ATAN2: rhs = format( "atan2( {}, {} )", emit( Kx( a ) ), emit( Kx( b ) ) ); break;
            default: assert( false );
        }
        string name = format( "{}{}", prefix, count++ );
        prln( "double %s = %s;", name.c_str(), rhs.c_str() );
        done.emplace( x.id, name );
        return name;
    }
};

// ---------------------------------------------------------------------------
// Vectors and linear forms.
// ---------------------------------------------------------------------------

struct KVec3 {
    Kx v[ 3 ];
    KVec3() { v[ 0 ] = v[ 1 ] = v[ 2 ] = kc( 0.0 ); }
    KVec3( Kx x, Kx y, Kx z ) { v[ 0 ] = x; v[ 1 ] = y; v[ 2 ] = z; }
    Kx &operator[]( int i ) { return v[ i ]; }
    Kx operator[]( int i ) const { return v[ i ]; }
    bool isZero() const { return kIsC( v[ 0 ], 0.0 ) && kIsC( v[ 1 ], 0.0 ) && kIsC( v[ 2 ], 0.0 ); }
};

KVec3 operator+( const KVec3 &a, const KVec3 &b ) { return KVec3( a[0] + b[0], a[1] + b[1], a[2] + b[2] ); }
KVec3 operator-( const KVec3 &a, const KVec3 &b ) { return KVec3( a[0] - b[0], a[1] - b[1], a[2] - b[2] ); }
KVec3 operator-( const KVec3 &a )                  { return KVec3( -a[0], -a[1], -a[2] ); }
KVec3 operator*( Kx s, const KVec3 &a )            { return KVec3( s * a[0], s * a[1], s * a[2] ); }
KVec3 operator*( const KVec3 &a, Kx s )            { return s * a; }
KVec3 operator*( double s, const KVec3 &a )        { return kc( s ) * a; }
static Kx kdot( const KVec3 &a, const KVec3 &b )   { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static KVec3 kcross( const KVec3 &a, const KVec3 &b ) {
    return KVec3( a[1] * b[2] - a[2] * b[1],
                  a[2] * b[0] - a[0] * b[2],
                  a[0] * b[1] - a[1] * b[0] );
}
static KVec3 kdiff( const KVec3 &e, Kx s ) { return KVec3( kdiff( e[0], s ), kdiff( e[1], s ), kdiff( e[2], s ) ); }
static KVec3 ksubs( const KVec3 &e, const unordered_map<int, Kx> &rep ) {
    return KVec3( ksubs( e[0], rep ), ksubs( e[1], rep ), ksubs( e[2], rep ) );
}

// A quantity linear in the generalized speeds: sum_r coef[r]*u_r + rest. This
// is Sayers' representation of a velocity: kept in this form from the start,
// its PARTIAL VELOCITIES are simply the coefficients and never have to be
// extracted from an expanded expression. Speed indices are velocity-coordinate
// indices (the same r that indexes H and tau). T is Kx or KVec3.
template <class T>
struct KLin {
    vector<pair<int, T>> terms;   // (r, coefficient), at most one entry per r
    T rest{};                     // the part not multiplied by any speed

    T coef( int r ) const {
        for ( auto &t : terms ) if ( t.first == r ) return t.second;
        return T{};
    }
    void add( int r, const T &c ) {
        for ( auto &t : terms ) if ( t.first == r ) { t.second = t.second + c; return; }
        terms.push_back( { r, c } );
    }
};

template <class T>
KLin<T> operator+( const KLin<T> &a, const KLin<T> &b ) {
    KLin<T> s = a;
    for ( auto &t : b.terms ) s.add( t.first, t.second );
    s.rest = a.rest + b.rest;
    return s;
}
