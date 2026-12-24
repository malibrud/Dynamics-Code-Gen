#pragma once

// Planar ALE belt geometry, written ONCE and instantiated three ways:
//   double            the design pose and plain evaluation
//   Dual<...>         the numeric reference's exact derivatives (belt_ref.hpp)
//   Kx                the generator's symbolic expressions (gen_belt_kane.h)
// so the reference and the generated code integrate the same discrete belt by
// construction, and differ only in how they differentiate and assemble it --
// which is exactly the part the reference exists to check. The geometry
// itself is checked against trkBuildBelt and closed forms in belt_test.cpp.
//
// Everything is in the root frame's x-z plane. The path is traversed
// counter-clockwise in (x right, z up): along the lower run toward +x, up
// around end[1], back along the upper run, down around end[0].
//
// THE DISCRETE BELT IS THE SYSTEM. Each piece carries fixed Gauss-Legendre
// points; a point's mass element is W = weight * |dX/dxi| (times rho), and the
// belt's length is the sum of the W. Kinetic and potential energy are the same
// quadrature sums, and the equations of motion are derived from THOSE sums
// exactly, so the discrete belt conserves energy exactly rather than to the
// quadrature's accuracy -- what makes an energy-drift gate meaningful.
//
// Only + - * /, sqrt, sin, cos, atan2 appear on coordinate-dependent values
// (the set Kx supports); acos is atan2( sqrt( 1 - x^2 ), x ). No branch ever
// tests a coordinate-dependent value: angles are measured relative to design
// directions (angleNear) so atan2 never meets its cut, and each wrap's 2*pi
// count is frozen at the design pose by beltFinish().

#include <string.h>
#include "dual.hpp"
#include "../model/belt_desc.h"

#define BELT_MAX_PTS 160
#define BELT_MAX_PIECES ( BELT_MAX_NODES + 8 )

// A constant of scalar type S. Spelled out rather than S( v ) because Kx's
// only scalar constructor takes a NODE ID: the generator specializes this to
// kc( v ), and S( 0.5 ) would silently mean node 0.
template <class S> S bc( double v ) { return S( v ); }

template <class S> struct BV2 { S x, z; };

template <class S> BV2<S> bv( S x, S z ) { BV2<S> r; r.x = x; r.z = z; return r; }
template <class S> BV2<S> operator+( const BV2<S> &a, const BV2<S> &b ) { return bv<S>( a.x + b.x, a.z + b.z ); }
template <class S> BV2<S> operator-( const BV2<S> &a, const BV2<S> &b ) { return bv<S>( a.x - b.x, a.z - b.z ); }
// Scalar times vector, the scalar either S or a plain double.
template <class S, class F> BV2<S> operator*( F s, const BV2<S> &a ) { return bv<S>( s * a.x, s * a.z ); }
template <class S> S bnorm( const BV2<S> &a ) { return bsqrt( a.x * a.x + a.z * a.z ); }

template <class S> S bacos( S x ) { return batan2( bsqrt( 1.0 - x * x ), x ); }

// The angle of (dx, dz), continuous through any value within pi of 'ref': the
// vector is rotated by -ref first, so atan2 sees something near angle 0.
template <class S> S angleNear( S dx, S dz, double ref ) {
    double c = cos( ref ), s = sin( ref );
    return batan2( dz * c - dx * s, dx * c + dz * s ) + ref;
}

// Gauss-Legendre on [0, 1].
static const double kGl2x[ 2 ] = { 0.5 - 0.28867513459481287, 0.5 + 0.28867513459481287 };
static const double kGl2w[ 2 ] = { 0.5, 0.5 };
static const double kGl4x[ 4 ] = { 0.5 - 0.43056815579702629, 0.5 - 0.16999052179242813,
                                   0.5 + 0.16999052179242813, 0.5 + 0.43056815579702629 };
static const double kGl4w[ 4 ] = { 0.17392742256872692, 0.32607257743127308,
                                   0.32607257743127308, 0.17392742256872692 };

enum { BP_STRAIGHT, BP_ARC, BP_HERMITE };

template <class S>
struct BeltPiece {
    int   kind;
    BV2<S> a, b;          // straight: ends; Hermite: P0, P1
    BV2<S> m0, m1;        // Hermite end tangents (per unit xi)
    BV2<S> c;             // arc center
    double r;             // arc radius
    S     a0, sweep;      // arc: start angle and CCW sweep (> 0)
    S     len;            // piece length by this piece's own quadrature
};

// One quadrature point: Eulerian position, unit tangent, curvature dphi/dl,
// mass element per unit rho, and arc length from the material origin.
template <class S>
struct BeltPt {
    S x, z, tx, tz, kappa, W, ell;
    // Where it sits: its piece, and its parameter xi in [0, 1] along it, so
    // ell = pieceL0[ piece ] + xi * len[ piece ] exactly (see the note on ell
    // above beltPoints). The generator factors the belt's flow by piece on it.
    int piece;
    double xi;
};

template <class S>
struct BeltGeo {
    BV2<S> cen[ 2 ];          // end-roller centers
    BV2<S> node[ BELT_MAX_NODES ];
    BV2<S> tl, tr;            // lower-run tangent points on end[0] and end[1]
    // Hermite tangent at each node, per unit xi: hm0 for the span that starts
    // there, hm1 for the one that ends there. Different only where the two spans
    // are of different length.
    BV2<S> hm0[ BELT_MAX_NODES ], hm1[ BELT_MAX_NODES ];
    int npiece;
    BeltPiece<S> piece[ BELT_MAX_PIECES ];
    int lower0;               // index of the lower run's first piece (TL -> node 0)
    S pieceL0[ BELT_MAX_PIECES ];  // arc length from the origin to each piece's start
    int npt;
    BeltPt<S> pt[ BELT_MAX_PTS ];
    S P;                      // belt length
};

// The center of an end roller, in the root x-z plane, from the shape slots.
// Same composition as the tree: translate by 'tree' in the parent frame, then
// the joint -- a prismatic slides along its axis, a revolute turns the frame
// (ordinary right-handed R; see mech-joint conventions) for what follows.
template <class S>
BV2<S> beltCenter( const BeltEnd &e, const S *qs, double *yOut ) {
    S p[ 3 ] = { bc<S>( 0.0 ), bc<S>( 0.0 ), bc<S>( 0.0 ) };
    S R[ 3 ][ 3 ];
    for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) R[ i ][ k ] = bc<S>( i == k ? 1.0 : 0.0 );
    for ( int jn = 0 ; jn < e.nj ; jn++ ) {
        const BeltJoint &j = e.j[ jn ];
        for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) p[ i ] = p[ i ] + R[ i ][ k ] * j.tree[ k ];
        if ( j.slot < 0 ) continue;
        int ax = j.axis - 'x';
        if ( j.type == 'P' ) {
            for ( int i = 0 ; i < 3 ; i++ ) p[ i ] = p[ i ] + R[ i ][ ax ] * qs[ j.slot ];
        } else {
            S c = bcos( qs[ j.slot ] ), s = bsin( qs[ j.slot ] );
            S Rj[ 3 ][ 3 ];
            for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) Rj[ i ][ k ] = bc<S>( i == k ? 1.0 : 0.0 );
            int a1 = ( ax + 1 ) % 3, a2 = ( ax + 2 ) % 3;   // R about axis: a1 -> a2
            Rj[ a1 ][ a1 ] = c;  Rj[ a1 ][ a2 ] = -s;
            Rj[ a2 ][ a1 ] = s;  Rj[ a2 ][ a2 ] = c;
            S Rn[ 3 ][ 3 ];
            for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) {
                Rn[ i ][ k ] = bc<S>( 0.0 );
                for ( int m = 0 ; m < 3 ; m++ ) Rn[ i ][ k ] = Rn[ i ][ k ] + R[ i ][ m ] * Rj[ m ][ k ];
            }
            for ( int i = 0 ; i < 3 ; i++ ) for ( int k = 0 ; k < 3 ; k++ ) R[ i ][ k ] = Rn[ i ][ k ];
        }
    }
    if ( yOut ) *yOut = bval( p[ 1 ] );
    return bv<S>( p[ 0 ], p[ 2 ] );
}

template <class S>
static void beltAddStraight( BeltGeo<S> *g, BV2<S> a, BV2<S> b ) {
    BeltPiece<S> &p = g->piece[ g->npiece++ ];
    p.kind = BP_STRAIGHT;
    p.a = a;
    p.b = b;
    p.len = bnorm( b - a );
}

template <class S>
static void beltAddArc( BeltGeo<S> *g, BV2<S> c, double r, S a0, S sweep ) {
    BeltPiece<S> &p = g->piece[ g->npiece++ ];
    p.kind = BP_ARC;
    p.c = c;
    p.r = r;
    p.a0 = a0;
    p.sweep = sweep;
    p.len = sweep * r;
}

// Hermite basis at xi and its first two derivatives.
static void hermiteBasis( double t, double h[ 4 ], double d1[ 4 ], double d2[ 4 ] ) {
    double t2 = t * t, t3 = t2 * t;
    h[ 0 ] = 2 * t3 - 3 * t2 + 1;  h[ 1 ] = t3 - 2 * t2 + t;  h[ 2 ] = -2 * t3 + 3 * t2;  h[ 3 ] = t3 - t2;
    d1[ 0 ] = 6 * t2 - 6 * t;      d1[ 1 ] = 3 * t2 - 4 * t + 1;  d1[ 2 ] = -6 * t2 + 6 * t;  d1[ 3 ] = 3 * t2 - 2 * t;
    d2[ 0 ] = 12 * t - 6;          d2[ 1 ] = 6 * t - 4;      d2[ 2 ] = -12 * t + 6;     d2[ 3 ] = 6 * t - 2;
}

template <class S>
static BV2<S> hermiteAt( const BeltPiece<S> &p, const double h[ 4 ] ) {
    return bv<S>( p.a.x * h[ 0 ] + p.m0.x * h[ 1 ] + p.b.x * h[ 2 ] + p.m1.x * h[ 3 ],
                  p.a.z * h[ 0 ] + p.m0.z * h[ 1 ] + p.b.z * h[ 2 ] + p.m1.z * h[ 3 ] );
}

// |dX/dxi| of a Hermite piece at xi.
template <class S>
static S hermiteSpeed( const BeltPiece<S> &p, double t ) {
    double h[ 4 ], d1[ 4 ], d2[ 4 ];
    hermiteBasis( t, h, d1, d2 );
    return bnorm( hermiteAt( p, d1 ) );
}

template <class S>
static void beltAddHermite( BeltGeo<S> *g, BV2<S> p0, BV2<S> m0, BV2<S> p1, BV2<S> m1 ) {
    BeltPiece<S> &p = g->piece[ g->npiece++ ];
    p.kind = BP_HERMITE;
    p.a = p0;  p.m0 = m0;
    p.b = p1;  p.m1 = m1;
    p.len = bc<S>( 0.0 );
    for ( int k = 0 ; k < 2 ; k++ ) p.len = p.len + hermiteSpeed( p, kGl2x[ k ] ) * kGl2w[ k ];
}

// The path pieces in loop order from the material origin, and the shape
// quantities other consumers want (centers, nodes, tangent points). Angles
// that the design pose fixes the branch of come from 'd' (beltFinish).
template <class S>
void beltPath( const BeltDesc &d, const S *qs, BeltGeo<S> *g ) {
    g->npiece = 0;
    g->cen[ 0 ] = beltCenter( d.end[ 0 ], qs, nullptr );
    g->cen[ 1 ] = beltCenter( d.end[ 1 ], qs, nullptr );
    const double RL = d.end[ 0 ].r, RR = d.end[ 1 ].r;
    const BV2<S> CL = g->cen[ 0 ], CR = g->cen[ 1 ];
    const int n = d.n;
    for ( int k = 0 ; k < n ; k++ ) g->node[ k ] = bv<S>( bc<S>( d.xs[ k ] ), d.zbar[ k ] + qs[ d.wSlot0 + k ] );

    // Lower run leaves end[0] tangent toward node 0 (point-to-circle tangent,
    // the CCW side), and arrives on end[1] tangent from node n-1.
    BV2<S> D = g->node[ 0 ] - CL;
    S aLl = angleNear( D.x, D.z, d.refL ) - bacos( RL / bnorm( D ) );
    g->tl = CL + RL * bv<S>( bcos( aLl ), bsin( aLl ) );
    D = g->node[ n - 1 ] - CR;
    S aRa = angleNear( D.x, D.z, d.refR ) + bacos( RR / bnorm( D ) );
    g->tr = CR + RR * bv<S>( bcos( aRa ), bsin( aRa ) );

    // Upper run: the outer tangent from end[1] back to end[0] (trkWalkHull's
    // construction, outward normal at base - acos( (r_i - r_j)/D )).
    BV2<S> B = CL - CR;
    S nrm = angleNear( B.x, B.z, d.refBase ) - bacos( ( RR - RL ) / bnorm( B ) );
    BV2<S> ur = CR + RR * bv<S>( bcos( nrm ), bsin( nrm ) );
    BV2<S> ul = CL + RL * bv<S>( bcos( nrm ), bsin( nrm ) );

    // Hermite tangents: centered differences inside, and at the two end nodes
    // the direction of the adjoining straight span (so the curve is C1 there
    // too) scaled to the neighboring chord. Between spans of different length
    // the slope is the one the parabola through the three nodes has at the
    // middle one, times each span's own length: x stays linear in xi in every
    // interior span, and the slope is continuous.
    for ( int k = 1 ; k < n - 1 ; k++ ) {
        const double hl = d.xs[ k ] - d.xs[ k - 1 ], hr = d.xs[ k + 1 ] - d.xs[ k ];
        if ( fabs( hr - hl ) < 1e-9 ) {
            g->hm0[ k ] = g->hm1[ k ] = bc<S>( 0.5 ) * ( g->node[ k + 1 ] - g->node[ k - 1 ] );
        } else {
            const BV2<S> t = bc<S>( hl / ( hr * ( hl + hr ) ) ) * ( g->node[ k + 1 ] - g->node[ k ] )
                           + bc<S>( hr / ( hl * ( hl + hr ) ) ) * ( g->node[ k ] - g->node[ k - 1 ] );
            g->hm0[ k ] = bc<S>( hr ) * t;
            g->hm1[ k ] = bc<S>( hl ) * t;
        }
    }
    {
        BV2<S> e0 = g->node[ 0 ] - g->tl;
        BV2<S> e1 = g->tr - g->node[ n - 1 ];
        g->hm0[ 0 ]     = g->hm1[ 0 ]     = ( bnorm( g->node[ 1 ] - g->node[ 0 ] ) / bnorm( e0 ) ) * e0;
        g->hm0[ n - 1 ] = g->hm1[ n - 1 ] = ( bnorm( g->node[ n - 1 ] - g->node[ n - 2 ] ) / bnorm( e1 ) ) * e1;
    }

    const double twoPi = 2.0 * M_PI;
    // Lower run (TL -> nodes -> TR), as a block, since both orders use it.
    auto lower = [&]() {
        g->lower0 = g->npiece;
        beltAddStraight( g, g->tl, g->node[ 0 ] );
        for ( int k = 0 ; k < n - 1 ; k++ ) beltAddHermite( g, g->node[ k ], g->hm0[ k ], g->node[ k + 1 ], g->hm1[ k + 1 ] );
        beltAddStraight( g, g->node[ n - 1 ], g->tr );
    };
    if ( d.spr == 0 ) {
        // Sprocket is end[0]; its wrap runs nrm -> aLl, split at a0.
        beltAddArc( g, CL, RL, bc<S>( d.a0 ), aLl - d.a0 + twoPi * d.kSprA );
        lower();
        beltAddArc( g, CR, RR, aRa, nrm - aRa + twoPi * d.kR );
        beltAddStraight( g, ur, ul );
        beltAddArc( g, CL, RL, nrm, d.a0 - nrm + twoPi * d.kSprB );
    } else {
        // Sprocket is end[1]; its wrap runs aRa -> nrm, split at a0.
        beltAddArc( g, CR, RR, bc<S>( d.a0 ), nrm - d.a0 + twoPi * d.kSprA );
        beltAddStraight( g, ur, ul );
        beltAddArc( g, CL, RL, nrm, aLl - nrm + twoPi * d.kL );
        lower();
        beltAddArc( g, CR, RR, aRa, d.a0 - aRa + twoPi * d.kSprB );
    }
}

// The quadrature points of every piece, with their arc length from the
// origin, and the belt length P = sum of the mass elements.
//
// ell INSIDE A HERMITE SPAN is prefix + len * xi, proportional to the span
// parameter, rather than the integral of |dX/dxi| up to xi. ell enters only
// through the material's flow speed relative to the nodes, c = sdot - dl/dt,
// and the proportional form is exact wherever the span is uniformly
// parametrized -- which the centred Catmull-Rom tangents make nearly so, and
// straights and arcs are exactly. What it buys is locality: the integral form
// cost four square roots per point and carried their first and second
// derivatives through every shape coordinate, and made up three quarters of
// the generated bias. Any smooth ell leaves T a function of the state, so the
// discrete belt is still exactly conservative; only how the kinetic energy is
// distributed inside a span changes, by the span's non-uniformity.
template <class S>
void beltPoints( const BeltDesc &d, const S *qs, BeltGeo<S> *g ) {
    beltPath( d, qs, g );
    g->npt = 0;
    S prefix = bc<S>( 0.0 );
    for ( int pi = 0 ; pi < g->npiece ; pi++ ) {
        const BeltPiece<S> &p = g->piece[ pi ];
        g->pieceL0[ pi ] = prefix;
        if ( p.kind == BP_STRAIGHT ) {
            BV2<S> e = p.b - p.a;
            S len = p.len;
            S tx = e.x / len, tz = e.z / len;
            for ( int k = 0 ; k < 2 ; k++ ) {
                BeltPt<S> &q = g->pt[ g->npt++ ];
                q.x = p.a.x + e.x * kGl2x[ k ];
                q.z = p.a.z + e.z * kGl2x[ k ];
                q.tx = tx;
                q.tz = tz;
                q.kappa = bc<S>( 0.0 );
                q.W = len * kGl2w[ k ];
                q.ell = prefix + len * kGl2x[ k ];
                q.piece = pi;
                q.xi = kGl2x[ k ];
            }
        } else if ( p.kind == BP_ARC ) {
            for ( int k = 0 ; k < 4 ; k++ ) {
                BeltPt<S> &q = g->pt[ g->npt++ ];
                S a = p.a0 + p.sweep * kGl4x[ k ];
                S c = bcos( a ), s = bsin( a );
                q.x = p.c.x + p.r * c;
                q.z = p.c.z + p.r * s;
                q.tx = -s;
                q.tz = c;
                q.kappa = bc<S>( 1.0 / p.r );
                q.W = p.len * kGl4w[ k ];
                q.ell = prefix + p.len * kGl4x[ k ];
                q.piece = pi;
                q.xi = kGl4x[ k ];
            }
        } else {
            // TWO points per Hermite span, the same rule as its length above
            // (so the mass elements still sum to the belt's length exactly).
            // Exact for cubics, and the spans are near-straight; what four
            // bought was a finer split of the span's inertia, at twice the
            // generated work -- every point carries second derivatives of its
            // local geometry for the bias.
            for ( int k = 0 ; k < 2 ; k++ ) {
                double t = kGl2x[ k ];
                double h[ 4 ], d1[ 4 ], d2[ 4 ];
                hermiteBasis( t, h, d1, d2 );
                BV2<S> X = hermiteAt( p, h ), X1 = hermiteAt( p, d1 ), X2 = hermiteAt( p, d2 );
                S sp = bnorm( X1 );
                BeltPt<S> &q = g->pt[ g->npt++ ];
                q.x = X.x;
                q.z = X.z;
                q.tx = X1.x / sp;
                q.tz = X1.z / sp;
                q.kappa = ( X1.x * X2.z - X1.z * X2.x ) / ( sp * sp * sp );
                q.W = sp * kGl2w[ k ];
                // Arc length to this point, taken PROPORTIONAL to the span
                // parameter -- see the note on ell above beltPoints.
                q.ell = prefix + p.len * t;
                q.piece = pi;
                q.xi = t;
            }
        }
        prefix = prefix + p.len;
    }
    g->P = prefix;
}

// The bending energy of the lower run, 1/2 EI times the integral of curvature
// squared over its Hermite spans, by the belt's own quadrature points.
//
// WHAT IT STANDS FOR. A track has no springs in its pins. What a belt lacks is
// that a SHOE IS STRAIGHT from pin to pin: under a road wheel the ground is
// pressed by a plate a pitch long, where a belt with no stiffness folds round the
// wheel and presses with an edge. For a taut chain on an elastic bed, the mean
// over where the pins may be of how far a point load sinks is that of a beam in
// the same tension T, with EI = T P^2 / 9 as the pitch P gets short against the
// load's spread. On ground that yields, with P what it is, it is 1.3 to 1.5 times
// that; tools/track_strip.py finds it, by rolling the same wheels over a chain
// and over a beam, and it does not depend on the soil.
//
// Only the lower run between its end nodes: a chain costs nothing to wrap round
// a sprocket, and the straight end spans have no curvature.
template <class S>
S beltBendEnergy( const BeltDesc &d, const BeltGeo<S> &g ) {
    S U = bc<S>( 0.0 );
    if ( d.EI == 0.0 ) return U;
    for ( int k = 0 ; k < g.npt ; k++ ) {
        const BeltPt<S> &p = g.pt[ k ];
        if ( g.piece[ p.piece ].kind == BP_HERMITE ) U = U + 0.5 * d.EI * p.W * ( p.kappa * p.kappa );
    }
    return U;
}

// A contact station's Eulerian position on the lower run, by span parameter
// u in [-1, n] (belt_desc.h): -1..0 is the straight TL -> node 0, k..k+1 the
// Hermite span from node k, n-1..n the straight node n-1 -> TR. Needs only
// beltPath's shape data, not the quadrature.
template <class S>
BV2<S> beltStation( const BeltDesc &d, const BeltGeo<S> &g, double u ) {
    const int n = d.n;
    if ( u <= 0.0 ) {
        double t = u + 1.0;
        return g.tl + bc<S>( t ) * ( g.node[ 0 ] - g.tl );
    }
    if ( u >= n - 1 ) {
        double t = u - ( n - 1 );
        return g.node[ n - 1 ] + bc<S>( t ) * ( g.tr - g.node[ n - 1 ] );
    }
    int k = (int)u;
    double t = u - k;
    BeltPiece<S> p;
    p.a = g.node[ k ];  p.m0 = g.hm0[ k ];
    p.b = g.node[ k + 1 ];  p.m1 = g.hm1[ k + 1 ];
    double h[ 4 ], d1[ 4 ], d2[ 4 ];
    hermiteBasis( t, h, d1, d2 );
    return hermiteAt( p, h );
}

// A contact station as a full point: position, unit tangent, and arc length
// from the origin -- what its MATERIAL velocity needs, exactly as a
// quadrature point's does (kappa and W are left zero: a station carries no
// mass). Needs beltPoints' arc-length bookkeeping, not just beltPath's.
template <class S>
BeltPt<S> beltStationPt( const BeltDesc &d, const BeltGeo<S> &g, double u ) {
    const int n = d.n;
    int pi;
    double t;
    if ( u <= 0.0 )           { pi = g.lower0;     t = u + 1.0; }
    else if ( u >= n - 1 )    { pi = g.lower0 + n; t = u - ( n - 1 ); }
    else                      { int k = (int)u; pi = g.lower0 + 1 + k; t = u - k; }
    const BeltPiece<S> &p = g.piece[ pi ];
    BeltPt<S> q;
    q.piece = pi;
    q.xi = t;
    q.kappa = bc<S>( 0.0 );
    q.W = bc<S>( 0.0 );
    if ( p.kind == BP_STRAIGHT ) {
        BV2<S> e = p.b - p.a;
        q.x = p.a.x + e.x * t;
        q.z = p.a.z + e.z * t;
        q.tx = e.x / p.len;
        q.tz = e.z / p.len;
        q.ell = g.pieceL0[ pi ] + p.len * t;
    } else {
        double h[ 4 ], d1[ 4 ], d2[ 4 ];
        hermiteBasis( t, h, d1, d2 );
        BV2<S> X = hermiteAt( p, h ), X1 = hermiteAt( p, d1 );
        S sp = bnorm( X1 );
        q.x = X.x;
        q.z = X.z;
        q.tx = X1.x / sp;
        q.tz = X1.z / sp;
        q.ell = g.pieceL0[ pi ] + p.len * t;   // proportional, as in beltPoints
    }
    return q;
}

// Station s, whichever part of the belt it is on: a lower-run station from its
// span parameter, a wrap station as a point on its arc piece at its frozen
// parameter -- angle a0 + xi*sweep, which is exact on the circle even when the
// pose has carried xi a little past the piece's end, and ell = pieceL0 +
// xi*len exactly as at a quadrature point on that arc.
template <class S>
BeltPt<S> beltStationPtIdx( const BeltDesc &d, const BeltGeo<S> &g, int s ) {
    if ( d.staPiece[ s ] < 0 ) return beltStationPt( d, g, d.sta[ s ] );
    const int pi = d.staPiece[ s ];
    const double xi = d.staXi[ s ];
    const BeltPiece<S> &p = g.piece[ pi ];
    S a = p.a0 + p.sweep * xi;
    S c = bcos( a ), sn = bsin( a );
    BeltPt<S> q;
    q.x = p.c.x + p.r * c;
    q.z = p.c.z + p.r * sn;
    q.tx = -sn;
    q.tz = c;
    q.kappa = bc<S>( 0.0 );
    q.W = bc<S>( 0.0 );
    q.ell = g.pieceL0[ pi ] + p.len * xi;
    q.piece = pi;
    q.xi = xi;
    return q;
}

// The k that puts diff + 2*pi*k in (0, 2*pi).
static int beltWrapK( double diff ) {
    int k = 0;
    while ( diff + 2.0 * M_PI * k <= 0.0 ) k++;
    while ( diff + 2.0 * M_PI * k > 2.0 * M_PI ) k--;
    return k;
}

// Freezes the design-pose branch choices and the design length into 'd'.
// The material origin a0 is the middle of the sprocket's wrap at the design
// pose: inside the wrap with margin either way, and fixed to the root, so
// material crossing it moves at exactly the sprocket's surface speed.
static void beltFinish( BeltDesc *d ) {
    double qs[ BELT_MAX_SHAPE ];
    for ( int i = 0 ; i < d->nshape ; i++ ) qs[ i ] = d->shape0[ i ];
    double y0, y1;
    BV2<double> CL = beltCenter( d->end[ 0 ], qs, &y0 );
    BV2<double> CR = beltCenter( d->end[ 1 ], qs, &y1 );
    d->y = y0;
    const int n = d->n;
    BV2<double> N0 = bv<double>( d->xs[ 0 ], d->zbar[ 0 ] + qs[ d->wSlot0 ] );
    BV2<double> Nn = bv<double>( d->xs[ n - 1 ], d->zbar[ n - 1 ] + qs[ d->wSlot0 + n - 1 ] );
    d->refL = atan2( N0.z - CL.z, N0.x - CL.x );
    d->refR = atan2( Nn.z - CR.z, Nn.x - CR.x );
    d->refBase = atan2( CL.z - CR.z, CL.x - CR.x );

    // Raw design angles, the same formulas beltPath uses.
    double aLl = d->refL - acos( d->end[ 0 ].r / hypot( N0.x - CL.x, N0.z - CL.z ) );
    double aRa = d->refR + acos( d->end[ 1 ].r / hypot( Nn.x - CR.x, Nn.z - CR.z ) );
    double nrm = d->refBase - acos( ( d->end[ 1 ].r - d->end[ 0 ].r ) / hypot( CL.x - CR.x, CL.z - CR.z ) );
    d->kL = beltWrapK( aLl - nrm );
    d->kR = beltWrapK( nrm - aRa );
    double from, sweep;
    if ( d->spr == 0 ) { from = nrm; sweep = aLl - nrm + 2.0 * M_PI * d->kL; }
    else               { from = aRa; sweep = nrm - aRa + 2.0 * M_PI * d->kR; }
    d->a0 = from + 0.5 * sweep;
    if ( d->spr == 0 ) { d->kSprA = beltWrapK( aLl - d->a0 ); d->kSprB = beltWrapK( d->a0 - nrm ); }
    else               { d->kSprA = beltWrapK( nrm - d->a0 ); d->kSprB = beltWrapK( d->a0 - aRa ); }

    d->finished = 1;
    static BeltGeo<double> g;
    beltPoints( *d, qs, &g );
    d->L0 = g.P;

    // Wrap stations: the design angle each one sits at, evenly around its
    // end's wrap measured from the lower run, and the arc piece holding that
    // angle (the sprocket's wrap is two pieces, split at the material origin).
    double sweepEnd[ 2 ] = { aLl - nrm + 2.0 * M_PI * d->kL, nrm - aRa + 2.0 * M_PI * d->kR };
    for ( int s = 0 ; s < d->nsta ; s++ ) {
        double u = d->sta[ s ];
        d->staPiece[ s ] = -1;
        d->staXi[ s ] = 0.0;
        if ( u >= -1.0 && u <= n ) continue;
        int e = u < -1.0 ? 0 : 1;
        double f = e == 0 ? -1.0 - u : u - n;
        double target = e == 0 ? aLl - f * sweepEnd[ 0 ] : aRa + f * sweepEnd[ 1 ];
        for ( int pi = 0 ; pi < g.npiece && d->staPiece[ s ] < 0 ; pi++ ) {
            const BeltPiece<double> &p = g.piece[ pi ];
            if ( p.kind != BP_ARC || hypot( p.c.x - g.cen[ e ].x, p.c.z - g.cen[ e ].z ) > 1e-12 ) continue;
            // Angle past the piece's start, in [0, 2*pi) up to roundoff -- not
            // remainder()'s [-pi, pi], which on a wrap of exactly half a turn
            // (track_min_ale's idler) can put the far end at -pi and drop it.
            double th = target - p.a0;
            th -= 2.0 * M_PI * floor( ( th + 1e-9 ) / ( 2.0 * M_PI ) );
            if ( th > p.sweep + 1e-9 ) continue;
            d->staPiece[ s ] = pi;
            d->staXi[ s ] = th / p.sweep;
        }
    }
}
