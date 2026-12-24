#pragma once

// The numeric reference for the ALE belt's dynamics: what the generated belt
// code is checked against, the way src/validate's dense reference checks the
// generated tree.
//
// HOW THE EQUATIONS ARE DERIVED, and why not per-point Kane. The quadrature
// points are EULERIAN -- material flows through them and each one's mass
// element W changes with the shape -- so treating them as particles and
// summing -m v_r . a (Kane's generalized inertia force for fixed-mass points)
// is only an approximation to the discrete belt, and its error would show as
// an energy drift that no dt removes. Instead the equations are the exact
// Euler-Poincare-Lagrange equations of the discrete kinetic energy T(q, u):
//
//   hull twist nu (body frame):   d/dt( dT/dnu ) + nu x* dT/dnu        = Q_nu
//   shape coordinate q_j:         d/dt( dT/dqd_j ) - dT/dq_j            = Q_j
//   sprocket angle:               d/dt( dT/dthd )                       = Q_th
//
// T does not depend on the hull's pose (it is written in hull coordinates) or
// on the sprocket angle (the belt is uniform), which is what makes those two
// rows that simple. Kane's method enters through the velocities: each one is
// kept as a sum over the speeds, so M_rs = sum rho W v_r . v_s are partial
// velocities dotted -- the generator builds M exactly that way. With
// p = M u, the bias is
//
//   C = (dM/dt) u - dT/dq  +  [ nu x* (M u)_nu ; 0 ]  -  G
//
// so that M udot + C = applied generalized force.
//
// MATERIAL VELOCITY. A material point sits at arc length l = sigma + s(t)
// from the origin (fixed to the root on the sprocket's circle), where
// sdot = -R_spr * thetadot_spr is the sprocket's surface speed along the CCW
// path (sprocket revolute y: +theta turns x toward -z, i.e. clockwise in x-z).
// At a quadrature point xi on the current path, the material passing it moves
// relative to the root at
//
//   v_rel = dX/dt|xi + t * c,      c = sdot - dl/dt|xi
//
// the mesh velocity plus the flow along the tangent, and turns at
// -( dphi/dt|xi + c * kappa ) about y (phi measured x toward z is a rotation
// about -y). dX/dt|xi etc. are directional derivatives along the shape rates,
// which is what the inner Dual below computes.

#include "belt_geom.hpp"

#define BELT_MAX_LOC ( 7 + BELT_MAX_SHAPE )

// Local velocity layout for one belt: [ nu (6), sprocket rate, shape rates ].
static int beltNloc( const BeltDesc &d ) { return 7 + d.nshape; }

// Kinetic energy at shape qs (scalar type B, so callers can differentiate it
// in q) for local velocities u.
template <class B>
B beltKinetic( const BeltDesc &d, const B *qs, const double *u ) {
    typedef Dual<B> D;
    D qsd[ BELT_MAX_SHAPE ];
    for ( int i = 0 ; i < d.nshape ; i++ ) qsd[ i ] = D( qs[ i ], bc<B>( u[ 7 + i ] ) );
    static BeltGeo<D> g;
    beltPoints( d, qsd, &g );
    const double sdot = -d.end[ d.spr ].r * u[ 6 ];
    const double ry = d.y;
    B T = bc<B>( 0.0 );
    for ( int k = 0 ; k < g.npt ; k++ ) {
        const BeltPt<D> &p = g.pt[ k ];
        B tx = p.tx.v, tz = p.tz.v;
        B c = sdot - p.ell.d;
        B vx = p.x.d + tx * c;
        B vz = p.z.d + tz * c;
        B wrel = -( tx * p.tz.d - tz * p.tx.d + c * p.kappa.v );
        B rx = p.x.v, rz = p.z.v;
        // Root-frame velocity of the material: v + w x r + v_rel.
        B Vx = u[ 3 ] + ( u[ 1 ] * rz - u[ 2 ] * ry ) + vx;
        B Vy = u[ 4 ] + ( u[ 2 ] * rx - u[ 0 ] * rz );
        B Vz = u[ 5 ] + ( u[ 0 ] * ry - u[ 1 ] * rx ) + vz;
        B wy = u[ 1 ] + wrel;
        T = T + 0.5 * p.W.v * ( d.rho * ( Vx * Vx + Vy * Vy + Vz * Vz ) + d.jrho * wy * wy );
    }
    return T;
}

// Potential: bending energy (belt_geom.hpp), and gravity's
// V = -rho sum W g . (p + R r) = -rho sum W (g.p + gb.r) with gb = R^T g the
// gravity vector in hull coordinates.
template <class B>
B beltPotential( const BeltDesc &d, const B *qs, const double gb[ 3 ], double gp ) {
    static BeltGeo<B> g;
    beltPoints( d, qs, &g );
    B V = beltBendEnergy( d, g );
    for ( int k = 0 ; k < g.npt ; k++ ) {
        const BeltPt<B> &p = g.pt[ k ];
        V = V - d.rho * p.W * ( gp + gb[ 0 ] * p.x + gb[ 1 ] * d.y + gb[ 2 ] * p.z );
    }
    return V;
}

template <class B>
B beltLength( const BeltDesc &d, const B *qs ) {
    static BeltGeo<B> g;
    beltPoints( d, qs, &g );
    return g.P;
}

static void beltQuatToR( const double *Q, double R[ 3 ][ 3 ] ) {
    double w = Q[ 0 ], x = Q[ 1 ], y = Q[ 2 ], z = Q[ 3 ];
    double s = 1.0 / ( w * w + x * x + y * y + z * z );
    R[ 0 ][ 0 ] = 1 - 2 * s * ( y * y + z * z ); R[ 0 ][ 1 ] = 2 * s * ( x * y - w * z );     R[ 0 ][ 2 ] = 2 * s * ( x * z + w * y );
    R[ 1 ][ 0 ] = 2 * s * ( x * y + w * z );     R[ 1 ][ 1 ] = 1 - 2 * s * ( x * x + z * z ); R[ 1 ][ 2 ] = 2 * s * ( y * z - w * x );
    R[ 2 ][ 0 ] = 2 * s * ( x * z - w * y );     R[ 2 ][ 1 ] = 2 * s * ( y * z + w * x );     R[ 2 ][ 2 ] = 1 - 2 * s * ( x * x + y * y );
}

// A station's material, in hull coordinates: position, and velocity for the
// local speeds u. The velocity is linear in u, so with u = e_r it is the
// station's partial velocity v_r -- what maps a force on the station into
// generalized forces.
// mesh = true: the EULERIAN station's velocity instead, without the flow
// along the tangent -- what a conservative station force maps through.
static void beltStationKin( const BeltDesc &d, const double *qs, const double *u, int sta,
                            double r[ 3 ], double v[ 3 ], bool mesh = false ) {
    typedef Dual<double> D;
    D qsd[ BELT_MAX_SHAPE ];
    for ( int i = 0 ; i < d.nshape ; i++ ) qsd[ i ] = D( qs[ i ], u[ 7 + i ] );
    static BeltGeo<D> g;
    beltPoints( d, qsd, &g );
    BeltPt<D> p = beltStationPtIdx( d, g, sta );
    const double sdot = -d.end[ d.spr ].r * u[ 6 ];
    double c = mesh ? 0.0 : sdot - p.ell.d;
    r[ 0 ] = p.x.v;  r[ 1 ] = d.y;  r[ 2 ] = p.z.v;
    v[ 0 ] = u[ 3 ] + ( u[ 1 ] * r[ 2 ] - u[ 2 ] * r[ 1 ] ) + p.x.d + p.tx.v * c;
    v[ 1 ] = u[ 4 ] + ( u[ 2 ] * r[ 0 ] - u[ 0 ] * r[ 2 ] );
    v[ 2 ] = u[ 5 ] + ( u[ 0 ] * r[ 1 ] - u[ 1 ] * r[ 0 ] ) + p.z.d + p.tz.v * c;
}

struct BeltRef {
    int    nloc;
    int    vi[ BELT_MAX_LOC ];                // model v index of each local slot
    double M[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
    double C[ BELT_MAX_LOC ];                 // M udot + C = applied generalized force
    double G[ BELT_MAX_LOC ];                 // gravity's and bending's generalized force (inside C)
    double K[ BELT_MAX_LOC ];                 // dP/du: the length constraint's row
    double Kdot_u;                            // (dK/dt) . u
    double P;                                 // belt length
    double T, V;                              // energies, for tests
    double Ubend;                             // the part of V that is bending
    double Qsta[ BELT_MAX_LOC ];              // generalized force of the station forces
    double staPos[ 4 * BELT_MAX_NODES ][ 3 ]; // world position of each station's material
    double staVel[ 4 * BELT_MAX_NODES ][ 3 ]; // and its world velocity
};

// M by polarization: T is a homogeneous quadratic in u, so T(e_i + e_j) -
// T(e_i) - T(e_j) is M_ij exactly (to roundoff), no differencing involved.
template <class B>
static void beltMass( const BeltDesc &d, const B *qs, B M[ BELT_MAX_LOC ][ BELT_MAX_LOC ] ) {
    int n = beltNloc( d );
    double e[ BELT_MAX_LOC ] = { 0 };
    B Ti[ BELT_MAX_LOC ];
    for ( int i = 0 ; i < n ; i++ ) {
        e[ i ] = 1.0;
        Ti[ i ] = beltKinetic( d, qs, e );
        e[ i ] = 0.0;
        M[ i ][ i ] = 2.0 * Ti[ i ];
    }
    for ( int i = 0 ; i < n ; i++ ) for ( int j = i + 1 ; j < n ; j++ ) {
        e[ i ] = e[ j ] = 1.0;
        M[ i ][ j ] = M[ j ][ i ] = beltKinetic( d, qs, e ) - Ti[ i ] - Ti[ j ];
        e[ i ] = e[ j ] = 0.0;
    }
}

// Everything the generated belt code computes, from the full model state.
// fsta (may be NULL) holds two WORLD-frame forces per station, 6 doubles --
// the trailing fext slots of the generated function: a conservative force
// mapped through the station, then a dissipative one through the material
// (see gen_belt_kane.h for why they differ).
static void beltReference( const BeltDesc &d, const double *q, const double *qd, BeltRef *o,
                           const double *fsta = nullptr ) {
    const int n = beltNloc( d ), ns = d.nshape;
    o->nloc = n;
    for ( int i = 0 ; i < 6 ; i++ ) o->vi[ i ] = d.rootVi + i;
    o->vi[ 6 ] = d.sprVi;
    for ( int j = 0 ; j < ns ; j++ ) o->vi[ 7 + j ] = d.shapeVi[ j ];

    double qs[ BELT_MAX_SHAPE ], u[ BELT_MAX_LOC ];
    for ( int j = 0 ; j < ns ; j++ ) qs[ j ] = q[ d.shapeQi[ j ] ];
    for ( int i = 0 ; i < n ; i++ ) u[ i ] = qd[ o->vi[ i ] ];

    double R[ 3 ][ 3 ];
    beltQuatToR( q + d.rootQi, R );
    const double *pos = q + d.rootQi + 4;
    double gb[ 3 ], gp = 0.0;
    for ( int i = 0 ; i < 3 ; i++ ) {
        gb[ i ] = R[ 0 ][ i ] * d.g[ 0 ] + R[ 1 ][ i ] * d.g[ 1 ] + R[ 2 ][ i ] * d.g[ 2 ];
        gp += d.g[ i ] * pos[ i ];
    }

    // M, and dM/dt along the shape rates.
    static double M[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
    beltMass<double>( d, qs, M );
    static Dual<double> Md[ BELT_MAX_LOC ][ BELT_MAX_LOC ];
    Dual<double> qsD[ BELT_MAX_SHAPE ];
    for ( int j = 0 ; j < ns ; j++ ) qsD[ j ] = Dual<double>( qs[ j ], u[ 7 + j ] );
    beltMass<Dual<double>>( d, qsD, Md );

    double p[ BELT_MAX_LOC ] = { 0 }, Mdu[ BELT_MAX_LOC ] = { 0 };
    for ( int i = 0 ; i < n ; i++ ) for ( int k = 0 ; k < n ; k++ ) {
        o->M[ i ][ k ] = M[ i ][ k ];
        p[ i ]   += M[ i ][ k ] * u[ k ];
        Mdu[ i ] += Md[ i ][ k ].d * u[ k ];
    }

    // dT/dq_j, dV/dq_j, dP/dq_j: one exact directional derivative each.
    double dTdq[ BELT_MAX_SHAPE ], dVdq[ BELT_MAX_SHAPE ];
    for ( int j = 0 ; j < ns ; j++ ) {
        for ( int m = 0 ; m < ns ; m++ ) qsD[ m ] = Dual<double>( qs[ m ], m == j ? 1.0 : 0.0 );
        dTdq[ j ] = beltKinetic( d, qsD, u ).d;
        dVdq[ j ] = beltPotential( d, qsD, gb, gp ).d;
        o->K[ 7 + j ] = beltLength( d, qsD ).d;
    }
    for ( int i = 0 ; i < 7 ; i++ ) o->K[ i ] = 0.0;

    // (dK/dt) . u = qd^T (d2P/dq2) qd: a second directional derivative.
    Dual<Dual<double>> qsDD[ BELT_MAX_SHAPE ];
    for ( int j = 0 ; j < ns ; j++ ) qsDD[ j ] = Dual<Dual<double>>( Dual<double>( qs[ j ], u[ 7 + j ] ), Dual<double>( u[ 7 + j ], 0.0 ) );
    o->Kdot_u = beltLength( d, qsDD ).d.d;
    o->P = beltLength( d, qs );

    // Gravity: on the hull, the weight of every mass element and its moment
    // about the hull origin (body frame, [moment; force] as tau is); on a
    // shape coordinate, -dV/dq, which has bending in it too.
    for ( int i = 0 ; i < n ; i++ ) o->G[ i ] = 0.0;
    {
        static BeltGeo<double> g;
        beltPoints( d, qs, &g );
        o->Ubend = beltBendEnergy( d, g );
        for ( int k = 0 ; k < g.npt ; k++ ) {
            const BeltPt<double> &pt = g.pt[ k ];
            double m = d.rho * pt.W;
            double r[ 3 ] = { pt.x, d.y, pt.z };
            double f[ 3 ] = { m * gb[ 0 ], m * gb[ 1 ], m * gb[ 2 ] };
            o->G[ 0 ] += r[ 1 ] * f[ 2 ] - r[ 2 ] * f[ 1 ];
            o->G[ 1 ] += r[ 2 ] * f[ 0 ] - r[ 0 ] * f[ 2 ];
            o->G[ 2 ] += r[ 0 ] * f[ 1 ] - r[ 1 ] * f[ 0 ];
            o->G[ 3 ] += f[ 0 ];
            o->G[ 4 ] += f[ 1 ];
            o->G[ 5 ] += f[ 2 ];
        }
    }
    for ( int j = 0 ; j < ns ; j++ ) o->G[ 7 + j ] = -dVdq[ j ];

    // nu x* h, h = (M u) on the hull rows = [angular; linear] momentum.
    const double *w = u, *v = u + 3, *ha = p, *hl = p + 3;
    double cr[ 6 ] = {
        w[ 1 ] * ha[ 2 ] - w[ 2 ] * ha[ 1 ] + v[ 1 ] * hl[ 2 ] - v[ 2 ] * hl[ 1 ],
        w[ 2 ] * ha[ 0 ] - w[ 0 ] * ha[ 2 ] + v[ 2 ] * hl[ 0 ] - v[ 0 ] * hl[ 2 ],
        w[ 0 ] * ha[ 1 ] - w[ 1 ] * ha[ 0 ] + v[ 0 ] * hl[ 1 ] - v[ 1 ] * hl[ 0 ],
        w[ 1 ] * hl[ 2 ] - w[ 2 ] * hl[ 1 ],
        w[ 2 ] * hl[ 0 ] - w[ 0 ] * hl[ 2 ],
        w[ 0 ] * hl[ 1 ] - w[ 1 ] * hl[ 0 ],
    };
    for ( int i = 0 ; i < n ; i++ ) {
        o->C[ i ] = Mdu[ i ] - o->G[ i ];
        if ( i < 6 ) o->C[ i ] += cr[ i ];
        if ( i >= 7 ) o->C[ i ] -= dTdq[ i - 7 ];
    }

    double T = 0.0;
    for ( int i = 0 ; i < n ; i++ ) T += 0.5 * u[ i ] * p[ i ];
    o->T = T;
    o->V = beltPotential( d, qs, gb, gp );

    // Stations: world kinematics, and the generalized force of a world-frame
    // force on each, Q_r = v_r . (R^T f).
    for ( int i = 0 ; i < n ; i++ ) o->Qsta[ i ] = 0.0;
    for ( int s = 0 ; s < d.nsta ; s++ ) {
        double r[ 3 ], v[ 3 ];
        beltStationKin( d, qs, u, s, r, v );
        for ( int i = 0 ; i < 3 ; i++ ) {
            o->staPos[ s ][ i ] = pos[ i ] + R[ i ][ 0 ] * r[ 0 ] + R[ i ][ 1 ] * r[ 1 ] + R[ i ][ 2 ] * r[ 2 ];
            o->staVel[ s ][ i ] = R[ i ][ 0 ] * v[ 0 ] + R[ i ][ 1 ] * v[ 1 ] + R[ i ][ 2 ] * v[ 2 ];
        }
        if ( !fsta ) continue;
        for ( int half = 0 ; half < 2 ; half++ ) {
            const double *fw = fsta + 6 * s + 3 * half;
            double fb[ 3 ];
            for ( int i = 0 ; i < 3 ; i++ ) fb[ i ] = R[ 0 ][ i ] * fw[ 0 ] + R[ 1 ][ i ] * fw[ 1 ] + R[ 2 ][ i ] * fw[ 2 ];
            double e[ BELT_MAX_LOC ] = { 0 };
            for ( int k = 0 ; k < n ; k++ ) {
                e[ k ] = 1.0;
                beltStationKin( d, qs, e, s, r, v, half == 0 );
                e[ k ] = 0.0;
                o->Qsta[ k ] += v[ 0 ] * fb[ 0 ] + v[ 1 ] * fb[ 1 ] + v[ 2 ] * fb[ 2 ];
            }
        }
    }
}
