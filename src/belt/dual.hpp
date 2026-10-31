#pragma once

// Forward-mode dual numbers, nestable: Dual<double> carries one directional
// derivative exactly, Dual<Dual<double>> a second. The numeric belt reference
// uses them in place of finite differences, so it can check the generated
// belt dynamics to roundoff rather than to a step-size-limited band.
//
// The b* functions (bsqrt, bsin, ...) are the one spelling the templated belt
// geometry uses, overloaded here for double and Dual and, in the generator,
// for Kx.

#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846   // MSVC hides it behind _USE_MATH_DEFINES
#endif

inline double bsqrt( double x )             { return sqrt( x ); }
inline double bsin( double x )              { return sin( x ); }
inline double bcos( double x )              { return cos( x ); }
inline double batan2( double y, double x )  { return atan2( y, x ); }
inline double bval( double x )              { return x; }

template <class T>
struct Dual {
    T v, d;
    Dual() : v( 0.0 ), d( 0.0 ) {}
    Dual( double c ) : v( c ), d( 0.0 ) {}
    Dual( const T &a, const T &b ) : v( a ), d( b ) {}
};

template <class T> Dual<T> operator+( const Dual<T> &a, const Dual<T> &b ) { return Dual<T>( a.v + b.v, a.d + b.d ); }
template <class T> Dual<T> operator-( const Dual<T> &a, const Dual<T> &b ) { return Dual<T>( a.v - b.v, a.d - b.d ); }
template <class T> Dual<T> operator-( const Dual<T> &a )                   { return Dual<T>( -a.v, -a.d ); }
template <class T> Dual<T> operator*( const Dual<T> &a, const Dual<T> &b ) { return Dual<T>( a.v * b.v, a.d * b.v + a.v * b.d ); }
template <class T> Dual<T> operator/( const Dual<T> &a, const Dual<T> &b ) {
    T q = a.v / b.v;
    return Dual<T>( q, ( a.d - q * b.d ) / b.v );
}
template <class T> Dual<T> operator+( const Dual<T> &a, double b ) { return Dual<T>( a.v + b, a.d ); }
template <class T> Dual<T> operator+( double a, const Dual<T> &b ) { return Dual<T>( a + b.v, b.d ); }
template <class T> Dual<T> operator-( const Dual<T> &a, double b ) { return Dual<T>( a.v - b, a.d ); }
template <class T> Dual<T> operator-( double a, const Dual<T> &b ) { return Dual<T>( a - b.v, -b.d ); }
template <class T> Dual<T> operator*( const Dual<T> &a, double b ) { return Dual<T>( a.v * b, a.d * b ); }
template <class T> Dual<T> operator*( double a, const Dual<T> &b ) { return Dual<T>( a * b.v, a * b.d ); }
template <class T> Dual<T> operator/( const Dual<T> &a, double b ) { return Dual<T>( a.v / b, a.d / b ); }
template <class T> Dual<T> operator/( double a, const Dual<T> &b ) { return Dual<T>( a, 0.0 ) / b; }
template <class T> Dual<T> &operator+=( Dual<T> &a, const Dual<T> &b ) { a = a + b; return a; }
template <class T> Dual<T> &operator-=( Dual<T> &a, const Dual<T> &b ) { a = a - b; return a; }

template <class T> Dual<T> bsqrt( const Dual<T> &a ) {
    T s = bsqrt( a.v );
    return Dual<T>( s, a.d / ( 2.0 * s ) );
}
template <class T> Dual<T> bsin( const Dual<T> &a ) { return Dual<T>( bsin( a.v ), bcos( a.v ) * a.d ); }
template <class T> Dual<T> bcos( const Dual<T> &a ) { return Dual<T>( bcos( a.v ), -( bsin( a.v ) * a.d ) ); }
template <class T> Dual<T> batan2( const Dual<T> &y, const Dual<T> &x ) {
    return Dual<T>( batan2( y.v, x.v ), ( x.v * y.d - y.v * x.d ) / ( x.v * x.v + y.v * y.v ) );
}
// The plain value at the bottom of any nesting, for asserts and printing.
template <class T> double bval( const Dual<T> &a ) { return bval( a.v ); }
