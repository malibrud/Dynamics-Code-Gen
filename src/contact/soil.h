// The soil column: what one cell of ground does to the track above it.
//
// Stages 2 to 4 of docs/soil-contact-plan.md: ground that is rigid or that
// yields, with Coulomb friction or Janosi-Hanamoto shear.
//
// Everything is PER UNIT OF HORIZONTAL AREA, so nothing here knows the cell's
// size. A column sees
//
//     z    how far the track's underside is below the undisturbed ground,
//          vertically (> 0)
//     s    how fast track material slides over the column, a 2-vector, per
//          unit of horizontal area too: 1/cos of the rate along a sloping face
//
// and answers with a pressure p and a shear stress t opposing s:
//
//     p = ku (z - zp) + cn ramp dz/dt,    held between 0 and the yield pressure
//     t = kt j + ct s,             |t| <= ( coh + mu p ) g
//
// j is the elastic part of the slip and g the share of its strength the soil has
// worked up to. On rigid ground g is 1 and coh 0: Coulomb friction that holds.
//
// SHEAR. Soil has to be sheared before it resists (Janosi and Hanamoto):
//
//     g = 1 - exp( -J / K ),      J = the slip that was not elastic, added up
//
// which is plasticity that hardens. The limit a step slides to is the one at the
// J that step ENDS with, so a steady slip follows the curve at any step size. J is
// a length of path, not a displacement: sheared back the other way, soil that has given up its structure resists in full at once. (A real one
// builds up again. Known limit, in the plan.) g goes back to zero when the
// column is let go of: it is a property of the block of soil the track is
// dragging, and only the rut is a property of the ground.
//
// LET GO OF MEANS PRESSED BY LESS THAN 'hold', not by nothing. A belt can hover
// within microns of its rut between two road wheels, and at p = 0 the ripple of
// passing cells decided whether the next wheel found the soil sheared or fresh:
// 2 kN of m113_ale's 15 on sand at 5% slip. SOIL_HOLD is a choice with no source,
// above that ripple (0.4 kPa for 10 um) and below what the wheels put down.
//
// YIELD. Pressed deeper than it has ever been, soil follows Bekker's curve
//
//     Y(z) = min( B z^n, ku z )
//
// and pressed less than that it unloads and reloads along the line of slope ku
// through the deepest point zm. That line meets p = 0 at zp = zm - Y(zm)/ku, the
// RUT: what is left when the track has gone. The cap ku z is there for n < 1,
// whose Bekker slope is infinite at the surface; no soil is stiffer going down
// than coming back up, or it would give energy away. (For n > 1 the slope grows
// with depth instead, and soilContactCheckModel bounds it.) B = 0 is ground that
// never yields, zp = 0: the rigid ground of stage 2.
//
// zm IS THE ONLY MEMORY, and that makes the books exact. The work the soil has
// swallowed for good is a function of it,
//
//     D(zm) = integral of Y from 0 to zm,  less the Y(zm)^2 / 2ku given back,
//
// whatever path led there, so what a run paid can be checked against what the
// ground shows.
//
// THE DAMPERS STAY INSIDE THE YIELD LIMITS. On top of the yield pressure, one
// would add tens of kPa as each road wheel presses in, as much as the soil
// itself. Clamped, soil going down pushes back with exactly Y, at any speed. The
// shear's gets only what room the spring leaves below the limit, and none once
// the column slides. Sharing the limit with the spring instead (as
// gndAnchorFriction does) makes a column that starts to slide carry its load on
// the damper first, for ct/kt or 8 ms: on a nose passing at 2 m/s, all of the
// little it is sheared, and gone again when the slip stops. It cost a nose going
// down into loam 60% of its pull.
//
// THE RATE OF z COMES FROM THE COLUMN'S OWN HISTORY, (z - zLast)/dt, not from
// the velocity of the material overhead. The two differ on a belt: material
// flowing over a bend moves up and down while the belt's shape, and so the
// column's sinkage, stands still, and a damper fed that velocity brakes the
// flow. The difference is also exact for the stepper this is used in (drift,
// force, kick, drift): successive force evaluations are exactly v dt apart,
// with v the very velocity the coming kick will be added to.
//
// PASSIVE, term by term, whatever z and s do:
//   normal  the line of slope ku is a spring; D never falls; and the damper's
//           share (p - pe) dz/dt >= 0, clamped or not: going down pe <= p, since
//           pe is itself within the yield pressure, and going up p <= pe.
//   shear   a backward-Euler return. Sliding, the loss is t.dj >= 0, since the
//           return puts the slider's step dj along t; holding, b ct |s|^2 with b
//           the share of the damper there is room for. This holds while p, and with it the limit, changes in any way: a limit
//           that drops below the bristle's load can only make it slide. It holds
//           whatever g does too, so hardening costs it nothing.

#pragma once
#include <math.h>
#include <string.h>

#define SOIL_HOLD 10e3       // Pa; see soilSetParams for what else limits it

typedef struct {
    double ku;               // normal stiffness, Pa/m
    double cn;               // normal damping, Pa.s/m
    double zRamp;            // depth over which it fades in
    double kt;               // shear stiffness, Pa/m
    double ct;               // shear damping, Pa.s/m, already implicit (see soilColumnParams)
    double mu;               // tan phi, on soil
    double dt;               // the caller's step; 0 = a fixed state: no rates, no slip
    double B, n;             // yield pressure B z^n, Pa; B = 0: never yields
    double zc;               // where the cap ku z ends (soilColumnYields)
    double d0;               // so that D is continuous there
    double coh, K;           // cohesion, Pa, and the shear displacement scale, m; K = 0: all of it at once
    double hold;             // elastic pressure at which it lets go of what it is dragged by, Pa
    int    keep;             // a study: what is let go of stays sheared
} SoilColumn;

// What a column remembers from the last step, while it stays loaded.
typedef struct {
    double z;
    double jx, jy;           // the bristle: elastic shear displacement
    double g;                // share of the shear strength worked up, 0 to 1
} SoilState;

// What it remembers for good. Zero is untouched ground.
typedef struct {
    double zm;               // deepest it has been pressed
    double zp;               // what is left of that unloaded: the rut's depth
    double d;                // D(zm), J/m^2
} SoilRut;

typedef struct {
    double p, pe;            // pressure, and its elastic part
    double t[2];             // shear stress on the GROUND (the track gets -t)
    double u;                // energy stored, J/m^2
    double loss;             // power lost to damping and friction, W/m^2, >= 0
    double sunk;             // work this step spent compacting it, J/m^2, >= 0
} SoilAnswer;

// Makes a column yield: B in Pa/m^n.
static void soilColumnYields( SoilColumn *c, double B, double n ) {
    c->B = B;
    c->n = n;
    c->zc = B > 0 && n < 1 ? pow( B / c->ku, 1.0 / ( 1.0 - n ) ) : 0;
    c->d0 = c->zc > 0 ? 0.5 * c->ku * c->zc * c->zc - B * pow( c->zc, n + 1 ) / ( n + 1 ) : 0;
}

// The state of soil pressed to zm and no deeper.
static SoilRut soilRutAt( const SoilColumn *c, double zm ) {
    SoilRut r = { zm, 0, 0 };
    if ( c->B > 0 && zm > c->zc ) {
        const double Y = c->B * pow( zm, c->n );
        r.zp = zm - Y / c->ku;
        r.d  = c->d0 + Y * zm / ( c->n + 1 ) - 0.5 * Y * Y / c->ku;
    }
    return r;
}

// Energy a column holds at sinkage z and bristle deflection j. Deeper than it
// has been, that includes the work of getting there, so the normal pressure is
// this function's slope at every depth.
static double soilColumnEnergy( const SoilColumn *c, const SoilRut *r, double z, double jx, double jy ) {
    double ze = z - r->zp, sunk = 0;
    if ( c->B > 0 && z > r->zm ) {
        const SoilRut q = soilRutAt( c, z );
        ze = z - q.zp;
        sunk = q.d - r->d;
    }
    if ( ze < 0 ) ze = 0;
    return sunk + 0.5 * c->ku * ze * ze + 0.5 * c->kt * ( jx * jx + jy * jy );
}

// One evaluation at z > 0. st is the state left by the last step and r the rut,
// both updated in place. For a column that was clear of the track then, st is
// { z, 0, 0, 0 }. 'face' is the cosine of the track's slope there: what turns s
// into distance sheared along the face, which is what J counts.
static void soilColumnStepOn( const SoilColumn *c, SoilState *st, SoilRut *r, double z, const double s[2], double face, SoilAnswer *a ) {
    const double zd = c->dt > 0 ? ( z - st->z ) / c->dt : 0;
    a->sunk = 0;
    if ( c->B > 0 && z > r->zm ) {
        const SoilRut q = soilRutAt( c, z );
        a->sunk = q.d - r->d;
        *r = q;
    }
    const double ze = z > r->zp ? z - r->zp : 0;
    const double ramp = ze < c->zRamp ? ze / c->zRamp : 1.0;
    a->pe = c->ku * ze;
    a->p  = a->pe + c->cn * ramp * zd;
    if ( a->p < 0 ) a->p = 0;                    // no sticky separation
    if ( c->B > 0 && a->p > c->ku * ( r->zm - r->zp ) ) a->p = c->ku * ( r->zm - r->zp );
    a->loss = ( a->p - a->pe ) * zd;
    st->z = z;

    // The spring first, and slide if it is over the limit.
    double j[2] = { st->jx + s[0] * c->dt, st->jy + s[1] * c->dt };
    if ( a->pe <= c->hold && !c->keep ) st->g = 0;     // let go of: the next pass starts over
    const double full = a->p > 0 ? c->coh + c->mu * a->p : 0;
    const double m = c->kt * sqrt( j[0]*j[0] + j[1]*j[1] );
    double lim = c->K > 0 ? full * st->g : full;
    double t[2] = { c->kt * j[0], c->kt * j[1] };
    if ( m > lim ) {
        // Radial return: the slider moves D along t, and |t| = m - kt D.
        if ( c->K > 0 && full > 0 ) {
            // m - kt D = full ( 1 - ( 1 - g ) exp( -D/K ) ). The limit is concave
            // in D, so its tangent at D = 0 gives a D that falls short, by some
            // ( D/K )^2, and one Newton step from there by the square of that:
            // 1e-7 of the strength with steps of K/12, for one exp.
            const double iK = face / c->K;
            double D = ( m - lim ) / ( c->kt + full * ( 1.0 - st->g ) * iK );
            double rest = ( 1.0 - st->g ) * exp( -D * iK );
            const double more = ( m - c->kt * D - full * ( 1.0 - rest ) ) / ( c->kt + full * rest * iK ), e = more * iK;
            D += more;
            rest *= 1.0 / ( 1.0 + e + 0.5 * e * e );     // exp( -e ), and in ( 0, 1 ]
            st->g = 1.0 - rest;
            lim = m - c->kt * D;
            if ( lim < 0 ) lim = 0;
        }
        const double r = lim / m;
        for ( int i = 0 ; i < 2 ; i++ ) {
            t[i] *= r;
            if ( c->dt > 0 ) a->loss += t[i] * ( 1.0 - r ) * j[i] / c->dt;
            j[i] *= r;
        }
    } else if ( c->dt > 0 && c->ct > 0 ) {
        // Then the damper, as much of it as there is room for: the most b in
        // [0, 1] with | kt j + b ct s | <= lim.
        const double d[2] = { c->ct * s[0], c->ct * s[1] };
        const double A = d[0]*d[0] + d[1]*d[1], B = t[0]*d[0] + t[1]*d[1], C = lim*lim - m*m;
        double b = 1.0;
        if ( A + 2.0 * B > C ) b = ( sqrt( B*B + A*C ) - B ) / A;
        if ( !( b > 0 ) ) b = 0;
        for ( int i = 0 ; i < 2 ; i++ ) {
            t[i] += b * d[i];
            a->loss += b * d[i] * s[i];
        }
    }
    st->jx = j[0];
    st->jy = j[1];
    a->t[0] = t[0];
    a->t[1] = t[1];
    a->u = 0.5 * c->ku * ze * ze + 0.5 * c->kt * ( j[0]*j[0] + j[1]*j[1] );
}

static void soilColumnStep( const SoilColumn *c, SoilState *st, SoilRut *r, double z, const double s[2], SoilAnswer *a ) {
    soilColumnStepOn( c, st, r, z, s, 1.0, a );
}
