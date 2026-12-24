// Ground contact: a body's contact points against the terrain.
//
// Sibling of track_contact.h and the same kind of thing -- a caller-side force
// producer that reads a state, sums external spatial forces into fext, and
// returns. The generated dynamics is unchanged and never learns that contact
// exists. A step with both engines is
//
//     denseKinematics ( mdl, q, qd, X, v );
//     memset( fext, 0, ... );
//     trackContactFext ( mdl, tprm, X, v, fext );   // shoes vs rollers
//     groundContactFext( mdl, gprm, X, v, fext );   // shoes vs terrain
//     fwd_dyn_crba( q, qd, tau, fext, act, qdd );
//
// The penalty-not-constraints argument is exactly the one in track_contact.h
// and is not repeated here. The stateless one is, by default, too -- but
// stateless friction cannot hold a parked vehicle, so this law also has an
// ANCHORED mode with per-corner state (see gndAnchorFriction), selected by the
// caller handing it somewhere to keep that state.
//
// DELIBERATELY INDEPENDENT OF track_contact.h. The two laws share a damping
// formula and a regularized-Coulomb expression and nothing else -- the gate,
// the polar coordinates and the tooth potential have no counterpart here -- so
// factoring out a common header would deduplicate about four lines while
// destroying the property that a mistake in one cannot be present in the other.
// That two-independent-routes discipline is the same reason dense.h reimplements
// CRBA and gen_elems.h derives TSDA forces by a different route than the
// reference does.
//
// THE ONE STRUCTURAL DIFFERENCE from track contact: the ground is not a body.
// Every track contact is internal, so its wrenches sum to zero and the harness
// checks exactly that. Ground reactions have nowhere to go, so they are
// EXTERNAL: the total is nonzero by design, momentum is no longer conserved,
// and both harnesses had to change shape to match. See the notes in
// src/contact/main.c and src/sim/main.c.
//
// THE LAW. For a contact point at world p with world material velocity u,
// against a terrain of signed distance d(p) and unit outward normal n = grad d
// (see terrain.h for why an exact distance is what makes this conservative):
//
//     g  = -d(p)                               > 0 = penetrating
//     gd = -n.u                                = d(g)/dt, exactly
//     s  = kn*g + c*ramp(g)*gd,  clamped >= 0
//     F  = s * n                               elastic part is exactly -grad U
//     U  = 1/2 * kn * g^2
//
// Three properties fall out rather than having to be arranged:
//
//   - EXACTLY CONSERVATIVE on arbitrary terrain, vertical faces and overhangs
//     included, by the gradient identity in terrain.h. No planarity
//     assumption anywhere.
//   - EXACTLY PASSIVE. power = F.u = -s*gd = -kn*g*gd - c*ramp*gd^2. The first
//     term is -dU/dt; the second is <= 0 unconditionally, whatever the terrain
//     does. The clamp can only zero the whole thing.
//   - NO ENGAGEMENT GATE, no polar coordinates, no atan2, no branch cut. The
//     gate in track_contact.h exists because the tooth and lateral terms are
//     gated potentials; nothing here is gated, and the one-sided g > 0 test is
//     the whole activation logic.
//
// Unlike the sprocket there is no tooth term to double-count, so friction runs
// on every ground point -- it IS the tractive force, which is the point.
//
// WHERE THE POINTS ARE: A GRID OVER THE PAD, WEIGHTED. A pad used to be its
// four corners. That is exact for a flat pad on a plane, where the pressure
// under it is linear and the corners integrate it, and blind to anything
// narrower than the pad: a step's lip under the MIDDLE of a pad touches no
// corner, so it produced no force at all and the pad sank onto it unopposed.
// The pad is now sampled on an nx x ny grid, ends included, and each sample
// carries a trapezoid-rule weight w (gndPadSample). Weights sum to 4 per pad,
// so 'kn' keeps its meaning -- stiffness per corner-equivalent -- and a pad's
// total stiffness, damping and friction impulse mass are the same at ANY grid.
// The default 2 x 2 is the corners with w = 1, bitwise the old law.
//
// That makes the pad a quadrature of an elastic foundation, p = k_area*g over
// its face, rather than four springs. A finer grid does not stiffen anything;
// it resolves a feature down to about its own spacing. Below that a feature
// is still felt, but lumpily, as it passes between samples -- which the
// sampling check in src/contact/main.c measures rather than hides.

#pragma once
#include <math.h>
#include <string.h>
#include "../model/kinematics.h"
#include "terrain.h"

// ANCHORED FRICTION STATE, one slot per (shoe body, pad sample). Caller-owned
// and caller-zeroed; see the note above gndAnchorFriction for the law. Keyed by
// BODY index rather than (track, shoe) because the body index is already unique
// and already in hand everywhere a pad sample is. ~460 KB, so callers keep it
// static (the stack note on groundContactFromState applies).
typedef struct {
    double a[3];      // anchor, world: where the sample stuck
    double n[3];      // terrain unit normal AT the anchor; the spring's plane
    int    on;        // 0 = no anchor (sample clear of the ground)
} GndAnchor;

typedef struct {
    GndAnchor pt[ MODEL_MAX_BODIES ][ MODEL_MAX_PAD_SAMPLES ];
} GroundAnchors;

typedef struct {
    // Damping fraction, applied against mEff below rather than against a single
    // body's mass. See the sizing note in groundContactDefaults -- this is the
    // one place the ground law must NOT copy the track law.
    double zeta;

    // Global stiffness scale, for ramped settling. Multiplies kn but not mu,
    // since friction is proportional to the normal load and is already scaled
    // through it. Same contract as TrackContactParams::gain.
    double gain;

    // Effective supported mass per contact point, for the damping derivation.
    double mEff;

    // Depth over which normal damping fades in, killing the force
    // discontinuity at first touch and sticky separation.
    double gRamp;

    // Regularization speed for Coulomb friction. Under the regularized law
    // also the creep rate of a parked vehicle, and -- see
    // groundContactStabilityStep -- the quantity that used to set the usable
    // step size on its own. The anchored law does not read it.
    double vEps;

    // The caller's step, for SEMI-IMPLICIT FRICTION. Zero means the plain
    // explicit law, which is what every fixed-state test wants. See the note
    // above gndFricScale.
    double dt;

    // Mass the friction impulse at ONE contact point actually accelerates.
    //
    // THIS IS NOT mEff ABOVE, and the two must not be confused. mEff is the
    // SUPPORTED mass, M_total/n_loaded, which sizes the normal damper so the
    // vehicle heave mode gets the declared zeta -- it is deliberately much
    // larger than any one body. What the friction impulse accelerates is the
    // local body's share: a shoe over its four pad corner-equivalents. Using
    // the supported mass here would under-limit the impulse and forfeit exactly
    // the stability guarantee the implicit form exists to provide.
    //
    // mEff, mImpulse and kn are all PER CORNER-EQUIVALENT. A pad sample of
    // weight w gets w times each, which scales every damper and friction
    // impulse by exactly w as well (c = 2*zeta*sqrt(k*m) is linear when k and
    // m scale together), so the weighting changes nothing but resolution.
    double mImpulse;

    // FRICTION LAW. NULL selects regularized Coulomb, which is stateless and
    // creeps; non-NULL selects the anchored (elastoplastic brush) law, which
    // holds, and these are its per-corner anchors -- mutated by every
    // groundContactFext call, so a stepper must make exactly one per step.
    // A pointer in a const params struct still points at writable state, which
    // is the point: the law's parameters are fixed, its history is not.
    GroundAnchors *anchors;

    // Anchor spring stiffness as a fraction of kn. At 1 the tangential and
    // normal periods match, so the step chosen for the normal spring resolves
    // this one too; above 1 the accuracy step shrinks with it.
    double ktFrac;

    int enableFriction;
} GroundContactParams;

// How many contact points are expected to be carrying the model, as opposed to
// how many it declares. A closed band only ever touches the ground along its
// lower run; a quarter of the perimeter is the conservative end of that (see
// the sizing note in groundContactDefaults, which explains why conservative
// means FEWER points here).
static int groundLoadedEstimate( const Model *mdl ) {
    int n = mdl->ground.npoint / 4;
    return n > 0 ? n : mdl->ground.npoint;
}

static void groundContactDefaults( const Model *mdl, GroundContactParams *p ) {
    memset( p, 0, sizeof *p );
    p->zeta  = 0.3;
    p->gain  = 1.0;
    p->gRamp = 1.0e-3;
    p->vEps  = 1.0e-2;
    p->ktFrac = 1.0;
    p->anchors = NULL;                           // regularized unless asked
    p->enableFriction = 1;

    // THE EFFECTIVE MASS, and why it is not the shoe mass.
    //
    // track_contact.h derives c = 2*zeta*sqrt(k*m) with m = the shoe mass, which
    // is right there: a shoe really does bounce against a roller on its own.
    // Copying that here would be wrong, because what rests on the ground is the
    // VEHICLE, not a shoe. On m113 the mode in question is 11325 kg on a few
    // hundred point springs in parallel; damping each point against 18.02 kg
    // gives that mode zeta ~ 0.06 and it rings for seconds.
    //
    // So the share is taken against the whole model: mEff = M_total/n, with n
    // the number of points expected to be CARRYING it.
    //
    // n is not npoint. Only the lower run of a closed band ever touches the
    // ground, and by arc length that is between a quarter and a half of the
    // perimeter, so groundLoadedEstimate assumes a quarter -- the conservative
    // end for both of its uses. Assuming too few points makes mEff larger and
    // the damping stronger; it also makes the per-point load in
    // groundContactStabilityStep larger and the step estimate shorter. Both
    // errors are in the safe direction, which is the whole reason for picking
    // the low end.
    //
    // Working the heave mode through with n_loaded points actually down,
    //
    //     zeta_eff = zeta * sqrt( n_loaded / n_assumed )
    //
    // so m113 (208 loaded against 126 assumed) realizes about 1.3x the declared
    // figure. src/sim/main.c prints the loaded count and the realized zeta after
    // settling, so the assumption is checkable rather than hidden.
    //
    // Individual shoes come out over-damped by this derivation, which is
    // desirable: it kills shoe chatter.
    double mTotal = 0;
    for ( int i = 0 ; i < mdl->nbod ; i++ ) mTotal += mdl->body[ i ].mass;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) mTotal += mdl->belt[ b ].mass;   // ALE belts are no body
    int n = groundLoadedEstimate( mdl );
    p->mEff = n > 0 ? mTotal / n : mTotal;

    // And the OTHER mass, the one the friction impulse accelerates: a shoe's
    // share over its four pad corners. Smallest across the bands, since the
    // limit has to hold for the lightest shoe in the model. Falls back to mEff
    // for a padded model with no band, which cannot happen today but would
    // otherwise leave this zero and silently disable the implicit form.
    double mIm = 0;
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        if ( !mdl->track[t].hasPad ) continue;
        double m = mdl->track[t].mass / 4.0;
        if ( mIm == 0 || m < mIm ) mIm = m;
    }
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) {      // an ALE belt: a shoe's worth of belt
        if ( !mdl->belt[b].hasPad ) continue;
        double m = mdl->belt[b].d.rho * mdl->belt[b].pitch / 4.0;
        if ( mIm == 0 || m < mIm ) mIm = m;
    }
    p->mImpulse = mIm > 0 ? mIm : p->mEff;
}

// ---------------------------------------------------------------------------
// The force law for ONE contact point against the terrain, in world
// coordinates. Kept separate from the fext bookkeeping so it can be swept
// directly, the way trkPairForce is.
//
//   p  contact point, world
//   u  material velocity of that point, world
//   w  the point's weight in corner-equivalents (1 for a corner of a 2 x 2 pad)
//
// Returns 0 and leaves the output zeroed when the point is clear of the ground.
// ---------------------------------------------------------------------------
typedef struct {
    double f[3];       // total force on the body, world
    double fElast[3];  // elastic part alone; this is exactly -grad U
    double g;          // penetration depth, -d(p), > 0 = penetrating
    double s;          // normal force magnitude along n
    double fN;         // normal load magnitude, = s (n is a unit vector)
    double n[3];       // unit surface normal
} GndPointForce;

// ---------------------------------------------------------------------------
// SEMI-IMPLICIT FRICTION. Returns k, the tangential stiffness magnitude to
// apply as f = -k*u_t. Written out here rather than shared with
// track_contact.h's trkFricScale, on the same reasoning as the rest of this
// file: the two-independent-routes discipline is worth more than four
// deduplicated lines.
//
// Regularized Coulomb has slope mu*fN/vEps at zero slip, which is a viscous
// damper of that coefficient, so an explicit step needs dt < 2*m/c. That makes
// the step proportional to vEps -- and vEps is also the parked vehicle's creep
// rate, so speed could only be bought with creep. Backward Euler on
// mEff*du/dt = -k*u gives u' = u/(1 + k*dt/mEff), hence
//
//     k_implicit = k / ( 1 + k*dt/mEff )
//
// whose implied velocity change is a factor strictly inside [0, 1): friction
// can bring the slip to zero but never reverse it, at any dt. dt == 0 gives
// back the explicit law exactly, the divisor keeps |f| strictly inside the cone
// mu*fN, and it is smooth in u (an explicit impulse cap min(k*u, mEff*u/dt)
// would be stable too, but with a kink the integrator can chatter on).
//
// It does not make big steps free: the effective regularization velocity
// becomes about vEps + mu*fN*dt/mEff, so a large dt still creeps. What it buys
// is that the trade degrades smoothly instead of over a stability cliff, and
// that it is local -- lightly loaded points keep their small vEps, because the
// added term is proportional to fN.
static double gndFricScale( double mufN, double sp, double vEps, double dt, double mEff ) {
    double k = mufN / sqrt( sp*sp + vEps*vEps );
    if ( dt > 0 && mEff > 0 ) k /= 1.0 + k * dt / mEff;
    return k;
}

// ---------------------------------------------------------------------------
// ANCHORED FRICTION: the law that HOLDS.
//
// Regularized Coulomb is a function of slip velocity alone, so at zero slip it
// is zero force: whatever tangential load a parked vehicle carries, it has to
// be sliding to resist it, and it creeps at whatever speed buys that force.
// No choice of vEps fixes that -- it only picks the speed. Holding needs a
// force at zero velocity, which means a STATE, and the state here is where the
// corner stuck:
//
//     z  = P_a ( p - a )                 deflection in the anchor's tangent plane
//     f  = -kt*z - ct*u_t                trial force (spring + damper)
//     |f| <= mu*fN  ->  stick: f as is, anchor stays put
//     |f| >  mu*fN  ->  slide: f returned onto the cone, and the anchor
//                       dragged along by exactly the slip that takes
//
// That is the elastoplastic bristle (Dupont et al. 2002), which is also
// Cundall-Strack's tangential spring and, physically, a tire's brush: elastic
// below breakaway, rigid-plastic flow above it. Three properties matter:
//
//   - IT HOLDS. Below the cone the force comes from the spring, at zero
//     velocity, so the corner sits at a FIXED deflection (at most mu*fN/kt)
//     instead of moving at a rate. Creep stops being a speed.
//   - NO DRIFT UNDER VIBRATION. LuGre's single-state bristle drifts when the
//     load oscillates below breakaway -- its z-dynamics is never purely
//     elastic -- and a vehicle on torsion bars is nothing but oscillating
//     load. Here, inside the cone, a is constant and the law is exactly a
//     spring, so a load cycle that never reaches mu*fN moves nothing.
//   - PASSIVE. With a fixed, U = 1/2 kt |P_a (p - a)|^2 and the spring term is
//     exactly -grad U: P_a is a constant symmetric projector, which is why the
//     plane is the ANCHOR's and not the current contact's -- on curved terrain
//     the current normal would make the spring non-conservative. The slide is
//     a backward-Euler return (see below), so the slider's work f.da is never
//     positive; the damper's is -ct|u_t|^2.
//
// The damper is solved implicitly against mImpulse exactly as in gndFricScale,
// for the same reason. ct is sized like the normal damper, against mEff, so
// the vehicle's surge on its anchors gets the declared zeta the way its heave
// does. The caller hands in kt and ct already weighted and already implicit.
//
// Contact lost (g <= 0) drops the anchor; the next touch re-seats it at the
// sample, unloaded. fN -> 0 needs no special case: the cone collapses to a
// point, every step is a slide whose return is all the way to f = 0, and the
// anchor follows the sample -- an unloaded pad is free to move, as it must be.
static void gndAnchorFriction( const GroundContactParams *prm, double kt, double ct, double mufN,
                               const double nrm[3], const double p[3], const double u[3],
                               GndAnchor *an, double f[3] ) {
    if ( !an->on ) {
        for ( int k = 0 ; k < 3 ; k++ ) { an->a[k] = p[k]; an->n[k] = nrm[k]; }
        an->on = 1;
    }

    double r[3], z[3], ut[3];
    for ( int k = 0 ; k < 3 ; k++ ) r[k] = p[k] - an->a[k];
    double rn = r[0]*an->n[0] + r[1]*an->n[1] + r[2]*an->n[2];
    double un = u[0]*nrm[0] + u[1]*nrm[1] + u[2]*nrm[2];
    for ( int k = 0 ; k < 3 ; k++ ) {
        z[k]  = r[k] - rn * an->n[k];
        ut[k] = u[k] - un * nrm[k];
    }

    double ft[3], m2 = 0;
    for ( int k = 0 ; k < 3 ; k++ ) { ft[k] = -kt * z[k] - ct * ut[k]; m2 += ft[k]*ft[k]; }

    if ( m2 > mufN * mufN ) {
        // Slide, by RADIAL RETURN. The damper sits on the bristle, in parallel
        // with the spring and in series with the slider, so when the slider
        // moves by da over the step the bristle rate drops by da/dt and
        //
        //     f = f_trial + ( kt + ct/dt ) * da
        //
        // The cone is isotropic and so is that stiffness, so the return is
        // straight back along f_trial: f = s*f_trial with s = mu*fN/|f_trial|,
        // and da = (s - 1)*f_trial/(kt + ct/dt). That is backward-Euler
        // plasticity, and f.da <= 0 by construction -- the slider can only
        // dissipate. The tempting shortcut, "clamp f and set a = p + f/kt",
        // drops the damper's share into the spring: when ct*|u| dominates it
        // LENGTHENS z and stores energy the step never paid for.
        //
        // dt == 0 is the fixed-state case (tests); there the damper has no
        // interval to act over and the spring alone takes the return.
        double s    = mufN / sqrt( m2 );
        double kRet = kt + ( prm->dt > 0 ? ct / prm->dt : 0 );
        for ( int k = 0 ; k < 3 ; k++ ) {
            double da = kRet > 0 ? ( s - 1.0 ) * ft[k] / kRet : r[k];
            an->a[k] += da;
            an->n[k]  = nrm[k];                  // the anchor is somewhere new
            ft[k] *= s;
        }
    }
    for ( int k = 0 ; k < 3 ; k++ ) f[k] = ft[k];
}

// The law itself, given the penetration g and the unit normal n it is the
// gradient of -- for a caller whose contact surface is not the point's own
// distance to the terrain (belt_contact.h: a pin line against the terrain
// grown by the pad depth, g = depth - d(p), which is an exact potential in p
// where "d at the point moved in by the depth" stops being one). out must be
// zeroed by the caller; p is used only by anchored friction.
static int gndPointLawA( const GroundContactParams *prm, const ModelGround *gnd,
                         double g, const double n[3], const double p[3], const double u[3],
                         double w, GndAnchor *an, GndPointForce *out ) {
    out->g = g;
    if ( g <= 0 ) {                              // one-sided; no gate needed
        if ( an ) an->on = 0;
        return 0;
    }
    for ( int k = 0 ; k < 3 ; k++ ) out->n[k] = n[k];

    // Weighted per corner-equivalent: kn, mEff and mImpulse all scale by w, so
    // every damping coefficient below scales by w too.
    double kn   = w * prm->gain * gnd->kn;
    double mEff = w * prm->mEff, mImp = w * prm->mImpulse;
    double cn   = 2.0 * prm->zeta * sqrt( kn * mEff );

    // gd is d(g)/dt exactly -- -grad(d).u -- which is what makes the damper the
    // rate conjugate of the spring and hence passive by construction.
    double gd   = -( n[0]*u[0] + n[1]*u[1] + n[2]*u[2] );
    double ramp = g < prm->gRamp ? g / prm->gRamp : 1.0;

    double sElast = kn * g;
    double s      = sElast + cn * ramp * gd;
    if ( s < 0 ) s = 0;                          // no sticky separation
    out->s  = s;
    out->fN = s;

    for ( int k = 0 ; k < 3 ; k++ ) {
        out->fElast[k] = sElast * n[k];
        out->f[k]      = s * n[k];
    }

    // --- friction ---------------------------------------------------------
    // No tooth term competes with it here, so it runs on every point: this is
    // the tractive force. Anchored when the caller supplied anchor state, and
    // then run even at s == 0 -- an unloaded cone is what re-seats the anchor.
    if ( an && prm->enableFriction && gnd->mu > 0 ) {
        double kt = prm->ktFrac * kn;            // kn already carries gain and w
        double ct = 2.0 * prm->zeta * sqrt( kt * mEff );
        if ( prm->dt > 0 && mImp > 0 ) ct /= 1.0 + ct * prm->dt / mImp;
        double ff[3];
        gndAnchorFriction( prm, kt, ct, gnd->mu * out->fN, out->n, p, u, an, ff );
        for ( int k = 0 ; k < 3 ; k++ ) out->f[k] += ff[k];
        return 1;
    }
    // Otherwise regularized Coulomb on the full slip in the tangent plane.
    // The honest cost is that a parked vehicle creeps at up to vEps.
    if ( prm->enableFriction && s > 0 && gnd->mu > 0 ) {
        double un = u[0]*out->n[0] + u[1]*out->n[1] + u[2]*out->n[2];
        double ut[3];
        for ( int k = 0 ; k < 3 ; k++ ) ut[k] = u[k] - un * out->n[k];
        double sp = sqrt( ut[0]*ut[0] + ut[1]*ut[1] + ut[2]*ut[2] );
        double sc = -gndFricScale( gnd->mu * out->fN, sp, prm->vEps, prm->dt, mImp );
        for ( int k = 0 ; k < 3 ; k++ ) out->f[k] += sc * ut[k];
    }
    return 1;
}

static int gndPointForceA( const GroundContactParams *prm, const ModelGround *gnd,
                           const double p[3], const double u[3], double w, GndAnchor *an,
                           GndPointForce *out ) {
    memset( out, 0, sizeof *out );

    double d, n[3];
    if ( !terrainSdf( &gnd->terrain, p, &d, n ) ) {
        if ( an ) an->on = 0;
        return 0;
    }
    return gndPointLawA( prm, gnd, -d, n, p, u, w, an, out );
}

// The stateless form: regularized Coulomb whatever prm->anchors says, which is
// what every fixed-state sweep wants -- a sweep that silently re-seated
// anchors would be testing the order it visited its samples in. Unit weight:
// a corner of a 2 x 2 pad, which is what kn, mEff and mImpulse are quoted per.
static int gndPointForce( const GroundContactParams *prm, const ModelGround *gnd,
                          const double p[3], const double u[3], GndPointForce *out ) {
    return gndPointForceA( prm, gnd, p, u, 1.0, NULL, out );
}

// Sample k of a shoe's ground pad, in shoe-local coordinates, and its weight.
//
// The pad is centred on the link: the shoe frame's origin is its own pin and
// the next pin is at +linkLen on x, so centring keeps the samples away from
// the pins, where two adjacent shoes' end samples would otherwise land on the
// same world point and double the local stiffness while leaving gaps between.
//
// An nx x ny grid with the ends included, k = ix + nx*iy, so a 2 x 2 pad's
// samples ARE the old corners, in the old order (bit 0 = far end in x, bit 1 =
// +y side) -- anchor slots and all. Trapezoid weights, scaled to sum to 4: the
// rule is exact for a linear pressure field, which is the whole field under a
// flat pad on a plane, so a finer grid changes nothing there; what it changes
// is what the pad can see of a feature narrower than itself.
//
// Computed on demand rather than materialized: m113 at 2 x 2 would already
// need 504 entries, and a new model array of that size is exactly the kind of
// thing that overflows the dense validator's stack.
static int gndPadSamples( const ModelTrack *tr ) { return tr->padNx * tr->padNy; }

static void gndPadSample( const ModelTrack *tr, int k, double t[3], double *w ) {
    int nx = tr->padNx, ny = tr->padNy;
    int ix = k % nx, iy = k / nx;
    double x0 = 0.5 * ( tr->linkLen - tr->padLen );
    t[0] = x0 + tr->padLen * ix / ( nx - 1 );
    t[1] = tr->padWid * ( (double)iy / ( ny - 1 ) - 0.5 );
    t[2] = tr->padZ;
    double wx = ( ix == 0 || ix == nx - 1 ) ? 0.5 : 1.0;
    double wy = ( iy == 0 || iy == ny - 1 ) ? 0.5 : 1.0;
    *w = 4.0 * wx * wy / ( ( nx - 1 ) * ( ny - 1 ) );
}

// The pad's centre and the radius of the circle holding every sample, both
// shoe-local. A true distance is 1-Lipschitz, so if the centre is further than
// that radius from the terrain, no sample can be touching it: the per-shoe
// cull below is EXACT, not a heuristic, and it is what keeps a fine pad grid
// from costing anything on the upper run.
static void gndPadBound( const ModelTrack *tr, double c[3], double *rad ) {
    c[0] = 0.5 * tr->linkLen;
    c[1] = 0;
    c[2] = tr->padZ;
    *rad = 0.5 * sqrt( tr->padLen * tr->padLen + tr->padWid * tr->padWid );
}

// World position of a shoe-local point, p = r + E^T * t with E = Xa[j][0..2][0..2]
// mapping base -> body and r the frame origin.
static void gndShoePoint( double Xj[6][6], const double r[3], const double t[3], double p[3] ) {
    for ( int k = 0 ; k < 3 ; k++ )
        p[k] = r[k] + Xj[0][k]*t[0] + Xj[1][k]*t[1] + Xj[2][k]*t[2];
}

// Whether shoe j's pad might touch the terrain at all (see gndPadBound).
static int gndShoeNearGround( const ModelTrack *tr, const ModelTerrain *tn,
                              double Xj[6][6], const double r[3] ) {
    double c[3], rad, pc[3], d, n[3];
    gndPadBound( tr, c, &rad );
    gndShoePoint( Xj, r, c, pc );
    if ( !terrainSdf( tn, pc, &d, n ) ) return 0;
    return d <= rad;
}

// Every body receiving a ground wrench must have been generated with external
// force support, or its slots are silently never read. Unlike the track case
// this cannot be caught downstream at all: with no reaction body there is no
// Newton's-third-law sum to go wrong, so a dropped ground force just makes the
// vehicle fall through the floor with everything else still "passing".
// Returns 0 if the model is usable.
static int groundContactCheckModel( const Model *mdl, char *err, int errSize ) {
    if ( !mdl->ground.has ) return 0;
    if ( mdl->ground.kn <= 0 ) {
        snprintf( err, errSize, "ground: kn must be positive (got %g)", mdl->ground.kn );
        return 1;
    }
    if ( mdl->ground.terrain.kind == TERRAIN_NONE ) {
        snprintf( err, errSize, "ground: no terrain declared -- the block needs a 'plane' line or a 'profile'" );
        return 1;
    }
    // Likewise silent: terrainSdf has no answer for a heightfield, so every pad
    // would read as clear of the ground and the vehicle would fall forever.
    if ( mdl->ground.terrain.kind == TERRAIN_HEIGHTFIELD ) {
        snprintf( err, errSize, "ground: pads cannot ride on a 'heightfield'; soil cells do (soil_contact.h)" );
        return 1;
    }
    if ( mdl->ground.nsoil ) {
        snprintf( err, errSize, "ground: pads do not sink into 'soil'; soil cells do (soil_contact.h)" );
        return 1;
    }
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[ t ];
        if ( tr->hasPad && !tr->hasFext ) {
            snprintf( err, errSize, "track '%s': shoes need 'fext 1' to receive ground forces "
                                    "(without it the vehicle falls through the ground with every "
                                    "other check still passing)", tr->name );
            return 1;
        }
    }
    return 0;
}

// Accumulates ground wrenches into fext (6*nbod, base coordinates, moment about
// the base origin first -- the convention in gen_rnea.h). Does NOT zero fext:
// the caller owns it and is normally also running trackContactFext.
//
// If fTotal is non-NULL it receives the summed ground wrench actually applied,
// [moment about the base origin; force]. That is not a diagnostic: it is what
// the momentum balance and the static-equilibrium check in src/sim/main.c are
// measured against, and computing it here means those checks read the same
// numbers the dynamics does rather than a second opinion about them.
static void groundContactFext( const Model *mdl, const GroundContactParams *prm,
                               double Xa[][6][6], double v[][6], double *fext,
                               double *fTotal ) {
    if ( fTotal ) memset( fTotal, 0, 6 * sizeof *fTotal );
    if ( !mdl->ground.has ) return;

    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[ t ];
        if ( !tr->hasPad ) continue;

        int ns = gndPadSamples( tr );
        for ( int i = 0 ; i < tr->shoes ; i++ ) {
            int j = tr->shoe0 + i;

            double r[3];
            xformOrigin( Xa[j], r );             // shoe frame origin, world

            // Exact cull: no sample of this pad can be touching (gndPadBound).
            // Its anchors are dropped exactly as a clear sample's would be.
            if ( !gndShoeNearGround( tr, &mdl->ground.terrain, Xa[j], r ) ) {
                if ( prm->anchors )
                    for ( int k = 0 ; k < ns ; k++ ) prm->anchors->pt[ j ][ k ].on = 0;
                continue;
            }

            for ( int smp = 0 ; smp < ns ; smp++ ) {
                double tl[3], w;
                gndPadSample( tr, smp, tl, &w );

                double p[3];
                gndShoePoint( Xa[j], r, tl, p );

                // Material velocity, body frame first: the frame origin's own
                // velocity plus omega x t. (At t = 0 this collapses to the bare
                // E^T*v[3..5] that track_contact.h uses for a pin, which is the
                // same expression seen from the shoe's own pin.)
                double ub[3];
                ub[0] = v[j][3] + v[j][1]*tl[2] - v[j][2]*tl[1];
                ub[1] = v[j][4] + v[j][2]*tl[0] - v[j][0]*tl[2];
                ub[2] = v[j][5] + v[j][0]*tl[1] - v[j][1]*tl[0];

                double u[3];
                for ( int k = 0 ; k < 3 ; k++ )
                    u[k] = Xa[j][0][k]*ub[0] + Xa[j][1][k]*ub[1] + Xa[j][2][k]*ub[2];

                GndPointForce pf;
                GndAnchor *an = prm->anchors ? &prm->anchors->pt[ j ][ smp ] : NULL;
                if ( !gndPointForceA( prm, &mdl->ground, p, u, w, an, &pf ) ) continue;

                double mx = p[1]*pf.f[2] - p[2]*pf.f[1];
                double my = p[2]*pf.f[0] - p[0]*pf.f[2];
                double mz = p[0]*pf.f[1] - p[1]*pf.f[0];

                fext[ j*6 + 0 ] += mx; fext[ j*6 + 1 ] += my; fext[ j*6 + 2 ] += mz;
                fext[ j*6 + 3 ] += pf.f[0]; fext[ j*6 + 4 ] += pf.f[1]; fext[ j*6 + 5 ] += pf.f[2];

                if ( fTotal ) {
                    fTotal[0] += mx; fTotal[1] += my; fTotal[2] += mz;
                    fTotal[3] += pf.f[0]; fTotal[4] += pf.f[1]; fTotal[5] += pf.f[2];
                }
            }
        }
    }
}

// Stored elastic energy in the ground springs, for the trajectory energy
// budget. Mirrors the elastic term exactly and is meaningful only at constant
// gain, since ramping the gain deliberately makes the potential
// time-dependent -- the same caveat as trackContactPotential.
static double groundContactPotential( const Model *mdl, const GroundContactParams *prm,
                                      double Xa[][6][6] ) {
    if ( !mdl->ground.has ) return 0;
    double kn = prm->gain * mdl->ground.kn;
    double U  = 0;

    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[ t ];
        if ( !tr->hasPad ) continue;

        int ns = gndPadSamples( tr );
        for ( int i = 0 ; i < tr->shoes ; i++ ) {
            int j = tr->shoe0 + i;
            double r[3];
            xformOrigin( Xa[j], r );
            if ( !gndShoeNearGround( tr, &mdl->ground.terrain, Xa[j], r ) ) continue;

            for ( int smp = 0 ; smp < ns ; smp++ ) {
                double tl[3], p[3], w, d, nn[3];
                gndPadSample( tr, smp, tl, &w );
                gndShoePoint( Xa[j], r, tl, p );
                if ( !terrainSdf( &mdl->ground.terrain, p, &d, nn ) ) continue;
                double g = -d;
                if ( g <= 0 ) continue;
                U += 0.5 * w * kn * g * g;

                // The anchor springs store energy too, and a parked vehicle on
                // a slope keeps a fair amount of it there: without this term a
                // sample loading its anchor looks like energy leaving.
                const GndAnchor *an = prm->anchors ? &prm->anchors->pt[ j ][ smp ] : NULL;
                if ( an && an->on && prm->enableFriction && mdl->ground.mu > 0 ) {
                    double r[3], z2 = 0;
                    for ( int k = 0 ; k < 3 ; k++ ) r[k] = p[k] - an->a[k];
                    double rn = r[0]*an->n[0] + r[1]*an->n[1] + r[2]*an->n[2];
                    for ( int k = 0 ; k < 3 ; k++ ) { double z = r[k] - rn*an->n[k]; z2 += z*z; }
                    U += 0.5 * w * prm->ktFrac * kn * z2;
                }
            }
        }
    }
    return U;
}

// Largest explicit step this ground model is stable at, as a diagnostic.
//
// The surprise is that kn does not set it -- the FRICTION REGULARIZATION does.
// Coulomb regularized over vEps has tangential slope mu*fN/vEps, and on m113
// that is 0.8*534/1e-2 = 4.3e4 N.s/m per point, four points on an 18 kg shoe,
// so dt < 2m/c ~ 2.1e-4 s against a normal-damping limit an order of magnitude
// looser. dt = 1e-4 clears it by only 2x, which is worth printing rather than
// discovering as a blow-up: shrinking vEps to make a parked vehicle creep less
// costs step size linearly.
//
// fN is the static share over groundLoadedEstimate points -- deliberately the
// low count, so the per-point load and hence the tangential slope come out high
// and the estimate errs short.
//
// WITH prm->dt > 0 the friction damper is solved implicitly (see gndFricScale)
// and cannot destabilize at any step, so its slope is dropped from the estimate
// and what remains is the normal spring -- which the comment above already
// notes is an order of magnitude looser. That is the whole point of the change:
// the quantity that "actually sets the usable step size" stops doing so.
static double groundContactStabilityStep( const Model *mdl, const GroundContactParams *prm ) {
    if ( !mdl->ground.has || mdl->ground.npoint <= 0 ) return 0;

    double mTotal = 0, gMag = 0;
    for ( int i = 0 ; i < mdl->nbod ; i++ ) mTotal += mdl->body[ i ].mass;
    for ( int b = 0 ; b < mdl->nbelt ; b++ ) mTotal += mdl->belt[ b ].mass;   // ALE belts are no body
    for ( int k = 0 ; k < 3 ; k++ ) gMag += mdl->gravity[k] * mdl->gravity[k];
    gMag = sqrt( gMag );

    double kn = prm->gain * mdl->ground.kn;
    double cn = 2.0 * prm->zeta * sqrt( kn * prm->mEff );
    double fN = mTotal * gMag / groundLoadedEstimate( mdl );
    double cT = ( prm->enableFriction && prm->dt <= 0 )
                    ? mdl->ground.mu * fN / prm->vEps : 0;

    double worst = 0;
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[ t ];
        if ( !tr->hasPad ) continue;
        double cBody = 4.0 * ( cn + cT );            // four corners on one shoe
        double dt = 2.0 * tr->mass / cBody;
        // Friction implicit: the spring's own period is what an explicit step
        // has to resolve, not its damper. Four points share one shoe, so the
        // stiffness the shoe sees is 4*kn.
        if ( prm->dt > 0 && kn > 0 ) {
            double dtOsc = 2.0 * sqrt( tr->mass / ( 4.0 * kn ) );
            if ( dtOsc < dt ) dt = dtOsc;
        }
        if ( worst == 0 || dt < worst ) worst = dt;
    }
    return worst;
}

// The step accuracy wants, the ground-side twin of trackContactAccuracyStep --
// see the note there for what the sample count means and how it was calibrated.
// Four pad corners share one shoe, so the stiffness that shoe sees is 4*kn,
// exactly as in the stability estimate above. Anchored friction adds a second
// spring, tangential, at ktFrac*kn: the stiffer of the two sets the period.
static double groundContactAccuracyStep( const Model *mdl, const GroundContactParams *prm,
                                         double samplesPerPeriod ) {
    if ( !mdl->ground.has || mdl->ground.npoint <= 0 || samplesPerPeriod <= 0 ) return 0;
    double kn = prm->gain * mdl->ground.kn;
    if ( prm->anchors && prm->enableFriction && prm->ktFrac > 1.0 ) kn *= prm->ktFrac;
    if ( kn <= 0 ) return 0;

    double worst = 0;
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[ t ];
        if ( !tr->hasPad || tr->mass <= 0 ) continue;
        double dt = 2.0 * 3.14159265358979323846
                  * sqrt( tr->mass / ( 4.0 * kn ) ) / samplesPerPeriod;
        if ( worst == 0 || dt < worst ) worst = dt;
    }
    return worst;
}

// Convenience wrapper: kinematics + ground contact from a raw state, for
// callers that do not already have X and v (the tests). Zeroes fext.
static void groundContactFromState( const Model *mdl, const GroundContactParams *prm,
                                    const double *q, const double *qd, double *fext,
                                    double *fTotal ) {
    static double Xa[ MODEL_MAX_BODIES ][6][6];   // static: 590 KB, blows the stack
    static double vb[ MODEL_MAX_BODIES ][6];
    denseKinematics( mdl, q, qd, Xa, vb );
    memset( fext, 0, mdl->nbod * 6 * sizeof *fext );
    groundContactFext( mdl, prm, Xa, vb, fext, fTotal );
}
