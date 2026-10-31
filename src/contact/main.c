// Invariant and unit tests for the track contact engine. No trajectory and no
// dynamics: this harness only ever calls trackContactFext / trkPairForce, so
// it runs in milliseconds and can be applied to every model in build.bat --
// models without a track band trivially produce no contact forces, which is
// itself worth asserting.
//
// The checks, in the order they were written (which is also their order of
// value):
//
//   1. Newton's third law. Every contact here is INTERNAL, so the sum of all
//      contact wrenches must vanish. Each pair contributes [p x F; F] and its
//      exact negation, computed from the same p and the same F, so the
//      cancellation is exact PAIRWISE -- but not bitwise in the total, because
//      the two halves land in different accumulators (a shoe's slot sums a
//      handful of rollers, a roller's slot sums 63 shoes) and floating-point
//      addition is not associative. What survives is roundoff proportional to
//      the magnitudes involved, so the check is relative. It still catches
//      every sign error, every wrong body index, every dropped reaction:
//      those produce a residual of order the force itself, not of order eps.
//   2. Determinism. The engine must be a pure function of (q, qd). Everything
//      else in the project's validation strategy depends on that property.
//   3. Smoothness. A force discontinuity as pins enter and leave the wrap
//      makes an explicit integrator chatter.
//   4. The tooth law's fixed points, amplitude and periodicity.
//   5. Design-pose regression: the band must not be jammed into the pulleys
//      that define its own geometry.
//
// Usage: contact_<model>.exe <model>.mech

#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../contact/track_contact.h"
#include "../contact/ground_contact.h"

static unsigned long rngState = 123456789UL;
static double frand2( void ) {          // uniform in [-1, 1)
    rngState = rngState * 1103515245UL + 12345UL;
    return ( (double)( ( rngState >> 16 ) & 0x7FFF ) / 16384.0 ) - 1.0;
}

static void randomState( const Model *mdl, double *q, double *qd ) {
    for ( int k = 0 ; k < mdl->nq ; k++ ) q[k]  = 3.0 * frand2();
    for ( int k = 0 ; k < mdl->nv ; k++ ) qd[k] = 2.0 * frand2();
    // A floating body's quaternion slice must be a pose, not four random
    // numbers that happen to be near zero; jointXS normalizes, but an
    // all-but-zero quaternion would amplify noise for no reason.
    for ( int i = 0 ; i < mdl->nbod ; i++ ) {
        if ( mdl->body[i].jtype != JOINT_FLOATING ) continue;
        double *s = q + mdl->qidx[i];
        s[0] += 2.0;
    }
}

// ---------------------------------------------------------------------------
// 1 + 2: internal-force balance and determinism, over random states.
// ---------------------------------------------------------------------------
static int checkBalanceAndPurity( const Model *mdl, const TrackContactParams *prm ) {
    static double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ];
    static double fext[ MODEL_MAX_BODIES * 6 ], fext2[ MODEL_MAX_BODIES * 6 ];
    const int NTRIALS = 1000;
    const double TOL = 1e-12;   // relative; see the header note on why not 0
    int touched = 0;
    double worstRel = 0;

    for ( int t = 0 ; t < NTRIALS ; t++ ) {
        randomState( mdl, q, qd );
        trackContactFromState( mdl, prm, q, qd, fext );

        // Residual against the magnitude that produced it: sum |fext| over
        // bodies is the right scale, because a set of wrenches that cancels
        // perfectly still has each half of every pair sitting in the array at
        // full size.
        double sum[6] = { 0, 0, 0, 0, 0, 0 }, scale[6] = { 0, 0, 0, 0, 0, 0 };
        for ( int i = 0 ; i < mdl->nbod ; i++ )
            for ( int k = 0 ; k < 6 ; k++ ) {
                sum[k]   += fext[ i*6 + k ];
                scale[k] += fabs( fext[ i*6 + k ] );
            }

        for ( int i = 0 ; i < mdl->nbod * 6 ; i++ ) if ( fext[i] != 0.0 ) touched = 1;

        for ( int k = 0 ; k < 6 ; k++ ) {
            double rel = scale[k] > 0 ? fabs( sum[k] ) / scale[k] : fabs( sum[k] );
            if ( rel > worstRel ) worstRel = rel;
            if ( rel > TOL ) {
                printf( "contact: FAIL: contact wrenches do not cancel at trial %d: "
                        "sum[%d] = %.6g against a magnitude of %.6g (relative %.3e, tolerance %.1e)\n",
                        t, k, sum[k], scale[k], rel, TOL );
                return 1;
            }
        }

        trackContactFromState( mdl, prm, q, qd, fext2 );
        for ( int i = 0 ; i < mdl->nbod * 6 ; i++ ) {
            if ( fext[i] != fext2[i] ) {
                printf( "contact: FAIL: engine is not a pure function of (q,qd): "
                        "fext[%d] = %.17g then %.17g at trial %d\n", i, fext[i], fext2[i], t );
                return 1;
            }
        }
    }

    printf( "contact: %d random states: internal wrenches cancel to %.3e relative, "
            "output deterministic%s\n",
            NTRIALS, worstRel, touched ? "" : " (no contact pairs in range -- model has no band)" );
    return 0;
}

// ---------------------------------------------------------------------------
// 3: smoothness of the force law, swept directly through trkPairForce.
// ---------------------------------------------------------------------------
static int checkSmoothness( const Model *mdl, const TrackContactParams *prm ) {
    if ( mdl->ntrack == 0 ) return 0;
    const ModelTrack *tr = &mdl->track[0];

    // Prefer the drive sprocket so the tooth term is in the sweep.
    const ModelTrackRoller *ro = &tr->roller[0];
    for ( int r = 0 ; r < tr->nroller ; r++ ) if ( tr->roller[r].isDrive ) ro = &tr->roller[r];
    double R = ro->radius;

    double u0[3] = { 0, 0, 0 };   // static sweep: no damping terms, so the
                                  // only slope discontinuity that can appear
                                  // is a real one in the elastic law.

    // --- radial sweep -----------------------------------------------------
    // From well outside the gate to well inside contact.
    const int NS = 20000;
    double lo = R - 0.06, hi = R + 0.05, h = ( hi - lo ) / NS;
    double prev = 0, prevOk = 0, maxJump = 0;
    for ( int i = 0 ; i <= NS ; i++ ) {
        double rho = lo + i*h;
        double d[3] = { rho, 0, 0 };
        TrkPairForce pf;
        trkPairForce( prm, tr, ro, d, u0, 0, &pf );
        double f = sqrt( pf.f[0]*pf.f[0] + pf.f[1]*pf.f[1] + pf.f[2]*pf.f[2] );
        if ( prevOk ) { double jump = fabs( f - prev ); if ( jump > maxJump ) maxJump = jump; }
        prev = f; prevOk = 1;
    }
    // The steepest legitimate slope is kn (radial) plus fSkip*teeth/R (tooth),
    // so a step of h may legitimately change |f| by that much. Allow 4x, which
    // still rejects any genuine jump: at the gate a discontinuity would be a
    // finite fraction of fSkip = 2e4 N, thousands of times this bound.
    double slopeMax = prm->gain * ( tr->kn + prm->fSkip * ro->teeth / R );
    double bound = 4.0 * slopeMax * h;
    if ( maxJump > bound ) {
        printf( "contact: FAIL: radial sweep of |f| jumps by %.4g over a step of %.2e "
                "(bound %.4g) -- the engagement gate is discontinuous\n", maxJump, h, bound );
        return 1;
    }

    // --- gate C1 ----------------------------------------------------------
    // Strictly OUTSIDE contact (delta < 0) only the gated tooth and lateral
    // terms act, and there the law must be C1 -- that is what the smoothstep
    // is for. Inside contact it is only C0: a linear penalty spring turns on
    // with slope kn at first touch, which is inherent to the law (Hunt-Crossley
    // would smooth it) and is deliberately not asserted here.
    {
        double a = R + 0.0005, b = R + 0.034;     // delta in (-0.034, -0.0005)
        int    NG = 4000;
        double hg = ( b - a ) / NG, maxCurv = 0;
        for ( int i = 1 ; i < NG ; i++ ) {
            double f[3];
            for ( int k = -1 ; k <= 1 ; k++ ) {
                double d[3] = { a + ( i + k )*hg, 0, 0 };
                TrkPairForce pf;
                trkPairForce( prm, tr, ro, d, u0, 0, &pf );
                f[k+1] = sqrt( pf.f[0]*pf.f[0] + pf.f[1]*pf.f[1] + pf.f[2]*pf.f[2] );
            }
            double curv = fabs( f[2] - 2*f[1] + f[0] ) / ( hg*hg );
            if ( curv > maxCurv ) maxCurv = curv;
        }
        // A C1 function has bounded second difference; a kink would send this
        // to infinity as hg shrinks. The smoothstep's own curvature scales as
        // fSkip/gateFade^2, so bound generously against that.
        double curvBound = 50.0 * prm->gain * prm->fSkip / ( prm->gateFade * prm->gateFade );
        if ( maxCurv > curvBound ) {
            printf( "contact: FAIL: gate is not C1: max |f''| = %.4g exceeds %.4g\n",
                    maxCurv, curvBound );
            return 1;
        }
    }

    // --- circumferential sweep, two full tooth pitches through +/-pi -------
    if ( ro->isDrive && ro->teeth > 0 ) {
        const int NC = 20000;
        double span = 4.0 * M_PI / ro->teeth;
        double th0 = M_PI - span/2, hc = span / NC;
        double prevC = 0, maxJumpC = 0;
        for ( int i = 0 ; i <= NC ; i++ ) {
            double th = th0 + i*hc;
            double d[3] = { R*cos(th), 0, R*sin(th) };   // on the circle: delta = 0
            TrkPairForce pf;
            trkPairForce( prm, tr, ro, d, u0, 0, &pf );
            double f = sqrt( pf.f[0]*pf.f[0] + pf.f[1]*pf.f[1] + pf.f[2]*pf.f[2] );
            if ( i ) { double jump = fabs( f - prevC ); if ( jump > maxJumpC ) maxJumpC = jump; }
            prevC = f;
        }
        // d|f|/dth peaks at fSkip*teeth.
        double boundC = 4.0 * prm->gain * prm->fSkip * ro->teeth * hc;
        if ( maxJumpC > boundC ) {
            printf( "contact: FAIL: circumferential sweep jumps by %.4g crossing th = +/-pi "
                    "(bound %.4g) -- the tooth law is not periodic there\n", maxJumpC, boundC );
            return 1;
        }
        printf( "contact: sweeps smooth: radial max step %.3e N, circumferential %.3e N "
                "(crossing th = +/-pi)\n", maxJump, maxJumpC );
    } else {
        printf( "contact: radial sweep smooth: max step %.3e N (no drive sprocket to sweep)\n", maxJump );
    }
    return 0;
}

// Evaluates the tooth term at an angle, on the pitch circle: delta = 0 there,
// so the radial term is off and the tooth force is all that acts in the plane.
static double toothFT( const TrackContactParams *prm, const ModelTrack *tr,
                       const ModelTrackRoller *ro, double th ) {
    double u0[3] = { 0, 0, 0 };
    double d[3] = { ro->radius*cos(th), 0, ro->radius*sin(th) };
    TrkPairForce pf;
    trkPairForce( prm, tr, ro, d, u0, 0, &pf );
    return pf.fT;
}

// ---------------------------------------------------------------------------
// 4: the tooth law's fixed points, slopes, amplitude and periodicity.
// ---------------------------------------------------------------------------
static int checkToothLaw( const Model *mdl, const TrackContactParams *prm ) {
    if ( mdl->ntrack == 0 ) return 0;
    const ModelTrack *tr = &mdl->track[0];
    const ModelTrackRoller *ro = NULL;
    for ( int r = 0 ; r < tr->nroller ; r++ ) if ( tr->roller[r].isDrive ) ro = &tr->roller[r];
    if ( !ro || ro->teeth <= 0 ) return 0;

    double R = ro->radius, u0[3] = { 0, 0, 0 };
    int    N = ro->teeth;
    double pitch = 2.0 * M_PI / N;

    double eps = 1e-6;
    struct { const char *what; double th; int wantSign; } pts[] = {
        { "pocket centre", prm->toothPhase,               -1 },   // restoring: stable
        { "tooth tip",     prm->toothPhase + pitch/2,     +1 },   // repelling: unstable
    };

    for ( int i = 0 ; i < 2 ; i++ ) {
        double f0 = toothFT( prm, tr, ro, pts[i].th );
        if ( fabs( f0 ) > 1e-9 * prm->fSkip ) {
            printf( "contact: FAIL: tooth force at the %s is %.4g, expected 0\n", pts[i].what, f0 );
            return 1;
        }
        double slope = ( toothFT( prm, tr, ro, pts[i].th + eps ) - toothFT( prm, tr, ro, pts[i].th - eps ) ) / ( 2*eps );
        if ( slope * pts[i].wantSign <= 0 ) {
            printf( "contact: FAIL: tooth force slope at the %s is %.4g, expected sign %+d "
                    "(a pocket must restore, a tip must repel)\n", pts[i].what, slope, pts[i].wantSign );
            return 1;
        }
    }

    // Quarter pitch is the peak: |fT| = fSkip exactly.
    double peak = fabs( toothFT( prm, tr, ro, prm->toothPhase + pitch/4 ) );
    if ( fabs( peak - prm->gain * prm->fSkip ) > 1e-9 * prm->fSkip ) {
        printf( "contact: FAIL: peak tooth force is %.6g, expected fSkip = %.6g\n",
                peak, prm->gain * prm->fSkip );
        return 1;
    }

    // Periodic at the pocket pitch, to machine precision, at an arbitrary
    // phase (not a fixed point, where equality would be trivial).
    double thA = prm->toothPhase + 0.3*pitch;
    double dPer = fabs( toothFT( prm, tr, ro, thA ) - toothFT( prm, tr, ro, thA + pitch ) );
    if ( dPer > 1e-9 * prm->fSkip ) {
        printf( "contact: FAIL: tooth force is not periodic at 2*pi/%d: differs by %.4g\n", N, dPer );
        return 1;
    }

    // Continuous across the atan2 branch cut. This is the property the
    // sinusoid buys for free and an explicit nearest-pocket law would have to
    // get right by hand.
    double dCut = fabs( toothFT( prm, tr, ro, M_PI - 1e-9 ) - toothFT( prm, tr, ro, -M_PI + 1e-9 ) );
    if ( dCut > 1e-6 * prm->fSkip ) {
        printf( "contact: FAIL: tooth force jumps by %.4g across th = +/-pi\n", dCut );
        return 1;
    }
    
    printf( "contact: tooth law: %d pockets at %.6f rad, zero and restoring at the pocket, "
            "zero and repelling at the tip, peak %.0f N, periodic and branch-cut clean\n",
            N, pitch, peak );
    return 0;
}

// ---------------------------------------------------------------------------
// 5: design-pose regression on the path-defining pulleys.
//
// The belt path is built tangent to circles of the declared radii, so the
// design pose ought to be the zero-force pose for the two 'end' rollers. It
// very nearly is -- but NOT because delta == 0. The loader takes each shoe's
// direction from the chord between pins while taking its length from the ARC
// spacing ds, and on a wrap arc the true chord 2R*sin(ds/2R) is shorter than
// ds, so every link overshoots and the reconstructed pins sit a few mm OUTSIDE
// the pitch circle. The radial force is zero because the one-sided clamp
// fires. Assert exactly that, and separately that the pins have not drifted
// far -- a regression that threw the band off the pulleys entirely would
// otherwise still "pass".
// ---------------------------------------------------------------------------
static int checkDesignPose( const Model *mdl, const TrackContactParams *prm ) {
    if ( mdl->ntrack == 0 ) return 0;
    static double Xa[ MODEL_MAX_BODIES ][6][6];
    static double vb[ MODEL_MAX_BODIES ][6];
    static double qd0[ MODEL_MAX_V ];
    memset( qd0, 0, sizeof qd0 );
    denseKinematics( mdl, mdl->q0, qd0, Xa, vb );

    double worstDelta = -1e30, worstClear = 0;
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[t];
        for ( int r = 0 ; r < tr->nroller ; r++ ) {
            const ModelTrackRoller *ro = &tr->roller[r];
            if ( !ro->isEnd ) continue;             // road wheels are known to interpenetrate
            int s = ro->body;
            double minClear = 1e30;                 // closest approach of any pin to THIS pulley
            double Es[3][3], c[3];
            for ( int a = 0 ; a < 3 ; a++ ) for ( int b = 0 ; b < 3 ; b++ ) Es[a][b] = Xa[s][a][b];
            xformOrigin( Xa[s], c );

            for ( int i = 0 ; i < tr->shoes ; i++ ) {
                int j = tr->shoe0 + i;
                double p[3], rel[3], d[3];
                xformOrigin( Xa[j], p );
                for ( int k = 0 ; k < 3 ; k++ ) rel[k] = p[k] - c[k];
                for ( int k = 0 ; k < 3 ; k++ )
                    d[k] = Es[k][0]*rel[0] + Es[k][1]*rel[1] + Es[k][2]*rel[2];

                double rho = sqrt( d[0]*d[0] + d[2]*d[2] );
                double delta = ro->radius - rho;
                if ( delta > worstDelta ) worstDelta = delta;
                if ( -delta < minClear ) minClear = -delta;

                double u0[3] = { 0, 0, 0 };
                TrkPairForce pf;
                trkPairForce( prm, tr, ro, d, u0, 0, &pf );
                if ( pf.fN != 0.0 ) {
                    printf( "contact: FAIL: design pose has a nonzero radial force: track '%s' "
                            "roller body %d vs shoe %d, delta = %.6g, fN = %.6g\n",
                            tr->name, s, j, delta, pf.fN );
                    return 1;
                }
            }

            // The belt was built tangent to THIS circle, so some pin must
            // still be hugging it. Measuring the CLOSEST approach is the
            // meaningful test; the largest standoff is not, because a pin one
            // link past a tangent point is legitimately s^2/(2R) away -- 0.046
            // m on the m113 sprocket -- purely because a straight run leaves a
            // circle quadratically.
            //
            // The bound has to be geometric rather than a fixed number of
            // millimetres, because how far a chain of chords can sit off a
            // circle depends entirely on how long a chord is relative to the
            // radius. One chord's sagitta, linkLen^2/(8R), is the natural
            // scale: 11.5 mm on the m113 sprocket (0.150 m links on a 0.245 m
            // radius) but 108 mm on track_demo, whose 0.464 m links on a 0.25
            // m radius are placeholder geometry the model file admits to.
            double sagitta = tr->linkLen * tr->linkLen / ( 8.0 * ro->radius );
            if ( minClear > worstClear ) worstClear = minClear;
            if ( minClear > sagitta ) {
                printf( "contact: FAIL: no design-pose pin comes within one chord sagitta (%.4g m) "
                        "of roller body %d -- closest is %.4g m, so the belt geometry has regressed\n",
                        sagitta, s, minClear );
                return 1;
            }
        }
    }

    if ( worstDelta > 0 ) {
        printf( "contact: FAIL: design pose penetrates a path-defining pulley by %.6g m\n", worstDelta );
        return 1;
    }
    printf( "contact: design pose: no penetration of any path-defining pulley (worst delta %.3g m), "
            "every band still hugs its pulleys (worst closest approach %.3g m), all radial forces zero\n",
            worstDelta, worstClear );
    return 0;
}

// ---------------------------------------------------------------------------
// 6: the drive-torque path, i.e. that the [p x F; F] convention really does
// deliver the tooth force as torque about the sprocket axle.
//
// Two independent routes to the same number. The assembled route reads the
// sprocket's fext 6-vector, whose moment is about the BASE ORIGIN, and shifts
// it to the axle: M_c = M_0 - c x F, then projects on the axle direction. The
// direct route never leaves roller coordinates and just sums (d x f)_y over
// the pairs. If the moment reference point were wrong -- the single easiest
// mistake to make with this convention -- the two would disagree while the
// wrench-balance check in 1 kept passing, because a wrong reference point
// still cancels between the shoe and the roller.
// ---------------------------------------------------------------------------
static int checkDriveTorque( const Model *mdl, const TrackContactParams *prm ) {
    if ( mdl->ntrack == 0 ) return 0;
    static double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ];
    static double Xa[ MODEL_MAX_BODIES ][6][6], vb[ MODEL_MAX_BODIES ][6];
    static double fext[ MODEL_MAX_BODIES * 6 ];

    double worstRel = 0, reported = 0;
    for ( int t = 0 ; t < 200 ; t++ ) {
        randomState( mdl, q, qd );
        denseKinematics( mdl, q, qd, Xa, vb );
        memset( fext, 0, mdl->nbod * 6 * sizeof *fext );
        trackContactFext( mdl, prm, Xa, vb, fext );

        for ( int b = 0 ; b < mdl->ntrack ; b++ ) {
            const ModelTrack *tr = &mdl->track[b];
            for ( int r = 0 ; r < tr->nroller ; r++ ) {
                const ModelTrackRoller *ro = &tr->roller[r];
                if ( !ro->isDrive ) continue;
                int s = ro->body;

                double Es[3][3], c[3];
                for ( int a = 0 ; a < 3 ; a++ ) for ( int e = 0 ; e < 3 ; e++ ) Es[a][e] = Xa[s][a][e];
                xformOrigin( Xa[s], c );

                // Assembled: shift the base-origin moment to the axle, then
                // project onto the axle direction (roller local y in world).
                const double *fx = fext + s*6;
                double Mc[3];
                Mc[0] = fx[0] - ( c[1]*fx[5] - c[2]*fx[4] );
                Mc[1] = fx[1] - ( c[2]*fx[3] - c[0]*fx[5] );
                Mc[2] = fx[2] - ( c[0]*fx[4] - c[1]*fx[3] );
                double tqAssembled = 0;
                for ( int k = 0 ; k < 3 ; k++ ) tqAssembled += Mc[k] * Es[1][k];

                // Direct: sum the per-pair moment in roller coordinates. The
                // force on the ROLLER is -f, so its moment about the axle is
                // -(d x f)_y = -(d[2]*f[0] - d[0]*f[2]).
                double ws[3], vs[3];
                for ( int k = 0 ; k < 3 ; k++ ) {
                    ws[k] = Es[0][k]*vb[s][0] + Es[1][k]*vb[s][1] + Es[2][k]*vb[s][2];
                    vs[k] = Es[0][k]*vb[s][3] + Es[1][k]*vb[s][4] + Es[2][k]*vb[s][5];
                }
                double tqDirect = 0, scale = 0;
                for ( int i = 0 ; i < tr->shoes ; i++ ) {
                    int j = tr->shoe0 + i;
                    double p[3], rel[3], d[3], uw[3], u[3];
                    xformOrigin( Xa[j], p );
                    for ( int k = 0 ; k < 3 ; k++ ) rel[k] = p[k] - c[k];
                    for ( int k = 0 ; k < 3 ; k++ )
                        d[k] = Es[k][0]*rel[0] + Es[k][1]*rel[1] + Es[k][2]*rel[2];
                    for ( int k = 0 ; k < 3 ; k++ )
                        uw[k] = Xa[j][0][k]*vb[j][3] + Xa[j][1][k]*vb[j][4] + Xa[j][2][k]*vb[j][5];
                    uw[0] -= vs[0] + ws[1]*rel[2] - ws[2]*rel[1];
                    uw[1] -= vs[1] + ws[2]*rel[0] - ws[0]*rel[2];
                    uw[2] -= vs[2] + ws[0]*rel[1] - ws[1]*rel[0];
                    for ( int k = 0 ; k < 3 ; k++ )
                        u[k] = Es[k][0]*uw[0] + Es[k][1]*uw[1] + Es[k][2]*uw[2];

                    TrkPairForce pf;
                    if ( !trkPairForce( prm, tr, ro, d, u, 0, &pf ) ) continue;
                    double mY = d[2]*pf.f[0] - d[0]*pf.f[2];
                    tqDirect -= mY;
                    scale    += fabs( mY );
                }

                double rel = scale > 0 ? fabs( tqAssembled - tqDirect ) / scale : 0;
                if ( rel > worstRel ) worstRel = rel;
                if ( scale > reported ) reported = scale;
                if ( rel > 1e-9 ) {
                    printf( "contact: FAIL: sprocket axle torque disagrees: %.6g assembled from fext "
                            "vs %.6g summed directly (relative %.3e) -- the moment reference point "
                            "in the fext convention is wrong\n", tqAssembled, tqDirect, rel );
                    return 1;
                }
            }
        }
    }
    printf( "contact: drive torque: axle moment from the assembled fext matches the direct sum "
            "to %.3e relative (torques up to %.3g N.m)\n", worstRel, reported );
    return 0;
}

// ---------------------------------------------------------------------------
// 7: passivity. The velocity-dependent part of the law must never do work on
// the system.
//
// A contact pair delivers power F.u into the bodies, with F the force on the
// shoe and u the shoe's velocity relative to the roller at the contact point.
// Splitting the law by evaluating it at the true u and again at u = 0 isolates
// everything velocity-dependent -- the radial and tooth dampers, the lateral
// damper, and friction, which vanishes at u = 0 by construction -- and that
// part must dissipate at every state, with no tolerance.
//
// This is where the one-sided clamp on f_n earns its keep: without it, the
// radial damper pulls a separating shoe back and injects energy, which shows
// up here as a positive power.
// ---------------------------------------------------------------------------
static int checkPassivity( const Model *mdl, const TrackContactParams *prm ) {
    if ( mdl->ntrack == 0 ) return 0;
    const ModelTrack *tr = &mdl->track[0];
    double worst = 0;

    for ( int t = 0 ; t < 200000 ; t++ ) {
        const ModelTrackRoller *ro = &tr->roller[ ( t / 977 ) % tr->nroller ];
        // Sweep the pin over a band straddling the surface, and the relative
        // velocity over a range that reaches well past vEps in every
        // direction, so separation, approach, spin and lateral slip all occur.
        double d[3], u[3];
        d[0] = ro->radius * ( 1.0 + 0.15*frand2() );
        d[1] = 0.05 * frand2();
        d[2] = ro->radius * ( 0.15*frand2() );
        for ( int k = 0 ; k < 3 ; k++ ) u[k] = 5.0 * frand2();

        TrkPairForce pf, p0;
        double uz[3] = { 0, 0, 0 };
        trkPairForce( prm, tr, ro, d, u,  0, &pf );
        trkPairForce( prm, tr, ro, d, uz, 0, &p0 );

        double power = 0, mag = 0;
        for ( int k = 0 ; k < 3 ; k++ ) {
            power += ( pf.f[k] - p0.f[k] ) * u[k];
            mag   += fabs( pf.f[k] - p0.f[k] ) * fabs( u[k] );
        }
        if ( power > worst ) worst = power;
        if ( power > 1e-12 * ( mag > 1 ? mag : 1 ) ) {
            printf( "contact: FAIL: velocity-dependent force does %.6g W of work at "
                    "d = (%.4f, %.4f, %.4f), u = (%.3f, %.3f, %.3f) -- the law is not passive\n",
                    power, d[0], d[1], d[2], u[0], u[1], u[2] );
            return 1;
        }
    }
    printf( "contact: passivity: velocity-dependent force dissipates at every sampled state "
            "(worst power %.3e W, dt %.0e)\n", worst, prm->dt );
    return 0;
}

// ===========================================================================
// 8, 9, 10, 10b: the ROAD-WHEEL FACE law.
//
// Every check above drives trkPairForce, which since the face primitive landed
// is the SPROCKET AND IDLER path only. A road wheel never reaches it, so all
// of them stayed clean while the face law was free to do as it liked --
// checkPassivity in particular printed "worst power 0.000e+00 W" for a model
// whose face friction was injecting 5e6 J over a four-second settle, because
// the states it sampled went through a function the wheels no longer use.
// The first three drive trkFaceForce directly, the same way; 10b drives
// trkFaceRoller over a bent joint, which no single-shoe state can pose.
// ===========================================================================

// Any non-'end' roller will do; returns 0 if the model has no road wheels.
static const ModelTrack *faceFixture( const Model *mdl, const ModelTrackRoller **roOut ) {
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[ t ];
        for ( int r = 0 ; r < tr->nroller ; r++ )
            if ( !tr->roller[ r ].isEnd ) { *roOut = &tr->roller[ r ]; return tr; }
    }
    return 0;
}

// An axle position straddling the face in all three directions, and velocities
// reaching well past vEps, so approach, separation, spin-up and lateral slip
// all occur. Along the face it reaches a link and a half past both ends: that
// is where the axle sits over a convex joint, and where the patch's tail is all
// a shoe holds.
static void randomFaceState( const ModelTrack *tr, const ModelTrackRoller *ro,
                             double c[3], double uc[3], double us[3] ) {
    double runZ = tr->padZ + tr->thickness;
    c[0] = tr->linkLen * ( 0.5 + 2.0*frand2() );
    c[1] = 0.05 * frand2();
    c[2] = runZ + ro->radius * ( 1.0 + 0.20*frand2() );
    for ( int k = 0 ; k < 3 ; k++ ) { uc[k] = 5.0 * frand2(); us[k] = 5.0 * frand2(); }
}

// ---------------------------------------------------------------------------
// The face's elastic potential, written out again here rather than through the
// header's patch helpers -- it is these the checks below hold the law to.
//
// The depth at a point of the face is the power of the point, (R^2 - rho^2)/2R,
// and the energy density e(g) = Sum c_m g^m, m = 3/2 .. 9/2, with c_m chosen so
// a whole straight patch stores the series of 1/2 kn delta^2 in delta' (see the
// note above trkFaceForce). Here the coefficients come from the Beta integrals
// written out, and the face integral from the table integrals of
// (a^2 - s^2)^m in s, built up by their own reduction; the header works in
// u = s/a and normalises by its own K_m(1). The two only agree if both are
// right.
// ---------------------------------------------------------------------------
static void faceDensity( double R, double kn, double c[5] ) {
    static const double TAU[5]  = { 0, 1.0, 1.0, 1.25, 1.75 };
    static const double BETA[5] = { 0, 3*M_PI/8, 5*M_PI/16, 35*M_PI/128, 63*M_PI/256 };
    for ( int k = 1 ; k <= 4 ; k++ )
        c[k] = 0.5 * kn * TAU[k] / ( pow( R, k - 1 ) * sqrt( 2.0 * R ) * BETA[k] );
    c[0] = 0;
}

static double faceE( double g, const double c[5] ) {
    if ( g <= 0 ) return 0;
    double e = 0;
    for ( int k = 1 ; k <= 4 ; k++ ) e += c[k] * pow( g, k + 0.5 );
    return e;
}

// J_m(s) = Int (a^2 - s^2)^m ds for m = 1/2 .. 9/2 (J[0] .. J[4]).
static void faceTableJ( double s, double a, double J[5] ) {
    double r = a*a - s*s;
    if ( r < 0 ) r = 0;
    double q = s / a;
    if ( q > 1 ) q = 1;
    if ( q < -1 ) q = -1;
    J[0] = 0.5 * ( s * sqrt( r ) + a*a * asin( q ) );
    for ( int k = 1 ; k <= 4 ; k++ ) {
        double m = k + 0.5;
        J[k] = ( s * pow( r, m ) + 2.0 * m * a*a * J[k-1] ) / ( 2.0 * m + 1.0 );
    }
}

static double facePatchU( double x, double z, double L, double R, double kn ) {
    double a  = sqrt( ( R - z ) * ( R + z ) );
    double s0 = -x, s1 = L - x;
    s0 = s0 < -a ? -a : s0 > a ? a : s0;
    s1 = s1 < -a ? -a : s1 > a ? a : s1;
    double c[5], J0[5], J1[5], U = 0;
    faceDensity( R, kn, c );
    faceTableJ( s0, a, J0 ); faceTableJ( s1, a, J1 );
    for ( int k = 1 ; k <= 4 ; k++ ) U += c[k] * pow( 2.0 * R, -( k + 0.5 ) ) * ( J1[k] - J0[k] );
    return U;
}

// The same integral by brute force, straight from its definition: the density
// at the power-of-the-point depth, summed along the face by Simpson's rule.
static double facePatchQuad( double x, double z, double L, double R, double kn, int n ) {
    double c[5];
    faceDensity( R, kn, c );
    double h = L / n, sum = 0;
    for ( int i = 0 ; i <= n ; i++ ) {
        double s = i * h - x;
        double g = ( ( R - z ) * ( R + z ) - s*s ) / ( 2.0 * R );
        sum += faceE( g, c ) * ( i == 0 || i == n ? 1 : ( i & 1 ) ? 4 : 2 );
    }
    return sum * h / 3.0;
}

// The whole face potential at an axle position in the shoe's frame: the patch,
// plus the guide horn's 1/2 kLat c_y^2 on its own fixed-width share.
static double faceU( const ModelTrack *tr, const ModelTrackRoller *ro,
                     const TrackContactParams *prm, const double c[3] ) {
    double runZ = tr->padZ + tr->thickness;
    double d = c[2] - runZ;
    if ( d <= 0 ) return 0;
    double delta = ro->radius - d;
    if ( delta <= 0 ) return 0;

    double fade = prm->faceFade * tr->linkLen;
    double a = ( c[0] + fade ) / ( 2*fade );
    double b = ( c[0] - tr->linkLen + fade ) / ( 2*fade );
    double sa = a <= 0 ? 0 : a >= 1 ? 1 : a*a*( 3 - 2*a );
    double sb = b <= 0 ? 0 : b >= 1 ? 1 : b*b*( 3 - 2*b );
    double wLat = sa * ( 1 - sb );

    double kn   = prm->gain * tr->kn;
    double kLat = prm->gain * prm->kLatFrac * tr->kn;
    return facePatchU( c[0], d, tr->linkLen, ro->radius, kn ) + 0.5*kLat*c[1]*c[1]*wLat;
}

// ---------------------------------------------------------------------------
// 8: the straight run, as an identity rather than through a model. Shoes tile
// the band end to end, so one world point is at local x on one shoe, x -
// linkLen on the next and x + linkLen on the previous. Along a straight run the
// patch must be shared out EXACTLY -- energy shares and pressure shares each
// summing to 1 and the tangential terms cancelling -- or support is dropped or
// doubled at every pin. And what they sum TO must be the plain 1/2 kn delta^2
// that kn was calibrated against, force kn*delta, to within the truncation of
// the density's series: 21/8 (delta'/R)^4 of the energy at leading order, and
// about three times that of the force (3 and 10 (delta'/R)^4 are allowed, for
// the orders after it). At every depth: from a patch far narrower than the fade
// it replaced to as deep as a band may go before the sim calls it crushed.
//
// The guide horn's fixed-width share is held to the same identity, and its
// slope to central differences, since that slope is half its gradient.
// ---------------------------------------------------------------------------
static int checkFacePartition( const Model *mdl, const TrackContactParams *prm ) {
    const ModelTrackRoller *ro;
    const ModelTrack *tr = faceFixture( mdl, &ro );
    if ( !tr ) return 0;

    double L = tr->linkLen, R = ro->radius, kn = prm->gain * tr->kn;
    // The last is a fifth of the radius, as deep as src/sim/main.c lets a band
    // get before calling it crushed -- 61 mm on m113, where the patch is wider
    // than a whole link.
    const double DEPTH[] = { 1e-6, 2e-4, 1e-3, 4.4e-3, 1.5e-2, 0.2 * R };
    double worstW = 0, worstN = 0, worstX = 0, worstU = 0, worstF = 0, kAt44 = 0;

    for ( size_t di = 0 ; di < sizeof DEPTH / sizeof *DEPTH ; di++ ) {
        double z = R - DEPTH[ di ], delta = R - z;     // the depth z actually encodes
        double e4 = pow( delta * ( R + z ) / ( 2.0*R*R ), 4 );   // (delta'/R)^4
        for ( int i = 0 ; i <= 20000 ; i++ ) {
            double x = L * ( (double)i / 20000.0 );     // one full link
            double sW = 0, sN = 0, sX = 0, sU = 0, sF = 0;
            for ( int k = -8 ; k <= 8 ; k++ ) {         // every shoe the patch can reach
                TrkPatch p;
                trkFacePatch( x + k*L, z, L, R, kn, &p );
                sW += p.W; sN += p.wN; sX += p.dUdx;
                sU += p.U; sF += p.dUdd * z / R;
            }
            if ( fabs( sW - 1.0 ) > worstW ) worstW = fabs( sW - 1.0 );
            if ( fabs( sN - 1.0 ) > worstN ) worstN = fabs( sN - 1.0 );
            // The tangential terms against the normal force they ride on.
            if ( fabs( sX ) / ( kn * delta ) > worstX ) worstX = fabs( sX ) / ( kn * delta );
            // The calibration, in units of its own truncation.
            double eU = fabs( sU / ( 0.5 * kn * delta * delta ) - 1.0 ) / ( 3.0 * e4 + 1e-12 );
            double eF = fabs( sF / ( kn * delta ) - 1.0 ) / ( 10.0 * e4 + 1e-12 );
            if ( eU > worstU ) worstU = eU;
            if ( eF > worstF ) worstF = eF;
            if ( DEPTH[ di ] == 4.4e-3 && i == 0 ) kAt44 = fabs( sF / ( kn * delta ) - 1.0 );
        }
    }
    if ( worstW > 1e-12 || worstN > 1e-12 || worstX > 1e-12 ) {
        printf( "contact: FAIL: the face patch is not shared out exactly along a straight run "
                "(worst |sum W - 1| %.3e, |sum wN - 1| %.3e, |sum dU/dx| %.3e of kn*delta)\n",
                worstW, worstN, worstX );
        return 1;
    }
    if ( worstU > 1.0 || worstF > 1.0 ) {
        printf( "contact: FAIL: a straight face no longer stores 1/2 kn delta^2 (%.3g of the "
                "series' truncation) or pushes kn*delta (%.3g of it)\n", worstU, worstF );
        return 1;
    }

    double fade = prm->faceFade * L;
    double worstSum = 0, worstSlope = 0, worstD = 0;
    for ( int i = 0 ; i <= 20000 ; i++ ) {
        double x = L * ( (double)i / 20000.0 );
        double sum = 0, slope = 0;
        for ( int k = -3 ; k <= 3 ; k++ ) {
            double dw, w = trkFaceW( x + k*L, L, fade, &dw );
            sum += w; slope += dw;
        }
        if ( fabs( sum - 1.0 ) > worstSum )   worstSum   = fabs( sum - 1.0 );
        if ( fabs( slope )     > worstSlope ) worstSlope = fabs( slope );

        double h = 1e-6 * L, dw;
        trkFaceW( x, L, fade, &dw );
        double fd = ( trkFaceW( x + h, L, fade, 0 ) - trkFaceW( x - h, L, fade, 0 ) ) / ( 2*h );
        double err = fabs( dw - fd ) * fade;             // scaled by the 1/fade slope
        if ( err > worstD ) worstD = err;
    }
    if ( worstSum > 1e-12 || worstSlope > 1e-9 ) {
        printf( "contact: FAIL: guide-horn shares do not partition unity across a joint "
                "(worst |sum - 1| %.3e, worst |sum of slopes| %.3e)\n", worstSum, worstSlope );
        return 1;
    }
    if ( worstD > 1e-5 ) {
        printf( "contact: FAIL: guide-horn share slope disagrees with central differences by "
                "%.3e relative\n", worstD );
        return 1;
    }
    printf( "contact: face: along a straight run the patch is shared out exactly at every depth "
            "(|sum W - 1| %.3e, |sum wN - 1| %.3e, tangential %.3e of kn*delta) and is the "
            "linear law kn*delta to within its series (%.2e off at 4.4 mm); guide shares "
            "partition unity (%.3e, slopes %.3e, dw to central differences %.3e)\n",
            worstW, worstN, worstX, kAt44, worstSum, worstSlope, worstD );
    return 0;
}

// ---------------------------------------------------------------------------
// 9: force = grad U for the face law, by finite difference against the
// INDEPENDENTLY WRITTEN potential above -- and that potential checked in turn
// against brute-force quadrature of its own definition, so a slip in either
// closed form shows up as a disagreement rather than as two matching errors.
// U is a sum over faces of integrals that end at the face's own ends, so the
// gradient has a tangential term (the energy density at the two ends) beside
// the normal one; that is the same shape as the sprocket tooth law's missing
// g'(delta)*U0 term, and it is worth testing at a state rather than waiting
// for a trajectory to notice. trkFaceForce reports the force ON THE SHOE,
// which is +grad U, not -grad U.
// ---------------------------------------------------------------------------
static int checkFaceGradient( const Model *mdl, const TrackContactParams *prm ) {
    const ModelTrackRoller *ro;
    const ModelTrack *tr = faceFixture( mdl, &ro );
    if ( !tr ) return 0;

    // Elastic only: dampers and friction are not gradients of anything.
    TrackContactParams sp = *prm;
    sp.enableFriction = 0;
    sp.zeta           = 0;
    double kn = sp.gain * tr->kn, runZ = tr->padZ + tr->thickness;

    // The closed form against quadrature, over the same states.
    double worstQ = 0;
    for ( int t = 0 ; t < 300 ; t++ ) {
        double c[3], ua[3], ub[3];
        randomFaceState( tr, ro, c, ua, ub );
        double z = c[2] - runZ, delta = ro->radius - z;
        if ( delta <= 0 || z <= 0 ) continue;
        double uC = facePatchU( c[0], z, tr->linkLen, ro->radius, kn );
        double uQ = facePatchQuad( c[0], z, tr->linkLen, ro->radius, kn, 40000 );
        double s  = 0.5 * kn * delta * delta;          // the full patch's energy
        if ( fabs( uC - uQ ) / s > worstQ ) worstQ = fabs( uC - uQ ) / s;
    }
    if ( worstQ > 1e-7 ) {
        printf( "contact: FAIL: the face potential's closed form disagrees with quadrature by "
                "%.3e of the full patch energy\n", worstQ );
        return 1;
    }

    double worst = 0, scale = 0;
    int tested = 0, nearKink = 0;

    for ( int t = 0 ; t < 200000 ; t++ ) {
        double c[3], ua[3], ub[3], zero[3] = { 0, 0, 0 };
        randomFaceState( tr, ro, c, ua, ub );

        TrkFaceForce ff;
        if ( !trkFaceForce( &sp, tr, ro, c, zero, zero, 0, &ff ) ) continue;
        // Skip first touch, where the one-sided cut makes a central difference
        // meaningless.
        if ( ff.delta < 1e-4 ) continue;
        tested++;

        // The difference quotient has two errors of its own, and on a TINY
        // force -- a patch tail just reaching a face end -- a relative test
        // sees both, so each quotient is judged against them rather than
        // against nothing:
        //
        //   - truncation. U is smooth almost everywhere but not everywhere:
        //     the guide share's smoothstep has a curvature jump at each end of
        //     its fade, and the patch's force density goes as depth^(1/2), so
        //     U'' has an infinite slope where the patch edge crosses a face
        //     end. Estimated by halving the step.
        //   - roundoff. The patch energy is a difference of antiderivative
        //     values the size of the WHOLE patch's 1/2 kn delta^2 -- 4.5 kJ at
        //     60 mm on m113 -- while a tail holds micro-joules of it, so the
        //     quotient carries eps * 1/2 kn delta^2 / h of noise, ~1e-5 N.
        //
        // A law missing a term misses by a margin that shrinks with neither.
        double h = 1e-7;
        double rnd = 64.0 * DBL_EPSILON * ( 0.5 * kn * ff.delta * ff.delta
                   + 0.5 * sp.kLatFrac * kn * c[1] * c[1] ) / h;
        for ( int k = 0 ; k < 3 ; k++ ) {
            double cp[3], cm[3], cp2[3], cm2[3];
            for ( int j = 0 ; j < 3 ; j++ ) { cp[j] = cm[j] = cp2[j] = cm2[j] = c[j]; }
            cp[k] += h; cm[k] -= h; cp2[k] += 0.5*h; cm2[k] -= 0.5*h;
            double fd1 = ( faceU( tr, ro, &sp, cp )  - faceU( tr, ro, &sp, cm )  ) / ( 2*h );
            double fd  = ( faceU( tr, ro, &sp, cp2 ) - faceU( tr, ro, &sp, cm2 ) ) / h;
            double own = 4.0 * fabs( fd1 - fd ) + rnd;
            double err = fabs( ff.fCons[k] - fd );
            double s   = fabs( fd ) > 1 ? fabs( fd ) : 1.0;
            if ( fabs( fd ) > scale ) scale = fabs( fd );
            if ( own > 1e-6 * s ) nearKink++;
            else if ( err / s > worst ) worst = err / s;
            if ( err > 1e-5 * s + own ) {
                printf( "contact: FAIL: face elastic force disagrees with grad U in axis %d: "
                        "%.6g vs %.6g at c = (%.5f, %.5f, %.5f)\n",
                        k, ff.fCons[k], fd, c[0], c[1], c[2] );
                return 1;
            }
        }
    }
    printf( "contact: face: potential matches quadrature to %.3e; elastic force matches grad U "
            "to %.3e relative over %d loaded states, and within the difference quotient's own "
            "error at the %d components where that is the larger (force scale %.3e N)\n",
            worstQ, worst, tested, nearKink, scale );
    return 0;
}

// ---------------------------------------------------------------------------
// 10: passivity of the face law, and its friction cone.
//
// Two application points means two velocities: the conservative half acts at
// the AXLE and is conjugate to uc, friction acts at the FOOT and is conjugate
// to us. And unlike the pin law, both of those are the ROLLER against the
// shoe while the reported force is still the force ON the shoe -- so the power
// the pair delivers is -f.u, not +f.u. Getting that backwards is precisely the
// bug this check exists to catch, and it is invisible to every other check
// here: the wrench balance still cancels, the gradient is still right, and the
// design pose is still clean, because at rest there is no slip to be wrong
// about.
// ---------------------------------------------------------------------------
static int checkFacePassivity( const Model *mdl, const TrackContactParams *prm ) {
    const ModelTrackRoller *ro;
    const ModelTrack *tr = faceFixture( mdl, &ro );
    if ( !tr ) return 0;

    double worst = 0, worstCone = 0;
    int tested = 0;

    for ( int t = 0 ; t < 200000 ; t++ ) {
        double c[3], uc[3], us[3], zero[3] = { 0, 0, 0 };
        randomFaceState( tr, ro, c, uc, us );

        TrkFaceForce ff, f0;
        if ( !trkFaceForce( prm, tr, ro, c, uc, us, 0, &ff ) ) continue;
        trkFaceForce( prm, tr, ro, c, zero, zero, 0, &f0 );
        tested++;

        double power = 0, mag = 0;
        for ( int k = 0 ; k < 3 ; k++ ) {
            power -= ( ff.fCons[k] - f0.fCons[k] ) * uc[k];
            power -= ( ff.fFric[k] - f0.fFric[k] ) * us[k];
            mag   += fabs( ff.fCons[k] - f0.fCons[k] ) * fabs( uc[k] )
                   + fabs( ff.fFric[k] - f0.fFric[k] ) * fabs( us[k] );
        }
        if ( power > worst ) worst = power;
        if ( power > 1e-12 * ( mag > 1 ? mag : 1 ) ) {
            printf( "contact: FAIL: the face law does %.6g W of work at c = (%.4f, %.4f, %.4f), "
                    "uc = (%.3f, %.3f, %.3f), us = (%.3f, %.3f, %.3f) -- it is not passive\n",
                    power, c[0], c[1], c[2], uc[0], uc[1], uc[2], us[0], us[1], us[2] );
            return 1;
        }

        // The cone, on the same states. Friction must also stay in the face
        // plane, or it would modulate the load it is itself proportional to.
        if ( ff.fFric[2] != 0 ) {
            printf( "contact: FAIL: face friction has a normal component of %.6g N\n", ff.fFric[2] );
            return 1;
        }
        double ftMag = sqrt( ff.fFric[0]*ff.fFric[0] + ff.fFric[1]*ff.fFric[1] );
        double lim   = tr->mu * ff.fN;
        double fS    = ff.fN > 1 ? ff.fN : 1.0;
        if ( ( ftMag - lim ) / fS > worstCone ) worstCone = ( ftMag - lim ) / fS;
        if ( ftMag - lim > 1e-9 * fS ) {
            printf( "contact: FAIL: face friction %.6g N exceeds the cone mu*fN = %.6g N\n",
                    ftMag, lim );
            return 1;
        }
    }
    printf( "contact: face: velocity-dependent force dissipates at every sampled state (worst "
            "power %.3e W over %d loaded states, dt %.0e); friction inside the cone (worst "
            "excess %.3e)\n", worst, tested, prm->dt, worstCone );
    return 0;
}

// ---------------------------------------------------------------------------
// 10b: a road wheel over a BENT joint, through the assembled band.
//
// Every check above poses an axle against ONE shoe, so every one of them would
// pass a law that cannot carry a wheel across a bend -- and the old law could
// not: its per-shoe weights were complementary only while adjacent shoes were
// collinear, so over a convex joint both faded to nothing and the wheel fell
// through the band (a step lip, 0.18 m), while over a concave one they
// overlapped by a fixed amount that had nothing to do with how much face was
// pressed. Nothing at a single shoe can see either; it takes two shoes at an
// angle with a wheel between them.
//
// So this lays four of the model's own shoes out as a polyline with one bent
// joint in the middle -- the rest of the band parked far out of reach -- puts
// the road wheel over it, and evaluates the REAL path, trkFaceRoller, at bends
// from a 40 degree crest to a 40 degree trough. The wheel is swept along the
// band from a link before the joint to a link after it, held at a fixed TRUE
// depth: its distance to the nearest point of the running surface, whatever
// shoe that point is on.
//
// It is held to an independent reference: the same patch energy, but summed in
// the world frame over the four faces by quadrature -- no shoe frames, no
// closed forms, no shares -- and differentiated by central differences. The
// force on the wheel must be minus that gradient, at every point of every
// sweep. The old law misses it everywhere a joint is bent: by the whole force
// over a 40 degree crest on m113 and track_demo, where the wheel falls through;
// by 4.8x too much over a 23 degree crest on track_min, whose longer links keep
// the weights alive but read the depth below each face's LINE; and by 40-50% of
// kn*depth over troughs, too much or too little depending on how its fixed fade
// compares with the patch.
//
// And the physical statement it implies is asserted on its own, because it is
// the one that matters on a course: wherever the band presses into the wheel,
// the wheel is pushed back out. A wheel over a crest rests on the joint, a
// corner rather than a face, and that is softer -- the minimum support is
// reported as a fraction of kn*depth, so it can be read against the flat.
// ---------------------------------------------------------------------------
#define BEND_FACES 4

typedef struct { double o[2], t[2], n[2]; } BendFace;     // world (x, z)

// The four faces for a bend of 'bendDeg' at the origin: + is a crest (apex up
// into the wheel, the way the band drapes over a lip), - a trough.
static void bendLayout( double L, double bendDeg, BendFace f[ BEND_FACES ] ) {
    double phi = 0.5 * bendDeg * M_PI / 180.0;
    double ta[2] = { cos( phi ),  sin( phi ) };            // rising into the joint
    double tb[2] = { cos( phi ), -sin( phi ) };            // falling away from it
    for ( int i = 0 ; i < BEND_FACES ; i++ ) {
        const double *t = i < 2 ? ta : tb;
        double k = i < 2 ? -( 2 - i ) : ( i - 2 );         // -2, -1 | 0, 1 links from the joint
        f[i].t[0] = t[0]; f[i].t[1] = t[1];
        f[i].n[0] = -t[1]; f[i].n[1] = t[0];               // +z of the shoe: toward the wheel
        f[i].o[0] = k * L * t[0]; f[i].o[1] = k * L * t[1];
    }
}

// Distance from p to the nearest point of the running surface.
static double bendTrueDist( const BendFace f[ BEND_FACES ], double L, double runZ, const double p[2] ) {
    double best = 1e30;
    for ( int i = 0 ; i < BEND_FACES ; i++ ) {
        double r[2] = { p[0] - f[i].o[0] - runZ*f[i].n[0], p[1] - f[i].o[1] - runZ*f[i].n[1] };
        double x = r[0]*f[i].t[0] + r[1]*f[i].t[1];
        x = x < 0 ? 0 : x > L ? L : x;
        double dx = r[0] - x*f[i].t[0], dz = r[1] - x*f[i].t[1];
        double d = sqrt( dx*dx + dz*dz );
        if ( d < best ) best = d;
    }
    return best;
}

// The reference energy: the density integrated over every face, the depth at
// each point being the power of that point -- (R^2 - rho^2)/2R with rho its
// distance from the axle, measured between WORLD positions, with no shoe frame
// in sight. Summed with the substitution sigma = x + a*sin(theta) about each
// face's foot, under which the integrand is smooth to its ends, so a fixed
// Simpson rule is accurate to roundoff and -- with its end angles smooth in p
// -- differentiable by central differences.
static double bendRefU( const BendFace f[ BEND_FACES ], double L, double runZ, double R, double kn,
                        const double p[2] ) {
    double c[5], U = 0;
    faceDensity( R, kn, c );
    for ( int i = 0 ; i < BEND_FACES ; i++ ) {
        double o[2] = { f[i].o[0] + runZ*f[i].n[0], f[i].o[1] + runZ*f[i].n[1] };
        double r[2] = { p[0] - o[0], p[1] - o[1] };
        double x = r[0]*f[i].t[0] + r[1]*f[i].t[1];
        double z = r[0]*f[i].n[0] + r[1]*f[i].n[1];
        if ( z <= 0 || z >= R ) continue;
        double a  = sqrt( ( R - z ) * ( R + z ) );     // where the circle cuts the line
        double s0 = -x / a, s1 = ( L - x ) / a;
        s0 = s0 < -1 ? -1 : s0 > 1 ? 1 : s0;
        s1 = s1 < -1 ? -1 : s1 > 1 ? 1 : s1;
        double th0 = asin( s0 ), th1 = asin( s1 );
        const int n = 256;
        double h = ( th1 - th0 ) / n, sum = 0;
        for ( int k = 0 ; k <= n ; k++ ) {
            double th = th0 + k*h, sg = x + a * sin( th );
            double gx = o[0] + sg*f[i].t[0], gz = o[1] + sg*f[i].t[1];
            double rho2 = ( p[0] - gx )*( p[0] - gx ) + ( p[1] - gz )*( p[1] - gz );
            double e = faceE( ( R*R - rho2 ) / ( 2.0 * R ), c );
            sum += e * a * cos( th ) * ( k == 0 || k == n ? 1 : ( k & 1 ) ? 4 : 2 );
        }
        U += sum * h / 3.0;
    }
    return U;
}

typedef struct { double bend, depth, tau, F[2], Fr[2]; } BendWorst;
typedef struct { double bend, depth, tau, support; } BendLeast;

static int checkFaceBends( const Model *mdl, const TrackContactParams *prm ) {
    const ModelTrackRoller *ro;
    const ModelTrack *tr = faceFixture( mdl, &ro );
    if ( !tr ) return 0;
    if ( tr->shoes < BEND_FACES ) return 0;

    static double Xa[ MODEL_MAX_BODIES ][6][6], vb[ MODEL_MAX_BODIES ][6];
    static double fext[ MODEL_MAX_BODIES * 6 ];
    memset( vb, 0, sizeof vb );

    // Elastic only, and at rest: v is zero, so dampers and friction are too.
    TrackContactParams sp = *prm;
    sp.enableFriction = 0;
    sp.zeta           = 0;
    sp.dt             = 0;

    double L = tr->linkLen, R = ro->radius, runZ = tr->padZ + tr->thickness;
    double kn = sp.gain * tr->kn;
    int s = ro->body;

    // Parked: identity orientation 1000 m below, where every face is on the
    // wrong side of the wheel.
    double I3[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, far[3] = { 0, 0, -1000 };
    for ( int i = 0 ; i < tr->shoes ; i++ ) plux( I3, far, Xa[ tr->shoe0 + i ] );

    static const double BEND[]  = { 40, 23, 10, 4, 0, -4, -10, -23, -40 };
    static const double DEPTH[] = { 1e-3, 5e-3, 1.5e-2 };
    const int NSWEEP = 400;
    double worstErr = 0, minCrest = 1e30, minTrough = 1e30, minFlat = 1e30;
    BendWorst worst = { 0 };
    BendLeast leastSup = { 0, 0, 0, 1e30 };
    int nPts = 0;

    for ( size_t bi = 0 ; bi < sizeof BEND / sizeof *BEND ; bi++ )
    for ( size_t di = 0 ; di < sizeof DEPTH / sizeof *DEPTH ; di++ ) {
        BendFace f[ BEND_FACES ];
        bendLayout( L, BEND[ bi ], f );
        for ( int i = 0 ; i < BEND_FACES ; i++ ) {
            // Shoe frame rows are its axes in the world: x along the face, y the
            // axle direction, z toward the wheel. x cross y = z, so it is a pose.
            double E[3][3] = { { f[i].t[0], 0, f[i].t[1] }, { 0, 1, 0 }, { f[i].n[0], 0, f[i].n[1] } };
            double o[3] = { f[i].o[0], 0, f[i].o[1] };
            plux( E, o, Xa[ tr->shoe0 + i ] );
        }
        double target = R - DEPTH[ di ];

        for ( int k = 0 ; k <= NSWEEP ; k++ ) {
            // The axle at x = tau, raised until its nearest point of the band is
            // exactly 'target' away. Bisection: the distance is 0 on the band
            // directly below and grows past target well above it.
            double tau = -L + 2.0 * L * k / NSWEEP;
            double lo = -L, hi = 2.0;
            for ( int i = 0 ; i < BEND_FACES ; i++ ) {          // the band directly below
                double xi = ( tau - f[i].o[0] ) / f[i].t[0];
                if ( xi >= 0 && xi <= L ) {
                    double zi = f[i].o[1] + xi * f[i].t[1] + runZ * f[i].n[1];
                    if ( zi > lo ) lo = zi;
                }
            }
            for ( int it = 0 ; it < 200 ; it++ ) {
                double mid = 0.5 * ( lo + hi ), p[2] = { tau, mid };
                if ( bendTrueDist( f, L, runZ, p ) < target ) lo = mid; else hi = mid;
            }
            double p[2] = { tau, 0.5 * ( lo + hi ) };

            double cw[3] = { p[0], 0, p[1] };
            plux( I3, cw, Xa[ s ] );
            memset( fext, 0, mdl->nbod * 6 * sizeof *fext );
            trkFaceRoller( &sp, tr, ro, Xa, vb, trkRimMassInv( mdl, ro ), fext );
            double F[2] = { fext[ s*6 + 3 ], fext[ s*6 + 5 ] };   // on the wheel, world

            // The reference force on the wheel is -grad U.
            double h = 1e-7, Fr[2];
            for ( int a = 0 ; a < 2 ; a++ ) {
                double pp[2] = { p[0], p[1] }, pm[2] = { p[0], p[1] };
                pp[a] += h; pm[a] -= h;
                Fr[a] = -( bendRefU( f, L, runZ, R, kn, pp ) - bendRefU( f, L, runZ, R, kn, pm ) ) / ( 2*h );
            }
            double scale = kn * DEPTH[ di ];
            double err = sqrt( ( F[0]-Fr[0] )*( F[0]-Fr[0] ) + ( F[1]-Fr[1] )*( F[1]-Fr[1] ) ) / scale;
            nPts++;

            // Support: the force along the outward normal at the nearest point
            // of the band, found again here from the geometry alone.
            double best = 1e30, nrm[2] = { 0, 1 };
            for ( int i = 0 ; i < BEND_FACES ; i++ ) {
                double r[2] = { p[0] - f[i].o[0] - runZ*f[i].n[0], p[1] - f[i].o[1] - runZ*f[i].n[1] };
                double x = r[0]*f[i].t[0] + r[1]*f[i].t[1];
                x = x < 0 ? 0 : x > L ? L : x;
                double dx = r[0] - x*f[i].t[0], dz = r[1] - x*f[i].t[1];
                double d = sqrt( dx*dx + dz*dz );
                if ( d < best ) { best = d; nrm[0] = dx / d; nrm[1] = dz / d; }
            }
            double support = ( F[0]*nrm[0] + F[1]*nrm[1] ) / scale;

            // Kept, not returned on: a failing law is reported at its WORST
            // point, which is where it says what is wrong with it.
            if ( err > worstErr ) {
                worstErr = err;
                worst = (BendWorst){ BEND[ bi ], DEPTH[ di ], tau, { F[0], F[1] }, { Fr[0], Fr[1] } };
            }
            double *minS = BEND[ bi ] > 0 ? &minCrest : BEND[ bi ] < 0 ? &minTrough : &minFlat;
            if ( support < *minS ) {
                *minS = support;
                if ( support < leastSup.support )
                    leastSup = (BendLeast){ BEND[ bi ], DEPTH[ di ], tau, support };
            }
        }
    }
    if ( leastSup.support <= 0 ) {
        printf( "contact: FAIL: a road wheel %.0f mm deep over a %.0f degree %s gets %.4g of "
                "kn*depth of support at %.4f m from the joint -- it falls through the band\n",
                leastSup.depth * 1e3, fabs( leastSup.bend ), leastSup.bend >= 0 ? "crest" : "trough",
                leastSup.support, leastSup.tau );
        return 1;
    }
    if ( worstErr > 1e-5 ) {
        printf( "contact: FAIL: a road wheel %.0f mm deep over a %.0f degree %s is pushed "
                "(%.6g, %.6g) N, but the face energy says (%.6g, %.6g) N, %.3g of kn*depth "
                "apart at %.4f m from the joint -- the face law does not follow the band's "
                "shape across a bent joint\n",
                worst.depth * 1e3, fabs( worst.bend ), worst.bend >= 0 ? "crest" : "trough",
                worst.F[0], worst.F[1], worst.Fr[0], worst.Fr[1], worstErr, worst.tau );
        return 1;
    }
    printf( "contact: face: across bent joints (crests and troughs to 40 deg, 1-15 mm deep) the "
            "wheel force matches -grad of the band's patch energy to %.3e of kn*depth over %d "
            "points; least support %.3f of kn*depth over a crest, %.3f over a trough, %.3f "
            "straight\n", worstErr, nPts, minCrest, minTrough, minFlat );
    return 0;
}

// ---------------------------------------------------------------------------
// 11: SEMI-IMPLICIT FRICTION, tested where the property actually lives.
//
// Both engines route their Coulomb term through a scale helper, and the claim
// those helpers make is a hard inequality rather than a tolerance:
//
//     k * dt <= mEff        for every dt, so |f|*dt <= mEff*|u|
//
// i.e. the friction impulse over one step can never exceed the momentum needed
// to bring the slip to zero. That is what makes the law unconditionally stable,
// and it is the whole reason the step size stopped being proportional to vEps.
// Two more claims come with it: dt == 0 must reproduce the explicit law bit for
// bit, since every fixed-state test in this file depends on that; and the
// implicit scale must never EXCEED the explicit one, or the cone checks would
// be testing a bound the law can now cross.
//
// Swept over decades of every argument, both helpers, because a sign or a
// misplaced reciprocal here would not show up as a failure until a trajectory
// ran long enough to notice -- which is exactly the trap this change exists to
// remove.
// ---------------------------------------------------------------------------
static int checkFrictionImplicit( void ) {
    static const double mufNs[] = { 1e-2, 1.0, 5.34e2, 1.11e4, 1e6 };
    static const double sps[]   = { 0.0, 1e-6, 1e-3, 1e-2, 0.5, 5.0, 50.0 };
    static const double vEpss[] = { 1e-4, 1e-2, 1e-1 };
    static const double dts[]   = { 0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2 };
    static const double mEffs[] = { 1.25, 5.0, 18.02, 1e3 };

    double worstRatio = 0, worstExplicit = 0;
    int n = 0;

    for ( size_t a = 0 ; a < sizeof mufNs / sizeof *mufNs ; a++ )
    for ( size_t b = 0 ; b < sizeof sps   / sizeof *sps   ; b++ )
    for ( size_t c = 0 ; c < sizeof vEpss / sizeof *vEpss ; c++ )
    for ( size_t d = 0 ; d < sizeof dts   / sizeof *dts   ; d++ )
    for ( size_t e = 0 ; e < sizeof mEffs / sizeof *mEffs ; e++ ) {
        double mufN = mufNs[a], sp = sps[b], vEps = vEpss[c];
        double dt = dts[d], mEff = mEffs[e];
        n++;

        double kT = trkFricScale( mufN, sp, vEps, dt, mEff );
        double kG = gndFricScale( mufN, sp, vEps, dt, mEff );
        if ( kT != kG ) {
            printf( "contact: FAIL: the two friction scale helpers disagree: "
                    "track %.17g vs ground %.17g at mufN %g, sp %g, vEps %g, dt %g, mEff %g\n",
                    kT, kG, mufN, sp, vEps, dt, mEff );
            return 1;
        }

        double kExplicit = mufN / sqrt( sp*sp + vEps*vEps );

        // dt == 0 is the explicit law exactly -- bitwise, not to a tolerance.
        if ( dt == 0 && kT != kExplicit ) {
            printf( "contact: FAIL: at dt = 0 the friction scale is %.17g, not the "
                    "explicit %.17g (mufN %g, sp %g, vEps %g)\n",
                    kT, kExplicit, mufN, sp, vEps );
            return 1;
        }

        // Never above the explicit scale, so the cone bound still holds.
        if ( kT > kExplicit ) {
            double over = ( kT - kExplicit ) / kExplicit;
            if ( over > worstExplicit ) worstExplicit = over;
            if ( over > 1e-15 ) {
                printf( "contact: FAIL: implicit friction scale %.6g exceeds the explicit "
                        "%.6g at mufN %g, sp %g, vEps %g, dt %g, mEff %g\n",
                        kT, kExplicit, mufN, sp, vEps, dt, mEff );
                return 1;
            }
        }

        // The impulse bound. k*dt/mEff is the fraction of the slip removed in
        // one step and it must stay under 1, or friction reverses the slip and
        // the damper is unstable.
        double ratio = kT * dt / mEff;
        if ( ratio > worstRatio ) worstRatio = ratio;
        if ( ratio >= 1.0 ) {
            printf( "contact: FAIL: friction would remove %.6g of the slip in one step "
                    "(>= 1 reverses it) at mufN %g, sp %g, vEps %g, dt %g, mEff %g\n",
                    ratio, mufN, sp, vEps, dt, mEff );
            return 1;
        }
    }
    // Printed as the MARGIN, not the fraction: the worst case here is a huge
    // load against a tiny vEps and a long step, where the fraction removed is
    // 0.99999999 and rounds to 1.000000 in any readable format. What the check
    // asserts is that it stays strictly under, so show how far under.
    printf( "contact: friction is unconditionally stable over %d (load, slip, vEps, dt, mass) "
            "combinations: worst step removes 1 - %.3e of the slip and never all of it, "
            "never exceeds the explicit scale, exact at dt = 0\n", n, 1.0 - worstRatio );
    return 0;
}

// ---------------------------------------------------------------------------
// Terrain helpers for the checks below.
// ---------------------------------------------------------------------------

// A point ON primitive i's boundary at parameter s in [0, 1], with its outward
// normal, both 2D (x, z). Rays are taken over the 5 m nearest their vertex.
// This is the boundary as CONSTRUCTED, not as evaluated: terrainSdf never sees
// it, which is what lets the checks hold the evaluator to it.
static void primPoint( const ModelTerrainPrim *p, double s, double B[2], double N[2] ) {
    if ( p->kind == PRIM_LINE ) {
        for ( int k = 0 ; k < 2 ; k++ ) { B[k] = p->a[k] + s * p->len * p->t[k]; N[k] = p->nrm[k]; }
    } else if ( p->kind == PRIM_RAY ) {
        double L = p->rayEnd ? 5.0 * s : -5.0 * ( 1.0 - s );
        for ( int k = 0 ; k < 2 ; k++ ) { B[k] = p->a[k] + L * p->t[k]; N[k] = p->nrm[k]; }
    } else {
        double th0 = atan2( p->a[1] - p->c[1], p->a[0] - p->c[0] ), th = th0 + s * p->dth;
        double sg = p->convex ? 1.0 : -1.0;
        B[0] = p->c[0] + p->r * cos( th ); B[1] = p->c[1] + p->r * sin( th );
        N[0] = sg * cos( th );             N[1] = sg * sin( th );
    }
}

// A random point on the terrain surface and its outward normal, world. Plane:
// the foot of a random point. Profile: a random primitive, a random place on it.
static void randomSurfacePoint( const ModelTerrain *tn, double B[3], double N[3] ) {
    if ( tn->kind == TERRAIN_PROFILE ) {
        int i = (int)( ( 0.5 * frand2() + 0.5 ) * tn->nprim );
        if ( i >= tn->nprim ) i = tn->nprim - 1;
        double b2[2], n2[2];
        primPoint( &tn->prim[i], 0.5 * frand2() + 0.5, b2, n2 );
        B[0] = b2[0]; B[1] = 20.0 * frand2(); B[2] = b2[1];
        N[0] = n2[0]; N[1] = 0;               N[2] = n2[1];
        return;
    }
    double o[3] = { 20.0 * frand2(), 20.0 * frand2(), 0 };
    terrainFoot( tn, o, B );
    for ( int k = 0 ; k < 3 ; k++ ) N[k] = tn->n[k];
}

// A random contact point straddling the terrain, and a random material
// velocity: +/- 50 mm along the normal from a random surface point.
static void randomGroundPoint( const ModelGround *gnd, double p[3], double u[3] ) {
    double B[3], N[3];
    randomSurfacePoint( &gnd->terrain, B, N );
    double s = 0.05 * frand2();
    for ( int k = 0 ; k < 3 ; k++ ) p[k] = B[k] + s * N[k];
    for ( int k = 0 ; k < 3 ; k++ ) u[k] = 5.0 * frand2();
}

// A test course with one of everything a profile can hold: level run-in, a
// half-round (a semicircle bolted to the ground, so its feet are sharp
// concave corners), a step up and a deeper step down (vertical faces, a lip
// and a base each), a dip (a concave arc), a ramp, and an overhang whose tip
// is a convex corner sharper than 90 degrees. fillet = 0 keeps every corner
// sharp, which exercises the vertex pseudo-normals; > 0 rounds the line-line
// corners, which exercises the fillet construction.
static int buildTestCourse( ModelTerrain *tn, double fillet ) {
    memset( tn, 0, sizeof *tn );
    tn->kind = TERRAIN_PROFILE;
    tn->e0[0] = -1; tn->e1[0] = 1;
    tn->fillet = fillet;
    static const double V[][3] = {
        { -3.0,  0.00,  0    },
        { -2.0,  0.00,  0    },
        { -1.4,  0.00,  0.3  },     // half-round, R 0.3: chord 0.6 = 2R
        { -1.0,  0.00,  0    },
        { -1.0,  0.25,  0    },     // step up
        {  0.0,  0.25,  0    },
        {  0.0, -0.10,  0    },     // step down past the base
        {  0.6, -0.10,  0    },
        {  1.4, -0.10, -0.5  },     // dip, R 0.5
        {  2.0, -0.10,  0    },
        {  3.0,  0.30,  0    },     // ramp
        {  3.2,  0.60,  0    },
        {  3.0,  0.80,  0    },     // overhang: walking back over the air
        {  4.0,  0.80,  0    },
    };
    tn->nsrc = (int)( sizeof V / sizeof V[0] );
    for ( int i = 0 ; i < tn->nsrc ; i++ ) { tn->sx[i] = V[i][0]; tn->sz[i] = V[i][1]; tn->sr[i] = V[i][2]; }
    char err[ 256 ];
    if ( modelTerrainBuild( tn, err, sizeof err ) ) {
        printf( "contact: FAIL: the test course does not build: %s\n", err );
        return 1;
    }
    return 0;
}

// ===========================================================================
// Ground contact. The same discipline as above, but check 1 had to change
// SHAPE rather than just target: every track contact is internal, so its
// wrenches sum to zero, whereas the ground is not a body and its reactions
// have nowhere to go. There is no cancellation left to assert. What replaces
// it is a second, independently written sum of the same wrenches, plus a
// statement about WHERE in fext they are allowed to land -- because with no
// reaction body, a wrench written to the wrong body index would otherwise
// leave no trace at all in any total.
// ===========================================================================

// ---------------------------------------------------------------------------
// G1 + G2: total wrench by two routes, where the wrenches land, and purity.
//
// Route 2 visits EVERY pad sample, so it also checks the engine's per-shoe
// cull: a cull that dropped a touching pad would show up as a mismatch here.
// ---------------------------------------------------------------------------
static int checkGroundBalance( const Model *mdl, const GroundContactParams *prm ) {
    static double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ];
    static double fext[ MODEL_MAX_BODIES * 6 ], fext2[ MODEL_MAX_BODIES * 6 ];
    static double Xa[ MODEL_MAX_BODIES ][6][6], vb[ MODEL_MAX_BODIES ][6];
    const int NTRIALS = 500;
    const double TOL = 1e-12;
    int touched = 0;
    double worstRel = 0;

    // Which bodies are allowed to receive a ground wrench at all.
    static char mayReceive[ MODEL_MAX_BODIES ];
    memset( mayReceive, 0, sizeof mayReceive );
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) {
        const ModelTrack *tr = &mdl->track[t];
        if ( !tr->hasPad ) continue;
        for ( int i = 0 ; i < tr->shoes ; i++ ) mayReceive[ tr->shoe0 + i ] = 1;
    }

    for ( int t = 0 ; t < NTRIALS ; t++ ) {
        randomState( mdl, q, qd );

        double fTot[6];
        groundContactFromState( mdl, prm, q, qd, fext, fTot );

        // Route 2: re-derive every pad point from the kinematics and sum
        // [p x F; F] directly, sharing nothing with the fext bookkeeping but
        // the point law itself. This is what catches a wrong moment reference
        // point -- an error a total that cancels can never see, which is
        // exactly why the track harness needed its separate drive-torque check.
        double ref[6] = { 0, 0, 0, 0, 0, 0 };
        denseKinematics( mdl, q, qd, Xa, vb );
        for ( int tr_i = 0 ; tr_i < mdl->ntrack ; tr_i++ ) {
            const ModelTrack *tr = &mdl->track[ tr_i ];
            if ( !tr->hasPad ) continue;
            for ( int i = 0 ; i < tr->shoes ; i++ ) {
                int j = tr->shoe0 + i;
                double r[3];
                xformOrigin( Xa[j], r );
                for ( int c = 0 ; c < gndPadSamples( tr ) ; c++ ) {
                    double tl[3], p[3], ub[3], u[3], w;
                    gndPadSample( tr, c, tl, &w );
                    for ( int k = 0 ; k < 3 ; k++ )
                        p[k] = r[k] + Xa[j][0][k]*tl[0] + Xa[j][1][k]*tl[1] + Xa[j][2][k]*tl[2];
                    ub[0] = vb[j][3] + vb[j][1]*tl[2] - vb[j][2]*tl[1];
                    ub[1] = vb[j][4] + vb[j][2]*tl[0] - vb[j][0]*tl[2];
                    ub[2] = vb[j][5] + vb[j][0]*tl[1] - vb[j][1]*tl[0];
                    for ( int k = 0 ; k < 3 ; k++ )
                        u[k] = Xa[j][0][k]*ub[0] + Xa[j][1][k]*ub[1] + Xa[j][2][k]*ub[2];
                    GndPointForce pf;
                    if ( !gndPointForceA( prm, &mdl->ground, p, u, w, NULL, &pf ) ) continue;
                    ref[0] += p[1]*pf.f[2] - p[2]*pf.f[1];
                    ref[1] += p[2]*pf.f[0] - p[0]*pf.f[2];
                    ref[2] += p[0]*pf.f[1] - p[1]*pf.f[0];
                    for ( int k = 0 ; k < 3 ; k++ ) ref[3+k] += pf.f[k];
                }
            }
        }

        double sum[6] = { 0, 0, 0, 0, 0, 0 }, scale[6] = { 0, 0, 0, 0, 0, 0 };
        for ( int i = 0 ; i < mdl->nbod ; i++ )
            for ( int k = 0 ; k < 6 ; k++ ) {
                sum[k]   += fext[ i*6 + k ];
                scale[k] += fabs( fext[ i*6 + k ] );
            }
        for ( int i = 0 ; i < mdl->nbod * 6 ; i++ ) if ( fext[i] != 0.0 ) touched = 1;

        for ( int k = 0 ; k < 6 ; k++ ) {
            double sc  = scale[k] > 1 ? scale[k] : 1.0;
            double rel = fabs( sum[k] - ref[k] ) / sc;
            if ( rel > worstRel ) worstRel = rel;
            if ( rel > TOL ) {
                printf( "contact: FAIL: ground wrench disagrees with the direct sum at trial %d: "
                        "component %d is %.6g via fext against %.6g direct (relative %.3e)\n",
                        t, k, sum[k], ref[k], rel );
                return 1;
            }
            // fTotal is the engine's own report of what it applied, and
            // src/sim/main.c's momentum balance is measured against it.
            if ( fabs( sum[k] - fTot[k] ) > TOL * sc ) {
                printf( "contact: FAIL: the reported total ground wrench does not match what "
                        "landed in fext at trial %d: component %d, %.6g reported, %.6g applied\n",
                        t, k, fTot[k], sum[k] );
                return 1;
            }
        }

        // Ground wrenches must land only on bodies that carry pads. With no
        // reaction body there is nothing to cancel against, so a wrench written
        // to the wrong index is invisible in every total above.
        for ( int i = 0 ; i < mdl->nbod ; i++ ) {
            if ( mayReceive[i] ) continue;
            for ( int k = 0 ; k < 6 ; k++ ) if ( fext[ i*6 + k ] != 0.0 ) {
                printf( "contact: FAIL: body %d carries no ground pad but received a wrench "
                        "(component %d = %.6g) at trial %d\n", i, k, fext[ i*6 + k ], t );
                return 1;
            }
        }

        groundContactFromState( mdl, prm, q, qd, fext2, NULL );
        for ( int i = 0 ; i < mdl->nbod * 6 ; i++ ) if ( fext[i] != fext2[i] ) {
            printf( "contact: FAIL: ground engine is not a pure function of (q,qd): "
                    "fext[%d] = %.17g then %.17g at trial %d\n", i, fext[i], fext2[i], t );
            return 1;
        }
    }

    printf( "contact: ground: %d random states: wrench matches an independent sum to %.3e "
            "relative, lands only on padded bodies, output deterministic%s\n",
            NTRIALS, worstRel, touched ? "" : " (no pads in range -- model has no ground)" );
    return 0;
}

// ---------------------------------------------------------------------------
// G3 + G4: smoothness, through the surface and along it.
//
// THROUGH: 100 mm along the normal at a surface point well away from any
// feature, straddling the surface. The bound is the elastic slope plus the
// damper's ramp; a genuine discontinuity is orders of magnitude over.
//
// ALONG: the whole surface, walked at a fixed depth just inside it -- the
// inset curve, built from the CONSTRUCTED primitives and their own normals,
// not from terrainSdf. Along it the depth is constant and only the normal
// turns, so a step can be bounded by how far the constructed normal turned
// over that step. That is what rejects a terrain whose normal snaps -- a
// bilinear grid's cell edges, or an evaluator that picks the wrong feature --
// and it is aimed at exactly the ways a profile could go wrong.
//
// Junctions: a tangent-continuous one (every fillet) is walked straight
// through; a sharp CONCAVE one is walked round, since the region of a concave
// corner inside the solid is a wedge whose normal turns continuously. A sharp
// CONVEX one is where the normal genuinely jumps (terrain.h, the medial axis),
// so the walk steps over it and says how many it stepped over.
// ---------------------------------------------------------------------------
static double forceStep( const GroundContactParams *prm, const ModelGround *gnd,
                         const double p[3], const double u[3], double prev[3], int first ) {
    GndPointForce pf;
    gndPointForce( prm, gnd, p, u, &pf );
    double d = 0;
    for ( int k = 0 ; k < 3 ; k++ ) d += ( pf.f[k] - prev[k] ) * ( pf.f[k] - prev[k] );
    for ( int k = 0 ; k < 3 ; k++ ) prev[k] = pf.f[k];
    return first ? 0 : sqrt( d );
}

static int checkGroundSmoothness( const char *label, const ModelGround *gnd,
                                  const GroundContactParams *prm ) {
    if ( !gnd->has ) return 0;
    const ModelTerrain *tn = &gnd->terrain;
    const int N = 20000;
    double u[3] = { 0.3, -0.2, 0.4 }, umag = sqrt( 0.29 );
    double kn = gnd->kn, cn = 2.0 * prm->zeta * sqrt( kn * prm->mEff );

    // Through: at the middle of the longest straight primitive (a plane's
    // own foot under (1, 0.5)).
    double B[3], Nn[3];
    if ( tn->kind == TERRAIN_PROFILE ) {
        int best = -1;
        for ( int i = 0 ; i < tn->nprim ; i++ )
            if ( tn->prim[i].kind == PRIM_LINE && ( best < 0 || tn->prim[i].len > tn->prim[best].len ) ) best = i;
        double b2[2], n2[2];
        primPoint( &tn->prim[ best < 0 ? 0 : best ], 0.5, b2, n2 );
        B[0] = b2[0]; B[1] = 0.5; B[2] = b2[1]; Nn[0] = n2[0]; Nn[1] = 0; Nn[2] = n2[1];
    } else {
        double o[3] = { 1.0, 0.5, 0 };
        terrainFoot( tn, o, B );
        for ( int k = 0 ; k < 3 ; k++ ) Nn[k] = tn->n[k];
    }
    double worstV = 0, prev[3] = { 0, 0, 0 };
    for ( int i = 0 ; i <= N ; i++ ) {
        double s = 0.05 - 0.10 * i / N, p[3];
        for ( int k = 0 ; k < 3 ; k++ ) p[k] = B[k] + s * Nn[k];
        double d = forceStep( prm, gnd, p, u, prev, i == 0 );
        if ( d > worstV ) worstV = d;
    }
    double vBound = 4.0 * ( kn * 0.10 / N + cn * 0.10 / N );
    if ( worstV > vBound && vBound > 0 ) {
        printf( "contact: FAIL: %s: the force sweep through the surface steps by %.4g N against "
                "a %.4g N bound -- the ground law is discontinuous\n", label, worstV, vBound );
        return 1;
    }

    // Along. Depth: shallow enough to stay inside every fillet's smooth zone.
    double depth = tn->kind == TERRAIN_PROFILE && tn->fillet > 0 ? 0.5 * tn->fillet : 0.005;
    if ( depth > 0.01 ) depth = 0.01;
    double worstRatio = 0, worstH = 0;
    int skipped = 0, steps = 0, first = 1;

    // One step of the walk: from the previous point to p, whose constructed
    // normal turned by dth since the last one. The force can change only by
    // the turn of a vector of fixed length kn*depth + cn*|n.u|, so 4x that
    // turn is generous and a snap is not.
    #define WALK( P, DTH ) do {                                                     \
        double dd_ = forceStep( prm, gnd, P, u, prev, first );                      \
        double bd_ = 4.0 * ( kn * depth + cn * umag ) * fabs( DTH ) + 1e-9 * kn * depth; \
        if ( !first ) {                                                             \
            steps++;                                                                \
            if ( dd_ > worstH ) worstH = dd_;                                       \
            if ( dd_ / bd_ > worstRatio ) worstRatio = dd_ / bd_;                   \
            if ( dd_ > bd_ ) {                                                      \
                printf( "contact: FAIL: %s: the force along the surface steps by %.4g N "   \
                        "against a %.4g N bound at (%.4f, %.4f) -- the normal snaps there\n", \
                        label, dd_, bd_, P[0], P[2] );                              \
                return 1;                                                           \
            }                                                                       \
        }                                                                           \
        first = 0;                                                                  \
    } while ( 0 )

    if ( tn->kind != TERRAIN_PROFILE ) {
        for ( int i = 0 ; i <= N ; i++ ) {
            double o[3] = { -10.0 + 20.0 * i / N, 0.5, 0 }, f[3], p[3];
            terrainFoot( tn, o, f );
            for ( int k = 0 ; k < 3 ; k++ ) p[k] = f[k] - depth * tn->n[k];
            WALK( p, 0.0 );
        }
    } else {
        const int PER = 400;
        double nPrev[2] = { 0, 0 };
        // The turn at junction i -> i+1, signed: < 0 is a convex corner.
        #define JTURN( I, OUT ) do {                                                   \
            const ModelTerrainPrim *p0_ = &tn->prim[ I ], *p1_ = &tn->prim[ (I) + 1 ]; \
            double da_ = atan2( p1_->nStart[1], p1_->nStart[0] ) - atan2( p0_->nEnd[1], p0_->nEnd[0] ); \
            while ( da_ >  3.14159265358979323846 ) da_ -= 2.0 * 3.14159265358979323846; \
            while ( da_ < -3.14159265358979323846 ) da_ += 2.0 * 3.14159265358979323846; \
            OUT = da_;                                                                 \
        } while ( 0 )
        // How far back from a sharp convex corner the inset path meets the
        // corner's medial axis: depth / tan(alpha/2), alpha the solid's
        // interior angle there. Inside that, the nearest surface is the OTHER
        // face, so the path is not walking the primitive it was built from. A
        // geometric margin, deliberately: excluding by "the evaluator says the
        // nearest feature changed" would excuse exactly the bug being hunted.
        #define CONVEX_MARGIN( DA ) ( ( DA ) < -1e-9 ? 1.25 * depth / tan( 0.5 * ( 3.14159265358979323846 - fabs( DA ) ) ) : 0.0 )
        for ( int i = 0 ; i < tn->nprim ; i++ ) {
            const ModelTerrainPrim *pr = &tn->prim[i];
            double L = pr->kind == PRIM_LINE ? pr->len : pr->kind == PRIM_RAY ? 5.0 : pr->r * fabs( pr->dth );
            double mS = 0, mE = 0, da;
            if ( i > 0 )              { JTURN( i - 1, da ); mS = CONVEX_MARGIN( da ); }
            if ( i + 1 < tn->nprim )  { JTURN( i, da );     mE = CONVEX_MARGIN( da ); }
            for ( int s = 0 ; s <= PER ; s++ ) {
                double b2[2], n2[2], ss = (double)s / PER;
                if ( ss * L < mS || ( 1.0 - ss ) * L < mE ) { first = 1; continue; }
                primPoint( pr, ss, b2, n2 );
                double turn = first ? 0 : acos( fmin( 1.0, nPrev[0]*n2[0] + nPrev[1]*n2[1] ) );
                double p[3] = { b2[0] - depth * n2[0], 0.5, b2[1] - depth * n2[1] };
                WALK( p, turn );
                nPrev[0] = n2[0]; nPrev[1] = n2[1];
            }
            if ( i + 1 >= tn->nprim ) break;
            // The junction to the next primitive.
            double a0 = atan2( pr->nEnd[1], pr->nEnd[0] );
            JTURN( i, da );
            if ( fabs( da ) < 1e-9 ) continue;                    // tangent: walk on
            if ( da < 0 ) { skipped++; first = 1; continue; }     // convex: a real jump
            double V[2] = { pr->kind == PRIM_RAY ? pr->a[0] : pr->b[0],
                            pr->kind == PRIM_RAY ? pr->a[1] : pr->b[1] };
            for ( int s = 1 ; s < PER ; s++ ) {                    // concave: round it
                double a = a0 + da * s / PER;
                double n2[2] = { cos( a ), sin( a ) };
                double p[3] = { V[0] - depth * n2[0], 0.5, V[1] - depth * n2[1] };
                WALK( p, da / PER );
                nPrev[0] = n2[0]; nPrev[1] = n2[1];
            }
        }
        #undef JTURN
        #undef CONVEX_MARGIN
    }
    #undef WALK

    printf( "contact: ground: %s: smooth through the surface (max step %.3e N, bound %.3e) and "
            "along it at %.0f mm deep (%d steps, worst %.3f of the turn bound, max %.3e N)%s",
            label, worstV, vBound, 1e3 * depth, steps, worstRatio, worstH,
            skipped ? "" : "\n" );
    if ( skipped )
        printf( "; stepped over %d sharp convex corner(s), where the normal does jump\n", skipped );
    return 0;
}

// ---------------------------------------------------------------------------
// G5: the elastic force is exactly -grad U, checked end to end.
//
// This is the check the whole exact-distance formulation exists to pass, and
// it is aimed squarely at the failure that cost the sprocket tooth law two
// rounds of debugging: a force that is only PART of the gradient of its own
// potential leaks energy around any closed path, and no pointwise test of
// either the force or the potential alone can see it.
//
// Method: translate the entire model by +/-eps and central-difference
// groundContactPotential against the total force from groundContactFext.
// Translating every FLOATING body's position slice translates the whole model,
// since every other body's pose comes from tree offsets beneath one. Evaluated
// at qd = 0, which kills the damper and friction and leaves exactly the elastic
// part -- the only part that is supposed to be a gradient.
// ---------------------------------------------------------------------------
static int checkGroundGradient( const Model *mdl, const GroundContactParams *prm ) {
    if ( !mdl->ground.has ) return 0;
    static double q[ MODEL_MAX_Q ], qd[ MODEL_MAX_V ], qp[ MODEL_MAX_Q ];
    static double fext[ MODEL_MAX_BODIES * 6 ];
    static double Xa[ MODEL_MAX_BODIES ][6][6], vb[ MODEL_MAX_BODIES ][6];
    const double EPS = 1e-6;
    double worst = 0, worstScale = 0;
    int tested = 0;

    for ( int t = 0 ; t < 200 ; t++ ) {
        randomState( mdl, q, qd );
        memset( qd, 0, mdl->nv * sizeof *qd );        // elastic part only

        double fTot[6];
        groundContactFromState( mdl, prm, q, qd, fext, fTot );
        double mag = fabs( fTot[3] ) + fabs( fTot[4] ) + fabs( fTot[5] );
        if ( mag < 1.0 ) continue;                     // nothing in contact
        tested++;

        for ( int k = 0 ; k < 3 ; k++ ) {
            double U[2];
            for ( int s = 0 ; s < 2 ; s++ ) {
                memcpy( qp, q, mdl->nq * sizeof *qp );
                double d = s ? EPS : -EPS;
                for ( int i = 0 ; i < mdl->nbod ; i++ )
                    if ( mdl->body[i].jtype == JOINT_FLOATING )
                        qp[ mdl->qidx[i] + 4 + k ] += d;
                denseKinematics( mdl, qp, qd, Xa, vb );
                U[s] = groundContactPotential( mdl, prm, Xa );
            }
            double dUdx = ( U[1] - U[0] ) / ( 2.0 * EPS );
            double e    = fabs( -dUdx - fTot[ 3 + k ] );
            if ( e / mag > worst ) { worst = e / mag; worstScale = mag; }
        }
    }

    if ( !tested ) {
        printf( "contact: ground: gradient check found no loaded states to sample\n" );
        return 0;
    }
    // Central differences at eps 1e-6 on a stiff quadratic: the floor is
    // roundoff in U divided by eps, a few parts in 1e-7 of the force scale.
    if ( worst > 1e-5 ) {
        printf( "contact: FAIL: the elastic ground force is not -grad U (worst relative "
                "mismatch %.3e over %d loaded states) -- the law is not conservative\n",
                worst, tested );
        return 1;
    }
    printf( "contact: ground: elastic force matches -grad U to %.3e relative over %d loaded "
            "states (force scale %.4g N)\n", worst, tested, worstScale );
    return 0;
}

// ---------------------------------------------------------------------------
// G6: the terrain is a TRUE signed distance -- three independent statements,
// because the conservativeness argument in terrain.h rests on it and each
// statement alone has a blind spot.
//
//   (a) The analytic normal against central differences of d. Catches a
//       normal that is not d's gradient. Points straddling the medial axis,
//       where there is no gradient to difference, are recognised by the
//       nearest feature changing across the stencil and skipped, and the
//       skip count is bounded so the test cannot quietly skip everything.
//   (b) |grad d| = 1. Catches a d that is consistent with its normal but is
//       not a distance -- the vertical gap of a slope, for one.
//   (c) d against brute force: the distance to a dense sampling of the
//       constructed boundary, signed by ray-casting parity against the same
//       sampling closed far below. Shares no code with terrainSdf, so it
//       catches a wrong nearest feature, a wrong pseudo-normal sign or a
//       sector test that admits the wrong arc -- none of which (a) or (b)
//       can see, since a wrong feature is still a perfectly good distance to
//       something.
// ---------------------------------------------------------------------------
static double gPoly[ 200000 ][2];

static int checkTerrainSdf( const char *label, const ModelTerrain *tn ) {
    if ( tn->kind == TERRAIN_NONE ) return 0;
    const double EPS = 1e-6;
    double worstFd = 0, worstEik = 0, worstBf = 0;
    int skipped = 0, trials = 0;

    // Sampling region: around the profile's own vertices, or a box on a plane.
    double xlo = -5, xhi = 5, zlo = -1.5, zhi = 1.5;
    if ( tn->kind == TERRAIN_PROFILE ) {
        xlo = xhi = tn->sx[0]; zlo = zhi = tn->sz[0];
        for ( int i = 1 ; i < tn->nsrc ; i++ ) {
            xlo = fmin( xlo, tn->sx[i] ); xhi = fmax( xhi, tn->sx[i] );
            zlo = fmin( zlo, tn->sz[i] ); zhi = fmax( zhi, tn->sz[i] );
        }
        xlo -= 1.0; xhi += 1.0; zlo -= 1.0; zhi += 1.0;
    }

    // (a) and (b).
    for ( int t = 0 ; t < 20000 ; t++ ) {
        double p[3] = { xlo + ( xhi - xlo ) * ( 0.5 * frand2() + 0.5 ), 10.0 * frand2(),
                        zlo + ( zhi - zlo ) * ( 0.5 * frand2() + 0.5 ) };
        double d, n[3];
        terrainSdf( tn, p, &d, n );
        trials++;
        double nm = sqrt( n[0]*n[0] + n[1]*n[1] + n[2]*n[2] );
        if ( fabs( nm - 1.0 ) > worstEik ) worstEik = fabs( nm - 1.0 );

        double fd[3];
        int straddle = 0;
        for ( int a = 0 ; a < 3 ; a++ ) {
            double pp[3] = { p[0], p[1], p[2] }, pm[3] = { p[0], p[1], p[2] }, dp, dm, nn[3];
            pp[a] += EPS; pm[a] -= EPS;
            terrainSdf( tn, pp, &dp, nn );
            terrainSdf( tn, pm, &dm, nn );
            fd[a] = ( dp - dm ) / ( 2.0 * EPS );
            if ( tn->kind == TERRAIN_PROFILE ) {
                double d2, n2[2];
                int f0, f1;
                terrainProfileSdf( tn, pp[0], pp[2], &d2, n2, &f0 );
                terrainProfileSdf( tn, pm[0], pm[2], &d2, n2, &f1 );
                if ( f0 != f1 ) straddle = 1;
            }
        }
        if ( straddle ) { skipped++; continue; }
        double e = fabs( fd[0] - n[0] ) + fabs( fd[1] - n[1] ) + fabs( fd[2] - n[2] );
        if ( e > worstFd ) worstFd = e;
        if ( e > 1e-6 ) {
            printf( "contact: FAIL: %s: terrain normal disagrees with finite differences of d at "
                    "(%.4f, %.4f, %.4f): analytic (%.6g, %.6g, %.6g), differenced (%.6g, %.6g, %.6g)\n",
                    label, p[0], p[1], p[2], n[0], n[1], n[2], fd[0], fd[1], fd[2] );
            return 1;
        }
    }
    if ( worstEik > 1e-12 ) {
        printf( "contact: FAIL: %s: |grad d| is off 1 by %.3e -- d is not a distance\n", label, worstEik );
        return 1;
    }
    // Two parts in 1e4 would already be a stencil landing on a ridge in one
    // sample out of 5000; 2% is a guard against skipping as a way to pass.
    if ( skipped > trials / 50 ) {
        printf( "contact: FAIL: %s: %d of %d gradient samples straddle a feature change -- far "
                "too many for a measure-zero ridge\n", label, skipped, trials );
        return 1;
    }

    // (c) Brute force. The boundary sampled at spacing h -- rays over the 5 m
    // nearest their vertex, which is all a query inside the sampling region
    // can be nearest to, plus one far point at 30 m so the closing box below
    // clears every query -- then closed by a box 100 m down. A plane is cut
    // to the same shape through its trace in the y = 0 section.
    int np = 0;
    const int CAP = (int)( sizeof gPoly / sizeof gPoly[0] ) - 8;
    double h = 2e-4;
    #define PUSH( X, Z ) do { if ( np < CAP ) { gPoly[ np ][0] = ( X ); gPoly[ np ][1] = ( Z ); np++; } } while ( 0 )
    if ( tn->kind == TERRAIN_PROFILE ) {
        for ( int i = 0 ; i < tn->nprim ; i++ ) {
            const ModelTerrainPrim *pr = &tn->prim[i];
            if ( pr->kind == PRIM_RAY && !pr->rayEnd ) PUSH( pr->a[0] - 30.0 * pr->t[0], pr->a[1] - 30.0 * pr->t[1] );
            double L = pr->kind == PRIM_LINE ? pr->len : pr->kind == PRIM_RAY ? 5.0 : fabs( pr->dth ) * pr->r;
            int m = 1 + (int)( L / h );
            for ( int s = 0 ; s <= m ; s++ ) {
                double b2[2], n2[2];
                primPoint( pr, (double)s / m, b2, n2 );
                PUSH( b2[0], b2[1] );
            }
            if ( pr->kind == PRIM_RAY && pr->rayEnd ) PUSH( pr->a[0] + 30.0 * pr->t[0], pr->a[1] + 30.0 * pr->t[1] );
        }
    } else {
        double nx = tn->n[0], nz = tn->n[2], L = sqrt( nx*nx + nz*nz );
        if ( L < 1e-9 ) { printf( "contact: ground: %s: plane normal along y, brute force skipped\n", label ); return 0; }
        // Walking direction with the solid on the right: t = (nz, -nx)/L.
        double t2[2] = { nz / L, -nx / L }, o2[2] = { nx * tn->d / ( L*L ), nz * tn->d / ( L*L ) };
        PUSH( o2[0] - 30.0 * t2[0], o2[1] - 30.0 * t2[1] );
        int m = (int)( 16.0 / h );
        for ( int s = 0 ; s <= m ; s++ ) {
            double Ls = -8.0 + 16.0 * s / m;
            PUSH( o2[0] + Ls * t2[0], o2[1] + Ls * t2[1] );
        }
        PUSH( o2[0] + 30.0 * t2[0], o2[1] + 30.0 * t2[1] );
    }
    if ( np >= CAP ) {
        printf( "contact: FAIL: %s: the brute-force sampling overflowed -- raise gPoly\n", label );
        return 1;
    }
    #undef PUSH
    double lastX = gPoly[ np - 1 ][0], firstX = gPoly[0][0];
    gPoly[ np ][0] = lastX;  gPoly[ np ][1] = -100.0; np++;
    gPoly[ np ][0] = firstX; gPoly[ np ][1] = -100.0; np++;

    int nbf = 0;
    for ( int t = 0 ; t < 400 ; t++ ) {
        double p[3] = { xlo + ( xhi - xlo ) * ( 0.5 * frand2() + 0.5 ), 0,
                        zlo + ( zhi - zlo ) * ( 0.5 * frand2() + 0.5 ) };
        double d, n[3];
        terrainSdf( tn, p, &d, n );
        // A plane's 2D distance in the y = 0 section scales by |n_xz|.
        if ( tn->kind == TERRAIN_PLANE ) d /= sqrt( tn->n[0]*tn->n[0] + tn->n[2]*tn->n[2] );

        double best = HUGE_VAL;
        int inside = 0;
        for ( int i = 0 ; i < np ; i++ ) {
            int j = ( i + 1 ) % np;
            if ( i < np - 2 ) {                                // the open curve only
                double dx = gPoly[i][0] - p[0], dz = gPoly[i][1] - p[2];
                double r2 = dx*dx + dz*dz;
                if ( r2 < best ) best = r2;
            }
            // Even-odd crossing of a ray towards +x.
            double zi = gPoly[i][1], zj = gPoly[j][1];
            if ( ( zi > p[2] ) != ( zj > p[2] ) ) {
                double xc = gPoly[i][0] + ( p[2] - zi ) / ( zj - zi ) * ( gPoly[j][0] - gPoly[i][0] );
                if ( xc > p[0] ) inside = !inside;
            }
        }
        best = sqrt( best );
        // The sampling is within h/2 of every boundary point along a segment
        // and within a chord's sagitta of an arc, so |d| - best can only be
        // negative, by at most about h.
        double e = fabs( fabs( d ) - best );
        if ( e > worstBf ) worstBf = e;
        if ( e > h ) {
            printf( "contact: FAIL: %s: |d| = %.6g at (%.4f, %.4f) but the brute-force distance "
                    "is %.6g -- terrainSdf picked the wrong feature\n", label, fabs( d ), p[0], p[2], best );
            return 1;
        }
        if ( fabs( d ) > 2.0 * h && ( d < 0 ) != inside ) {
            printf( "contact: FAIL: %s: d = %.6g at (%.4f, %.4f) says %s but ray casting says %s\n",
                    label, d, p[0], p[2], d < 0 ? "solid" : "air", inside ? "solid" : "air" );
            return 1;
        }
        nbf++;
    }

    printf( "contact: ground: %s: a true signed distance -- normal matches differences to %.2e "
            "(%d of %d stencils on a ridge, skipped), |grad d| = 1 to %.1e, and %d points agree "
            "with brute force to %.2e m in distance and exactly in sign\n",
            label, worstFd, skipped, trials, worstEik, nbf, worstBf );
    return 0;
}

// ---------------------------------------------------------------------------
// G7 + G8: passivity, and the friction cone.
//
// Passivity is the same statement as the track harness's, and here it is
// provable rather than empirical -- power = -(kn*g + c*ramp*gd)*gd, whose
// second term is a square. The check is still worth running: it is what would
// catch the one-sided clamp being dropped, or gd losing its sign.
//
// The cone is separate because it is about the friction term specifically:
// |f_t| <= mu*|f_n|, and f_t must be perpendicular to the surface normal. A
// tangential force with a normal component would quietly add to or subtract
// from the load it is itself proportional to.
// ---------------------------------------------------------------------------
static int checkGroundPassivityAndCone( const char *label, const ModelGround *gnd,
                                        const GroundContactParams *prm ) {
    if ( !gnd->has ) return 0;
    double worstPower = 0, worstCone = 0, worstPerp = 0;

    for ( int t = 0 ; t < 200000 ; t++ ) {
        double p[3], u[3], uz[3] = { 0, 0, 0 };
        randomGroundPoint( gnd, p, u );

        GndPointForce pf, p0;
        if ( !gndPointForce( prm, gnd, p, u, &pf ) ) continue;
        gndPointForce( prm, gnd, p, uz, &p0 );

        double power = 0, mag = 0;
        for ( int k = 0 ; k < 3 ; k++ ) {
            power += ( pf.f[k] - p0.f[k] ) * u[k];
            mag   += fabs( pf.f[k] - p0.f[k] ) * fabs( u[k] );
        }
        if ( power > worstPower ) worstPower = power;
        if ( power > 1e-12 * ( mag > 1 ? mag : 1 ) ) {
            printf( "contact: FAIL: %s: the ground law does %.6g W of work at p = (%.4f, %.4f, %.4f), "
                    "u = (%.3f, %.3f, %.3f) -- it is not passive\n",
                    label, power, p[0], p[1], p[2], u[0], u[1], u[2] );
            return 1;
        }

        // Split the total back into normal and tangential about the unit
        // normal the law itself reported.
        double fn = 0;
        for ( int k = 0 ; k < 3 ; k++ ) fn += pf.f[k] * pf.n[k];
        double ft[3], ftMag = 0;
        for ( int k = 0 ; k < 3 ; k++ ) { ft[k] = pf.f[k] - fn * pf.n[k]; ftMag += ft[k]*ft[k]; }
        ftMag = sqrt( ftMag );

        double perp = 0;
        for ( int k = 0 ; k < 3 ; k++ ) perp += ft[k] * pf.n[k];
        double fScale = pf.fN > 1 ? pf.fN : 1.0;
        if ( fabs( perp ) / fScale > worstPerp ) worstPerp = fabs( perp ) / fScale;

        // mu*fN is the cone; the regularization only ever shrinks the friction
        // below it, never above, so this is a hard bound with no tolerance
        // beyond roundoff.
        double lim = gnd->mu * pf.fN;
        double over = ftMag - lim;
        if ( over / fScale > worstCone ) worstCone = over / fScale;
        if ( over > 1e-9 * fScale ) {
            printf( "contact: FAIL: %s: friction %.6g N exceeds the cone mu*fN = %.6g N at "
                    "p = (%.4f, %.4f, %.4f)\n", label, ftMag, lim, p[0], p[1], p[2] );
            return 1;
        }
    }
    printf( "contact: ground: %s: passivity holds everywhere (worst power %.3e W, dt %.0e); friction "
            "stays inside the cone (worst excess %.3e relative) and normal to the surface "
            "(%.3e)\n", label, worstPower, prm->dt, worstCone, worstPerp );
    return 0;
}

// ---------------------------------------------------------------------------
// G9: what sampling the pad buys, and what it does not change.
//
// One shoe of the model's first padded band, posed by hand rather than through
// the kinematics -- this is about the quadrature, not the bookkeeping, which
// G1 already holds to an independent sum. Elastic part only (u = 0, friction
// off), which is the part a quadrature integrates.
//
//   (a) INVARIANCE. Pressed flat into a plane, then pitched and rolled into
//       it: the pressure under a rigid pad on a plane is linear, the
//       trapezoid rule is exact for linear, so every grid must give the same
//       force to roundoff. This is what "kn keeps its meaning" rests on. The
//       moment is NOT invariant, by exactly the factor asserted below.
//   (b) THE LIP. A pad pitched 8 degrees over a step's lip, centred on it, so
//       the lip presses into the middle of the face and both ends are clear --
//       the case four corners cannot see. Against a reference integral over
//       20001 points, the corners must report nothing, a fine grid must
//       converge on it, and sliding the lip across one sample spacing says
//       how lumpy a given grid is.
// ---------------------------------------------------------------------------
static void padWrench( const GroundContactParams *prm, const ModelGround *gnd, const ModelTrack *tr0,
                       int nx, int ny, double pitch, double roll, const double pc[3], double W[6] ) {
    ModelTrack tr = *tr0;
    tr.padNx = nx; tr.padNy = ny;
    // Body -> world rotation R = Rx(roll) * Ry(pitch), the pad centre at pc.
    double cp = cos( pitch ), sp = sin( pitch ), cr = cos( roll ), sr = sin( roll );
    double Ry[3][3] = { { cp, 0, sp }, { 0, 1, 0 }, { -sp, 0, cp } };
    double Rx[3][3] = { { 1, 0, 0 }, { 0, cr, -sr }, { 0, sr, cr } };
    double R[3][3];
    for ( int a = 0 ; a < 3 ; a++ ) for ( int b = 0 ; b < 3 ; b++ ) {
        R[a][b] = 0;
        for ( int k = 0 ; k < 3 ; k++ ) R[a][b] += Rx[a][k] * Ry[k][b];
    }
    double c[3], rad;
    gndPadBound( &tr, c, &rad );
    double u[3] = { 0, 0, 0 };
    memset( W, 0, 6 * sizeof *W );
    for ( int k = 0 ; k < gndPadSamples( &tr ) ; k++ ) {
        double t[3], w, p[3];
        gndPadSample( &tr, k, t, &w );
        for ( int a = 0 ; a < 3 ; a++ )
            p[a] = pc[a] + R[a][0]*( t[0] - c[0] ) + R[a][1]*( t[1] - c[1] ) + R[a][2]*( t[2] - c[2] );
        GndPointForce pf;
        if ( !gndPointForceA( prm, gnd, p, u, w, NULL, &pf ) ) continue;
        double r[3] = { p[0] - pc[0], p[1] - pc[1], p[2] - pc[2] };
        W[0] += r[1]*pf.f[2] - r[2]*pf.f[1];
        W[1] += r[2]*pf.f[0] - r[0]*pf.f[2];
        W[2] += r[0]*pf.f[1] - r[1]*pf.f[0];
        for ( int a = 0 ; a < 3 ; a++ ) W[3+a] += pf.f[a];
    }
}

static double wrenchDiff( const double A[6], const double B[6], double len ) {
    double e = 0;
    for ( int k = 0 ; k < 3 ; k++ ) e = fmax( e, fabs( A[k] - B[k] ) / len );
    for ( int k = 3 ; k < 6 ; k++ ) e = fmax( e, fabs( A[k] - B[k] ) );
    return e;
}

static int checkPadSampling( const Model *mdl, const GroundContactParams *prm0 ) {
    const ModelTrack *tr = NULL;
    for ( int t = 0 ; t < mdl->ntrack ; t++ ) if ( mdl->track[t].hasPad ) { tr = &mdl->track[t]; break; }
    if ( !tr ) return 0;
    GroundContactParams prm = *prm0;
    prm.enableFriction = 0;
    prm.dt = 0;

    static ModelGround gnd;
    memset( &gnd, 0, sizeof gnd );
    gnd.has = 1;
    gnd.kn  = mdl->ground.has ? mdl->ground.kn : 1e5;
    gnd.mu  = 0.8;

    // (a) Invariance, on the plane z = 0 with the pad 6 mm in at its centre --
    // deep enough that every pose below keeps the whole face in contact, which
    // is what makes the pressure linear and the rule exact.
    gnd.terrain.kind = TERRAIN_PLANE;
    gnd.terrain.n[2] = 1.0;
    //
    // THE FORCE is the integral of a linear pressure, which the trapezoid rule
    // gets exactly, so it must match across grids to roundoff. THE MOMENT is
    // the integral of x times it, a QUADRATIC, which the rule does not: on a
    // grid of spacing h over length L it returns the elastic foundation's
    // value times 1 + 2*(h/L)^2. Four corners (h = L) are therefore THREE
    // times as stiff in pitch and roll as the foundation they approximate,
    // and refining the grid relaxes that towards 1. Asserted to the formula,
    // because it is the one thing a finer grid changes on flat ground.
    static const int G[][2] = { { 2, 2 }, { 3, 2 }, { 5, 3 }, { 8, 4 }, { 16, 2 } };
    const int NG = (int)( sizeof G / sizeof G[0] ), NREF = 2001;
    double worstInv = 0, worstMom = 0;
    double poses[][2] = { { 0, 0 }, { 0.02, 0 }, { 0, 0.01 }, { 0.01, 0.01 } };   // pitch, roll (rad)
    for ( int ps = 0 ; ps < 4 ; ps++ ) {
        double pc[3] = { 0, 0, -0.006 }, W0[6], W[6], Wf[6];
        padWrench( &prm, &gnd, tr, 2, 2, poses[ps][0], poses[ps][1], pc, W0 );
        padWrench( &prm, &gnd, tr, NREF, NREF, poses[ps][0], poses[ps][1], pc, Wf );
        for ( int g = 0 ; g < NG ; g++ ) {
            padWrench( &prm, &gnd, tr, G[g][0], G[g][1], poses[ps][0], poses[ps][1], pc, W );
            double e = 0;
            for ( int k = 3 ; k < 6 ; k++ ) e = fmax( e, fabs( W[k] - W0[k] ) / fabs( W0[5] ) );
            if ( e > worstInv ) worstInv = e;
            if ( e > 1e-12 ) {
                printf( "contact: FAIL: a %d x %d pad and the 2 x 2 corners disagree on the force on a "
                        "plane by %.3e relative (pose %d) -- the weights do not integrate a linear pressure\n",
                        G[g][0], G[g][1], e, ps );
                return 1;
            }
            // Pure pitch loads only M_y, pure roll only M_x.
            if ( ps == 1 || ps == 2 ) {
                int k = ps == 1 ? 1 : 0, n = ps == 1 ? G[g][0] : G[g][1];
                double want = Wf[k] * ( 1.0 + 2.0 / ( (double)( n - 1 ) * ( n - 1 ) ) )
                                    / ( 1.0 + 2.0 / ( (double)( NREF - 1 ) * ( NREF - 1 ) ) );
                double em = fabs( W[k] - want ) / fabs( want );
                if ( em > worstMom ) worstMom = em;
                if ( em > 1e-9 ) {
                    printf( "contact: FAIL: a %d x %d pad's %s moment is %.6g, not the foundation's "
                            "%.6g times 1 + 2/(n-1)^2 = %.6g\n", G[g][0], G[g][1],
                            ps == 1 ? "pitch" : "roll", W[k], Wf[k], want );
                    return 1;
                }
            }
        }
    }
    (void)wrenchDiff;

    // (b) The lip: level at z = 0 behind x = 0, a sheer 0.3 m drop in front,
    // sharp. The pad is pitched nose-down by 8 degrees and its face passes
    // 4 mm under the lip, so it is in the solid only over the tent between the
    // lip and where the face climbs back out of the top surface.
    gnd.terrain.kind = TERRAIN_PROFILE;
    ModelTerrain *tn = &gnd.terrain;
    tn->nsrc = 3; tn->fillet = 0;
    tn->e0[0] = -1; tn->e0[1] = 0; tn->e1[0] = 1; tn->e1[1] = 0;
    tn->sx[0] = -1.0; tn->sz[0] = 0.0; tn->sr[0] = 0;
    tn->sx[1] =  0.0; tn->sz[1] = 0.0; tn->sr[1] = 0;
    tn->sx[2] =  0.0; tn->sz[2] = -0.3; tn->sr[2] = 0;
    char err[ 256 ];
    if ( modelTerrainBuild( tn, err, sizeof err ) ) { printf( "contact: FAIL: lip course: %s\n", err ); return 1; }

    const double PITCH = 8.0 * 3.14159265358979323846 / 180.0, DEPTH = 0.004;
    // Face at x = 0 is DEPTH below the lip, climbing towards -x.
    double pc[3] = { 0, 0, -DEPTH };
    // The reference: the same point law over a 20001 x 2 grid. The terrain is
    // extruded along y and the pad is not rolled, so two lines across the
    // width are already exact and the fine grid is an integral along x.
    double Wref[6];
    padWrench( &prm, &gnd, tr, 20001, 2, PITCH, 0, pc, Wref );
    double Fref = sqrt( Wref[3]*Wref[3] + Wref[5]*Wref[5] );
    if ( Fref <= 0 ) {
        printf( "contact: FAIL: the lip reference integral is zero -- the pose does not reach the lip\n" );
        return 1;
    }

    static const int NXS[] = { 2, 3, 5, 9, 16 };
    const int NNX = (int)( sizeof NXS / sizeof NXS[0] );
    double rel[ 8 ], lumpLo[ 8 ], lumpHi[ 8 ];
    for ( int g = 0 ; g < NNX ; g++ ) {
        double W[6];
        padWrench( &prm, &gnd, tr, NXS[g], 2, PITCH, 0, pc, W );
        rel[g] = sqrt( W[3]*W[3] + W[5]*W[5] ) / Fref;
        // Lumpiness: slide the pad along its own face by up to one sample
        // spacing, the period of the quadrature error, so the lip meets the
        // face at a different place between samples each time. Only for grids
        // fine enough that the lip stays well inside the pad while it slides.
        lumpLo[g] = HUGE_VAL; lumpHi[g] = 0;
        double sp = tr->padLen / ( NXS[g] - 1 );
        if ( sp > 0.25 * tr->padLen ) { lumpLo[g] = lumpHi[g] = -1; continue; }
        for ( int s = 0 ; s < 16 ; s++ ) {
            double sh = sp * s / 16.0, pcs[3] = { pc[0] + sh * cos( PITCH ), 0, pc[2] - sh * sin( PITCH ) };
            // The face still passes DEPTH under the lip: shift along the face.
            double Ws[6], Wr[6];
            padWrench( &prm, &gnd, tr, NXS[g], 2, PITCH, 0, pcs, Ws );
            padWrench( &prm, &gnd, tr, 2001, 2, PITCH, 0, pcs, Wr );
            double fr = sqrt( Wr[3]*Wr[3] + Wr[5]*Wr[5] );
            if ( fr <= 0 ) continue;
            double r = sqrt( Ws[3]*Ws[3] + Ws[5]*Ws[5] ) / fr;
            lumpLo[g] = fmin( lumpLo[g], r ); lumpHi[g] = fmax( lumpHi[g], r );
        }
    }

    // The corners cannot see it: that is the failure being fixed, asserted so
    // the fixture keeps posing the case it claims to.
    if ( rel[0] != 0 ) {
        printf( "contact: FAIL: the lip fixture is touched by the pad corners (%.3g of the "
                "reference) -- it no longer poses the mid-pad case\n", rel[0] );
        return 1;
    }
    printf( "contact: ground: pad sampling: on a plane every grid matches the 2 x 2 force to %.2e "
            "relative, and its pitch and roll moments are the foundation's times 1 + 2/(n-1)^2 to "
            "%.2e (corners: 3x); a lip under mid-pad (%.0f mm in, %.0f deg, reference %.4g N) is "
            "seen as", worstInv, worstMom, 1e3 * DEPTH, PITCH * 180 / 3.14159265358979323846, Fref );
    for ( int g = 0 ; g < NNX ; g++ ) {
        if ( lumpLo[g] < 0 ) printf( "%s %dx2 %.3f", g ? "," : "", NXS[g], rel[g] );
        else printf( "%s %dx2 %.3f (%.3f-%.3f sliding)", g ? "," : "", NXS[g], rel[g], lumpLo[g], lumpHi[g] );
    }
    printf( " of it\n" );
    return 0;
}

// ---------------------------------------------------------------------------
// Anchored friction, on ONE point mass resting on the model's terrain: does it
// hold, does it slide, and does it stay put while its load vibrates?
//
// A fixed-state sweep cannot ask any of these -- the law has a state, and
// holding is a property of where that state goes over time. So this steps the
// point through gndPointForceA the way the simulator steps a shoe corner
// (drift/kick/drift, the force at the midpoint position, dt set so the
// friction runs in its implicit mode), with the point's weight along the
// terrain normal and a tangential load eased in over T_LOAD so the answer is
// the law's and not the transient's.
//
// The mass is mEff, the static share per point, so the normal load is the
// one the law is sized for.
// ---------------------------------------------------------------------------
typedef struct {
    double xA, xB;   // mean tangential displacement over [T-2, T-1] and [T-1, T]
    double vA, vB;   // tangential velocity at T-1 and at T
    double coneOver; // worst (|f_t| - mu*fN) / (mu*fN) over the run
} AnchorRun;

static void anchorStep( const Model *mdl, const GroundContactParams *prm, GndAnchor *an,
                        double loadFrac, double vibFrac, double T, AnchorRun *out ) {
    const ModelGround *gnd = &mdl->ground;
    double gMag = 0;
    for ( int k = 0 ; k < 3 ; k++ ) gMag += mdl->gravity[k] * mdl->gravity[k];
    gMag = sqrt( gMag );
    double m = prm->mEff, W = m * gMag, kn = gnd->kn;

    // Terrain normal and a tangent at the surface point nearest the origin.
    double o[3] = { 0, 0, 0 }, c[3], dd, n[3];
    terrainFoot( &gnd->terrain, o, c );
    terrainSdf( &gnd->terrain, c, &dd, n );
    double e[3] = { 1.0 - n[0]*n[0], -n[0]*n[1], -n[0]*n[2] };
    double en = sqrt( e[0]*e[0] + e[1]*e[1] + e[2]*e[2] );
    for ( int k = 0 ; k < 3 ; k++ ) e[k] /= en;

    // Start at the static sink: the depth that carries W along n.
    double p[3], u[3] = { 0, 0, 0 }, p0[3];
    for ( int k = 0 ; k < 3 ; k++ ) p[k] = c[k] - ( W / kn ) * n[k];
    for ( int k = 0 ; k < 3 ; k++ ) p0[k] = p[k];

    // The step the simulator would pick for this spring, 90 samples a period,
    // and with it the implicit friction mode.
    GroundContactParams pr = *prm;
    pr.dt = 2.0 * 3.14159265358979323846 * sqrt( m / kn ) / 90.0;
    int nsteps = (int)( T / pr.dt );

    // The load is eased in over T_LOAD, which is several tangential periods
    // on every model (m113's is 0.18 s at mEff 90 kg). Ramp it over one period
    // instead and the overshoot alone crosses breakaway: m113 then slides
    // 0.2 mm on its way up to a load it could have held.
    // The shake is kept well under the normal mode, a whole number of hertz so
    // every one-second window holds whole cycles. Near the mode the point
    // bounces clear of the ground and slides, which is right and is not the
    // question: at 5 Hz m113's point (normal mode 5.6 Hz) walks 3 mm/s.
    const double PI = 3.14159265358979323846, T_LOAD = 1.0;
    double fN0 = sqrt( kn / m ) / ( 2.0 * PI );
    double F_VIB = floor( 0.2 * fN0 ) > 1.0 ? floor( 0.2 * fN0 ) : 1.0;
    memset( out, 0, sizeof *out );
    int nA = 0, nB = 0;

    for ( int s = 0 ; s < nsteps ; s++ ) {
        double tm = ( s + 0.5 ) * pr.dt;
        for ( int k = 0 ; k < 3 ; k++ ) p[k] += 0.5 * pr.dt * u[k];

        GndPointForce pf;
        gndPointForceA( &pr, gnd, p, u, 1.0, an, &pf );

        double r  = tm < T_LOAD ? tm / T_LOAD : 1.0;
        double Ft = loadFrac * gnd->mu * W * r * r * ( 3.0 - 2.0 * r );
        double Wn = W * ( 1.0 + ( tm > T_LOAD ? vibFrac * sin( 2.0 * PI * F_VIB * ( tm - T_LOAD ) ) : 0 ) );

        double fn = 0, ft2 = 0;
        for ( int k = 0 ; k < 3 ; k++ ) fn += pf.f[k] * pf.n[k];
        for ( int k = 0 ; k < 3 ; k++ ) { double fk = pf.f[k] - fn * pf.n[k]; ft2 += fk * fk; }
        double lim = gnd->mu * pf.fN;
        if ( lim > 0 && ( sqrt( ft2 ) - lim ) / lim > out->coneOver ) out->coneOver = ( sqrt( ft2 ) - lim ) / lim;

        for ( int k = 0 ; k < 3 ; k++ )
            u[k] += pr.dt * ( pf.f[k] - Wn * n[k] + Ft * e[k] ) / m;
        for ( int k = 0 ; k < 3 ; k++ ) p[k] += 0.5 * pr.dt * u[k];

        double te = ( s + 1 ) * pr.dt, x = 0, v = 0;
        for ( int k = 0 ; k < 3 ; k++ ) { x += ( p[k] - p0[k] ) * e[k]; v += u[k] * e[k]; }
        if ( te > T - 2.0 && te <= T - 1.0 ) { out->xA += x; nA++; out->vA = v; }
        if ( te > T - 1.0 )                  { out->xB += x; nB++; out->vB = v; }
    }
    if ( nA ) out->xA /= nA;
    if ( nB ) out->xB /= nB;
}

static int checkGroundAnchorHold( const Model *mdl, const GroundContactParams *prm ) {
    if ( !mdl->ground.has || mdl->ground.mu <= 0 ) return 0;
    static GndAnchor an;                         // one corner's worth
    AnchorRun a, ra, va, rv;
    double gMag = 0;
    for ( int k = 0 ; k < 3 ; k++ ) gMag += mdl->gravity[k] * mdl->gravity[k];
    gMag = sqrt( gMag );
    double W = prm->mEff * gMag, mu = mdl->ground.mu, kt = prm->ktFrac * mdl->ground.kn;

    // HOLD at 90% of breakaway. At rest the spring alone carries the load, so
    // the point must sit at F/kt -- not near it, AT it, since any slide on the
    // way would have moved the anchor -- and stop there. Window means, one
    // second apiece, so the last of the ring-down averages out.
    memset( &an, 0, sizeof an );
    anchorStep( mdl, prm, &an, 0.9, 0.0, 6.0, &a );
    double xWant = 0.9 * mu * W / kt;
    double drift = fabs( a.xB - a.xA );
    if ( fabs( a.xB - xWant ) > 1e-4 * xWant || drift > 1e-6 * xWant || a.coneOver > 1e-12 ) {
        printf( "contact: FAIL: anchored friction does not hold 0.9 of breakaway: sits at %.6g m "
                "against F/kt = %.6g, moved %.3g m between the last two seconds, cone excess %.3g\n",
                a.xB, xWant, drift, a.coneOver );
        return 1;
    }

    // The CONTROL: the stateless law under the same load. If it held too, the
    // check above would not be telling the two laws apart.
    anchorStep( mdl, prm, NULL, 0.9, 0.0, 6.0, &ra );
    double regDrift = fabs( ra.xB - ra.xA );
    if ( regDrift < 1e3 * drift || regDrift < 1e3 * 1e-6 * xWant ) {
        printf( "contact: FAIL: the hold check cannot tell the laws apart -- regularized friction "
                "moved only %.3g m a second against anchored %.3g m\n", regDrift, drift );
        return 1;
    }

    // SLIDE at 110%: past breakaway the friction must be exactly mu*fN, so the
    // point accelerates at (1.1 - 1)*mu*g along the load.
    memset( &an, 0, sizeof an );
    anchorStep( mdl, prm, &an, 1.1, 0.0, 3.0, &a );
    double acc = a.vB - a.vA, accWant = 0.1 * mu * gMag;     // over one second
    // The cone itself is exact (coneOver); what is loose is that mean fN over
    // the second is W only to the extent the normal mode has rung down, which
    // on track_min leaves 1e-3 in the acceleration.
    if ( fabs( acc - accWant ) > 5e-3 * accWant || a.coneOver > 1e-12 ) {
        printf( "contact: FAIL: anchored friction past breakaway accelerates at %.6g m/s^2 "
                "against (1.1 - 1)*mu*g = %.6g, cone excess %.3g\n", acc, accWant, a.coneOver );
        return 1;
    }

    // NO WALKING UNDER VIBRATION: half of breakaway, with the normal load
    // swinging +/-30% well below the normal mode, so the cone never comes
    // within 0.2 of the load.
    // LuGre walks under exactly this; an elastic bristle inside its cone must
    // not. Each window is five whole cycles.
    memset( &an, 0, sizeof an );
    anchorStep( mdl, prm, &an, 0.5, 0.3, 6.0, &va );
    double vibDrift = fabs( va.xB - va.xA );
    if ( vibDrift > 1e-6 * xWant || va.coneOver > 1e-12 ) {
        printf( "contact: FAIL: anchored friction walks under a vibrating load: %.3g m a second "
                "at half of breakaway (cone excess %.3g)\n", vibDrift, va.coneOver );
        return 1;
    }
    anchorStep( mdl, prm, NULL, 0.5, 0.3, 6.0, &rv );

    printf( "contact: ground: anchored friction holds 0.9 of breakaway at F/kt = %.4g m, moving "
            "%.2g m/s (regularized: %.3g m/s); slides at 1.1 accelerating at %.6f of (1.1 - 1)*mu*g; "
            "and moves %.2g m/s under a +/-30%% vibrating load (regularized: %.3g m/s)\n",
            xWant, drift, regDrift, acc / accWant, vibDrift, fabs( rv.xB - rv.xA ) );
    return 0;
}

int main( int argc, char **argv ) {
    const char *path = argc > 1 ? argv[ 1 ] : "../models/m113.mech";
    Model mdl;
    char err[ 256 ];
    if ( modelLoad( path, &mdl, err, sizeof err ) ) {
        fprintf( stderr, "contact: %s\n", err );
        return 1;
    }
    if ( mdl.ntrack && trackContactCheckModel( &mdl, err, sizeof err ) ) {
        fprintf( stderr, "contact: FAIL: %s\n", err );
        return 1;
    }
    if ( groundContactCheckModel( &mdl, err, sizeof err ) ) {
        fprintf( stderr, "contact: FAIL: %s\n", err );
        return 1;
    }

    TrackContactParams prm;
    trackContactDefaults( &mdl, &prm );
    GroundContactParams gprm;
    groundContactDefaults( &mdl, &gprm );

    printf( "contact: %s: %d track band(s), %s\n", path, mdl.ntrack,
            mdl.ground.has ? "ground declared" : "no ground" );
    if ( checkBalanceAndPurity( &mdl, &prm ) ) return 1;
    if ( checkSmoothness( &mdl, &prm ) )       return 1;
    if ( checkToothLaw( &mdl, &prm ) )         return 1;
    if ( checkDesignPose( &mdl, &prm ) )       return 1;
    if ( checkDriveTorque( &mdl, &prm ) )      return 1;
    if ( checkPassivity( &mdl, &prm ) )        return 1;

    // The road-wheel face law, which none of the above reaches: every one of
    // them drives trkPairForce, and road wheels stopped going through it when
    // the face primitive landed. Inert on a band with no non-'end' rollers.
    if ( checkFacePartition( &mdl, &prm ) )    return 1;
    if ( checkFaceGradient( &mdl, &prm ) )     return 1;
    if ( checkFacePassivity( &mdl, &prm ) )    return 1;
    if ( checkFaceBends( &mdl, &prm ) )        return 1;

    // Semi-implicit friction. The helper property first, then the passivity and
    // cone checks AGAIN at a stepper's dt -- both must hold in either mode, and
    // running them only at dt = 0 would leave the mode the simulator actually
    // uses untested.
    if ( checkFrictionImplicit() )             return 1;
    {
        TrackContactParams prmDt = prm;
        prmDt.dt = 1.0e-4;
        if ( checkPassivity( &mdl, &prmDt ) )     return 1;
        if ( checkFacePassivity( &mdl, &prmDt ) ) return 1;
    }

    // Ground. Every one of these is inert on a model with no 'ground' block,
    // except the balance check, which asserts the engine produces nothing at
    // all -- the same thing the track checks assert for a model with no band.
    if ( checkGroundBalance( &mdl, &gprm ) )          return 1;
    if ( checkGroundSmoothness( "model terrain", &mdl.ground, &gprm ) ) return 1;
    if ( checkGroundGradient( &mdl, &gprm ) )         return 1;
    if ( mdl.ground.has && checkTerrainSdf( "model terrain", &mdl.ground.terrain ) ) return 1;
    if ( checkGroundPassivityAndCone( "model terrain", &mdl.ground, &gprm ) ) return 1;
    {
        GroundContactParams gprmDt = gprm;
        gprmDt.dt = 1.0e-4;
        if ( checkGroundPassivityAndCone( "model terrain", &mdl.ground, &gprmDt ) ) return 1;
    }
    if ( checkGroundAnchorHold( &mdl, &gprm ) )       return 1;

    // PROFILE TERRAIN, on a built-in test course, for every model that has a
    // pad to put on it -- so the profile evaluator is held to the same checks
    // whatever terrain the model itself happens to declare. Twice: sharp, which
    // exercises the vertex pseudo-normals, and filleted, which exercises the
    // fillet construction.
    int padded = 0;
    for ( int t = 0 ; t < mdl.ntrack ; t++ ) if ( mdl.track[t].hasPad ) padded = 1;
    if ( padded ) {
        static ModelGround course;
        course = mdl.ground;
        course.has = 1;
        if ( course.kn <= 0 ) course.kn = 1e5;
        if ( course.mu <= 0 ) course.mu = 0.8;
        const double FILLET[2] = { 0.0, 0.02 };
        const char *LABEL[2]   = { "sharp course", "filleted course" };
        for ( int f = 0 ; f < 2 ; f++ ) {
            if ( buildTestCourse( &course.terrain, FILLET[f] ) ) return 1;
            if ( checkTerrainSdf( LABEL[f], &course.terrain ) )             return 1;
            if ( checkGroundSmoothness( LABEL[f], &course, &gprm ) )        return 1;
            if ( checkGroundPassivityAndCone( LABEL[f], &course, &gprm ) )  return 1;
            GroundContactParams gprmDt = gprm;
            gprmDt.dt = 1.0e-4;
            if ( checkGroundPassivityAndCone( LABEL[f], &course, &gprmDt ) ) return 1;
        }
        if ( checkPadSampling( &mdl, &gprm ) ) return 1;
    }

    printf( "contact: PASS\n" );
    return 0;
}
