/* A tracked vehicle on deformable ground, for a game engine.
 *
 * The whole interface: plain C, no other header of this project but
 * terrain_source.h. Build src/engine/track_engine.c with the generated
 * dynamics_<model>.c of a model with ALE belts (m113_ale) and link both. One
 * binary holds one model, and as many vehicles of it as it likes; each has its own
 * ground, so they do not meet in each other's ruts.
 *
 *     TerrainSource src = { myLandscape, x0, y0, postSpacing, copyPosts };
 *     TrackEngine *v = trkCreate( "m113_ale.mech", "loam.ground", &src, NULL, err, sizeof err );
 *     trkPlace( v, x, y, heading );
 *     every frame:
 *         trkStep( v, &controls, frameSeconds );
 *         trkPoses( v, ... ), trkBelt( v, ... )                 draw the vehicle
 *         trkChangedTiles( v, ... ), trkReadTile( v, ... )      draw its ruts
 *
 * UNITS AND AXES. SI, radians. World z is up, x and y level, right-handed; a
 * vehicle's own x is forward, y left. Positions are doubles, so there is no need
 * to keep the world's origin near the vehicle: move it where they become floats.
 *
 * WHERE TO CALL IT. A step costs about 150 us and 5300 of them make a second, so
 * this wants most of a core. Give it a thread of its own, or a job, WITH A STACK OF
 * AT LEAST 4 MB: the generated dynamics of m113_ale alone keeps 1 MB there. trkStep
 * looks first and refuses if there is not room, since running out would end the
 * process without a word. One vehicle is one thread's at a time; different vehicles
 * may run on different threads. (trkCreate is the exception: one at a time.)
 *
 * Functions returning int return a count or 0, and -1 on failure, when trkError
 * says why. Nothing here prints, and nothing but trkCreate reads a file.
 */
#pragma once
#include <stddef.h>
#include "../contact/terrain_source.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct TrackEngine TrackEngine;

/* All of it may be 0, for the default. */
typedef struct {
    double cell;         /* soil cell, m: 0.05 */
    int    tiles;        /* tiles kept at full precision: 256, some 20 MB. Ruts beyond them are kept too, in 3 KB each */
    double dt;           /* internal step, s: the vehicle's own, about 1.9e-4 */
} TrkConfig;

/* 'groundPath' names a .ground file (models/courses) and gives the soils: its
 * 'soil <m>' line says what the ground is where the source answers with material
 * m, and a material without one is rigid. NULL: the model's own ground. 'src'
 * gives the terrain and is copied; what its 'user' points at must outlive the
 * vehicle. NULL: the terrain in the ground file. Returns NULL on failure, with the
 * reason in err. */
TrackEngine *trkCreate( const char *modelPath, const char *groundPath, const TerrainSource *src,
                        const TrkConfig *config, char *err, size_t errSize );
void         trkDestroy( TrackEngine *e );
const char  *trkError( const TrackEngine *e );
double       trkDt( const TrackEngine *e );

/* Puts the vehicle, at rest and as designed, with its origin over (x, y) and its
 * nose at 'yaw' from world x, lying along the ground there and just touching it.
 * The ground keeps its ruts. Has to be done once before the first step. */
int trkPlace( TrackEngine *e, double x, double y, double yaw );

typedef struct {
    double torque[2];    /* on each belt's sprocket, N.m, > 0 forward, in the model's order of belts */
    int    park;         /* hold the sprockets where they are */
} TrkControls;

/* Goes on by 'seconds', in whole internal steps; what is left over is kept for the
 * next call. Returns how many steps that took. */
int trkStep( TrackEngine *e, const TrkControls *c, double seconds );

/* ---- the vehicle ---- */

typedef struct {
    double p[3];         /* origin, world */
    double R[3][3];      /* R[k] is world axis k in the body's axes: world = p + R body */
} TrkPose;

typedef struct {
    double  time;
    TrkPose hull;
    double  vel[3];      /* the hull origin's, world */
    int     belts;
    double  beltSpeed[2];/* of the track over the hull, m/s */
    double  load;        /* the ground's vertical push in the last step, N */
    double  sinkage;     /* of the deepest pad below the undisturbed ground, m */
    int     noGround;    /* cells under the tracks where the source had nothing: the
                            vehicle is not held up there */
    int     tooSteep;    /* pieces of belt in ground too steep for them */
    int     lostTiles;   /* tiles whose ruts were lost, for want of memory */
} TrkState;

void trkGetState( const TrackEngine *e, TrkState *out );
/* Every body, in the .mech file's order; the hull is 0 on m113_ale. Returns how many there are. */
int  trkPoses( TrackEngine *e, TrkPose *out, int max );
/* Points along belt b's pins, world, from the rear roller under the vehicle to the front
 * one; the run on top is the straight line back. Returns how many there are. */
int  trkBelt( TrackEngine *e, int b, double (*xyz)[3], int max );

/* ---- the ground ---- */

#define TRK_TILE 32      /* cells per tile side */

typedef struct {
    int           ti, tj;
    double        x, y;                          /* centre of cell (0, 0); cell (i, j) is ( i cell, j cell ) on */
    double        cell;
    double        z0;                            /* h is above this */
    float         h[ TRK_TILE * TRK_TILE ];      /* [ i + TRK_TILE*j ]: undisturbed ground */
    float         rut[ TRK_TILE * TRK_TILE ];    /* how far below that it is now: draw z0 + h - rut */
    unsigned char mat[ TRK_TILE * TRK_TILE ];
} TrkTile;

/* Up to 'max' tiles whose ruts have changed since they were last returned here.
 * Returns how many: if 'max', ask again. */
int trkChangedTiles( TrackEngine *e, int (*tiles)[2], int max );
/* Any tile, touched or not. The surface goes smoothly through the source's posts,
 * so it is not quite the flat triangles an engine draws between them. */
int trkReadTile( TrackEngine *e, int ti, int tj, TrkTile *out );
/* The posts in x0..x1 by y0..y1 have changed, and the source answers with the new
 * ones already. fresh: the ground there is new (a crater, fill) and has no ruts;
 * otherwise they stay, at the depth they had. Raised under a vehicle, rigid ground
 * throws it up, and soil is mostly pressed down again: 6 mm of 50 lift m113_ale on
 * loam. */
int trkTerrainEdited( TrackEngine *e, double x0, double y0, double x1, double y1, int fresh );

/* ---- saving ---- */

/* Writes the vehicle and its ground into buf and returns the size, or only returns
 * the size if 'cap' is less. A few MB. The terrain is not in it: it is the engine's. */
size_t trkSave( TrackEngine *e, void *buf, size_t cap );
/* Makes the vehicle and its ground what they were. The run then goes on exactly as
 * it did, to the bit, given the same terrain, controls and seconds. The vehicle must
 * have been made with the same model, soils and config, by the same build. A save that
 * does not fit or is damaged is refused and changes nothing. All ruts, those that
 * are gone too, come up as changed. */
int    trkRestore( TrackEngine *e, const void *buf, size_t size );

#ifdef __cplusplus
}
#endif
