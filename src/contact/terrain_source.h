// Where terrain comes from: a callback that copies a block of height posts. A
// game engine implements this; heightfield.h makes a smooth surface of it. Kept
// apart from everything else because it is part of the engine's interface
// (../engine/track_engine.h), which drags in nothing of the model.

#pragma once

// Post (i, j) is at world ( x0 + i dx, y0 + j dx ), metres, z up.
typedef struct {
    void  *user;
    double x0, y0;       // world position of post (0, 0)
    double dx;           // post spacing, both ways
    // Copies the block of ni x nj posts starting at (i0, j0): h[ i + ni*j ] is
    // the height of post (i0 + i, j0 + j) and mat[ i + ni*j ] its material.
    // Returns 0 on success. Nonzero means the block is not available (off the
    // map, or not streamed in yet) and the outputs are ignored.
    int  (*posts)( void *user, int i0, int j0, int ni, int nj, float *h, unsigned char *mat );
} TerrainSource;
