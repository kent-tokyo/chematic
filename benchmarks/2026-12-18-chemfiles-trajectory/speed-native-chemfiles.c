/* Minimal chemfiles C API sequential reader, for use with speed-native.py. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct CHFL_TRAJECTORY CHFL_TRAJECTORY;
typedef struct CHFL_FRAME CHFL_FRAME;
typedef double chfl_vector3d[3];
extern CHFL_TRAJECTORY *chfl_trajectory_open(const char *, char);
extern void chfl_trajectory_close(const CHFL_TRAJECTORY *);
extern CHFL_FRAME *chfl_frame(void);
extern void chfl_free(const void *);
extern int chfl_trajectory_read(CHFL_TRAJECTORY *, CHFL_FRAME *);
extern int chfl_frame_positions(CHFL_FRAME *, chfl_vector3d **, uint64_t *);
extern const char *chfl_last_error(void);

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    char *end;
    unsigned long expected_frames = strtoul(argv[2], &end, 10);
    if (*end || !expected_frames) return 2;
    unsigned long expected_atoms = strtoul(argv[3], &end, 10);
    if (*end || !expected_atoms) return 2;
    CHFL_TRAJECTORY *trajectory = chfl_trajectory_open(argv[1], 'r');
    CHFL_FRAME *frame = chfl_frame();
    if (!trajectory || !frame) {
        fprintf(stderr, "%s\n", chfl_last_error());
        return 1;
    }
    double checksum = 0;
    for (unsigned long i = 0; i < expected_frames; i++) {
        chfl_vector3d *positions;
        uint64_t atoms;
        if (chfl_trajectory_read(trajectory, frame) ||
            chfl_frame_positions(frame, &positions, &atoms) || atoms != expected_atoms) {
            fprintf(stderr, "frame %lu: %s\n", i, chfl_last_error());
            chfl_free(frame);
            chfl_trajectory_close(trajectory);
            return 1;
        }
        checksum += positions[atoms - 1][0];
    }
    chfl_free(frame);
    chfl_trajectory_close(trajectory);
    printf("{\"frames\":%lu,\"checksum\":%.3f}\n", expected_frames, checksum);
    return 0;
}
