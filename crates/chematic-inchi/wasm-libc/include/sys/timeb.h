#ifndef CHEMATIC_WASM_SYS_TIMEB_H
#define CHEMATIC_WASM_SYS_TIMEB_H
#include <time.h>
struct _timeb { time_t time; unsigned short millitm; short timezone; short dstflag; };
void _ftime(struct _timeb *t);
#endif
