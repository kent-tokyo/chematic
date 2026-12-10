#ifndef CHEMATIC_WASM_TIME_H
#define CHEMATIC_WASM_TIME_H
#include <stddef.h>
typedef long clock_t;
typedef long long time_t;
#define CLOCKS_PER_SEC 1000000L
#define clock chematic_wasm_clock
clock_t clock(void);
time_t time(time_t *t);
#endif
