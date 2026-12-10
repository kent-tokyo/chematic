#ifndef CHEMATIC_WASM_LOCALE_H
#define CHEMATIC_WASM_LOCALE_H
#include <stddef.h>
#define LC_ALL 0
#define LC_NUMERIC 4
char *setlocale(int category, const char *locale);
#endif
