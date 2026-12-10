#ifndef CHEMATIC_WASM_STDLIB_H
#define CHEMATIC_WASM_STDLIB_H
#include <stddef.h>
#define EXIT_SUCCESS 0
#define EXIT_FAILURE 1
#define RAND_MAX 2147483647
/* Implemented in Rust (src/native/wasm_libc.rs) under prefixed names. */
#define malloc chematic_wasm_malloc
#define calloc chematic_wasm_calloc
#define realloc chematic_wasm_realloc
#define free chematic_wasm_free
#define strtod chematic_wasm_strtod
void *malloc(size_t n);
void *calloc(size_t n, size_t size);
void *realloc(void *p, size_t n);
void free(void *p);
void qsort(void *base, size_t n, size_t size, int (*cmp)(const void *, const void *));
double strtod(const char *s, char **end);
double atof(const char *s);
long strtol(const char *s, char **end, int base);
unsigned long strtoul(const char *s, char **end, int base);
long long strtoll(const char *s, char **end, int base);
unsigned long long strtoull(const char *s, char **end, int base);
int atoi(const char *s);
long atol(const char *s);
int abs(int x);
long labs(long x);
void exit(int code) __attribute__((noreturn));
void abort(void) __attribute__((noreturn));
char *getenv(const char *name);
int rand(void);
void srand(unsigned seed);
#endif
