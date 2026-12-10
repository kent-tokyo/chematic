#ifndef CHEMATIC_WASM_MATH_H
#define CHEMATIC_WASM_MATH_H
/* Implemented in Rust (libm) under prefixed names, so Rust's own math
   symbols are never replaced. */
#define atan2 chematic_wasm_atan2
#define atan chematic_wasm_atan
#define acos chematic_wasm_acos
#define asin chematic_wasm_asin
#define cos chematic_wasm_cos
#define sin chematic_wasm_sin
#define tan chematic_wasm_tan
#define exp chematic_wasm_exp
#define log chematic_wasm_log
#define log10 chematic_wasm_log10
#define pow chematic_wasm_pow
#define sqrt chematic_wasm_sqrt
#define fabs chematic_wasm_fabs
#define floor chematic_wasm_floor
#define ceil chematic_wasm_ceil
#define round chematic_wasm_round
#define trunc chematic_wasm_trunc
#define fmod chematic_wasm_fmod
#define HUGE_VAL __builtin_huge_val()
#define M_PI 3.14159265358979323846
double atan2(double y, double x);
double atan(double x);
double acos(double x);
double asin(double x);
double cos(double x);
double sin(double x);
double tan(double x);
double exp(double x);
double log(double x);
double log10(double x);
double pow(double x, double y);
double sqrt(double x);
double fabs(double x);
#define fabsl(x) fabs(x)
double floor(double x);
double ceil(double x);
double round(double x);
double trunc(double x);
double fmod(double x, double y);
#endif
