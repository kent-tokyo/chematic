#ifndef CHEMATIC_WASM_MATH_H
#define CHEMATIC_WASM_MATH_H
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
double modf(double x, double *ip);
double frexp(double x, int *e);
double ldexp(double x, int e);
#endif
