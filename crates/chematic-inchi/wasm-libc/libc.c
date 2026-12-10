/*
 * Minimal C library for building the IUPAC InChI library for
 * wasm32-unknown-unknown, where no C library exists.
 *
 * Memory allocation, math, strtod, clock and the printing of floating-point
 * numbers are implemented in Rust (src/native/wasm_libc.rs). Everything else
 * the InChI sources call is here. Files are not available: fopen returns
 * NULL and output to streams is dropped. The library is only called through
 * its in-memory API, which never needs a file.
 */
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/timeb.h>
#include <time.h>

int errno;

struct chematic_file { int unused; };
static struct chematic_file chematic_streams[3];
FILE *stdin = &chematic_streams[0];
FILE *stdout = &chematic_streams[1];
FILE *stderr = &chematic_streams[2];

/* ---- ctype (C locale) ---------------------------------------------------- */

int isdigit(int c) { return c >= '0' && c <= '9'; }
int isupper(int c) { return c >= 'A' && c <= 'Z'; }
int islower(int c) { return c >= 'a' && c <= 'z'; }
int isalpha(int c) { return isupper(c) || islower(c); }
int isalnum(int c) { return isalpha(c) || isdigit(c); }
int isxdigit(int c) { return isdigit(c) || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F'); }
int isspace(int c) { return c == ' ' || (c >= '\t' && c <= '\r'); }
int iscntrl(int c) { return (c >= 0 && c < 32) || c == 127; }
int isprint(int c) { return c >= 32 && c < 127; }
int isgraph(int c) { return c > 32 && c < 127; }
int ispunct(int c) { return isgraph(c) && !isalnum(c); }
int tolower(int c) { return isupper(c) ? c + ('a' - 'A') : c; }
int toupper(int c) { return islower(c) ? c - ('a' - 'A') : c; }

/* ---- strings ------------------------------------------------------------- */

void *memchr(const void *s, int c, size_t n) {
    const unsigned char *p = s;
    for (; n; n--, p++)
        if (*p == (unsigned char)c) return (void *)p;
    return NULL;
}

size_t strlen(const char *s) {
    const char *p = s;
    while (*p) p++;
    return (size_t)(p - s);
}

char *strcpy(char *d, const char *s) {
    char *r = d;
    while ((*d++ = *s++)) {}
    return r;
}

char *stpcpy(char *d, const char *s) {
    while ((*d = *s++)) d++;
    return d;
}

char *strncpy(char *d, const char *s, size_t n) {
    size_t i = 0;
    for (; i < n && s[i]; i++) d[i] = s[i];
    for (; i < n; i++) d[i] = 0;
    return d;
}

char *strcat(char *d, const char *s) {
    strcpy(d + strlen(d), s);
    return d;
}

char *strncat(char *d, const char *s, size_t n) {
    char *e = d + strlen(d);
    while (n-- && *s) *e++ = *s++;
    *e = 0;
    return d;
}

int strcmp(const char *a, const char *b) {
    while (*a && *a == *b) a++, b++;
    return (unsigned char)*a - (unsigned char)*b;
}

int strncmp(const char *a, const char *b, size_t n) {
    for (; n; n--, a++, b++) {
        if (*a != *b || !*a) return (unsigned char)*a - (unsigned char)*b;
    }
    return 0;
}

char *strchr(const char *s, int c) {
    for (;; s++) {
        if (*s == (char)c) return (char *)s;
        if (!*s) return NULL;
    }
}

char *strrchr(const char *s, int c) {
    const char *r = NULL;
    for (;; s++) {
        if (*s == (char)c) r = s;
        if (!*s) return (char *)r;
    }
}

char *strstr(const char *h, const char *n) {
    size_t len = strlen(n);
    if (!len) return (char *)h;
    for (; *h; h++)
        if (*h == *n && !strncmp(h, n, len)) return (char *)h;
    return NULL;
}

size_t strspn(const char *s, const char *accept) {
    size_t i = 0;
    while (s[i] && strchr(accept, s[i])) i++;
    return i;
}

size_t strcspn(const char *s, const char *reject) {
    size_t i = 0;
    while (s[i] && !strchr(reject, s[i])) i++;
    return i;
}

char *strpbrk(const char *s, const char *accept) {
    s += strcspn(s, accept);
    return *s ? (char *)s : NULL;
}

char *strtok(char *s, const char *delim) {
    static char *next;
    if (!s) s = next;
    if (!s) return NULL;
    s += strspn(s, delim);
    if (!*s) {
        next = NULL;
        return NULL;
    }
    char *end = s + strcspn(s, delim);
    if (*end) {
        *end = 0;
        next = end + 1;
    } else {
        next = NULL;
    }
    return s;
}

char *strdup(const char *s) {
    size_t n = strlen(s) + 1;
    char *d = malloc(n);
    if (d) memcpy(d, s, n);
    return d;
}

char *strerror(int e) {
    (void)e;
    return "error";
}

/* ---- numbers ------------------------------------------------------------- */

static unsigned long long chematic_strtoull(const char *s, char **end, int base, int *neg,
                                            int *overflow) {
    const char *p = s;
    unsigned long long v = 0;
    int any = 0;
    *neg = 0;
    *overflow = 0;
    while (isspace((unsigned char)*p)) p++;
    if (*p == '+' || *p == '-') *neg = *p++ == '-';
    if ((base == 0 || base == 16) && p[0] == '0' && (p[1] == 'x' || p[1] == 'X') &&
        isxdigit((unsigned char)p[2])) {
        p += 2;
        base = 16;
    } else if (base == 0) {
        base = *p == '0' ? 8 : 10;
    }
    for (;; p++) {
        int d;
        if (isdigit((unsigned char)*p)) d = *p - '0';
        else if (isalpha((unsigned char)*p)) d = tolower((unsigned char)*p) - 'a' + 10;
        else break;
        if (d >= base) break;
        any = 1;
        if (v > (ULLONG_MAX - (unsigned)d) / (unsigned)base) *overflow = 1;
        else v = v * (unsigned)base + (unsigned)d;
    }
    if (end) *end = (char *)(any ? p : s);
    return v;
}

long long strtoll(const char *s, char **end, int base) {
    int neg, overflow;
    unsigned long long v = chematic_strtoull(s, end, base, &neg, &overflow);
    if (overflow || v > (unsigned long long)LLONG_MAX + neg) {
        errno = ERANGE;
        return neg ? LLONG_MIN : LLONG_MAX;
    }
    return neg ? (long long)(0 - v) : (long long)v;
}

unsigned long long strtoull(const char *s, char **end, int base) {
    int neg, overflow;
    unsigned long long v = chematic_strtoull(s, end, base, &neg, &overflow);
    if (overflow) {
        errno = ERANGE;
        return ULLONG_MAX;
    }
    return neg ? 0 - v : v;
}

long strtol(const char *s, char **end, int base) {
    long long v = strtoll(s, end, base);
    if (v > LONG_MAX) {
        errno = ERANGE;
        return LONG_MAX;
    }
    if (v < LONG_MIN) {
        errno = ERANGE;
        return LONG_MIN;
    }
    return (long)v;
}

unsigned long strtoul(const char *s, char **end, int base) {
    int neg, overflow;
    unsigned long long v = chematic_strtoull(s, end, base, &neg, &overflow);
    if (overflow || v > ULONG_MAX) {
        errno = ERANGE;
        return ULONG_MAX;
    }
    return neg ? (unsigned long)(0 - v) : (unsigned long)v;
}

int atoi(const char *s) { return (int)strtol(s, NULL, 10); }
long atol(const char *s) { return strtol(s, NULL, 10); }
double atof(const char *s) { return strtod(s, NULL); }
int abs(int x) { return x < 0 ? -x : x; }
long labs(long x) { return x < 0 ? -x : x; }

/* ---- qsort: stable merge sort, as glibc's qsort is for these sizes ------- */

static void chematic_merge(char *a, char *tmp, size_t n, size_t size,
                           int (*cmp)(const void *, const void *)) {
    if (n < 2) return;
    size_t half = n / 2;
    chematic_merge(a, tmp, half, size, cmp);
    chematic_merge(a + half * size, tmp, n - half, size, cmp);
    size_t i = 0, j = half, k = 0;
    while (i < half && j < n) {
        if (cmp(a + j * size, a + i * size) < 0) memcpy(tmp + k++ * size, a + j++ * size, size);
        else memcpy(tmp + k++ * size, a + i++ * size, size);
    }
    while (i < half) memcpy(tmp + k++ * size, a + i++ * size, size);
    while (j < n) memcpy(tmp + k++ * size, a + j++ * size, size);
    memcpy(a, tmp, n * size);
}

void qsort(void *base, size_t n, size_t size, int (*cmp)(const void *, const void *)) {
    if (n < 2 || !size) return;
    char *tmp = malloc(n * size);
    if (tmp) {
        chematic_merge(base, tmp, n, size, cmp);
        free(tmp);
        return;
    }
    /* Out of memory: insertion sort in place, still stable. */
    char *a = base;
    char swap[256];
    for (size_t i = 1; i < n; i++) {
        for (size_t j = i; j > 0 && cmp(a + (j - 1) * size, a + j * size) > 0; j--) {
            char *x = a + (j - 1) * size, *y = a + j * size;
            for (size_t off = 0; off < size; off += sizeof swap) {
                size_t m = size - off < sizeof swap ? size - off : sizeof swap;
                memcpy(swap, x + off, m);
                memcpy(x + off, y + off, m);
                memcpy(y + off, swap, m);
            }
        }
    }
}

/* ---- printf -------------------------------------------------------------- */

/* Formats one double in C style into buf (at most cap bytes, no NUL);
   returns the full length. Implemented in Rust. */
size_t chematic_wasm_format_double(char *buf, size_t cap, double v, int conv, int precision,
                                   int alternate);

struct chematic_out {
    char *buf;
    size_t cap;
    size_t len;
};

static void out_char(struct chematic_out *o, char c) {
    if (o->len + 1 < o->cap) o->buf[o->len] = c;
    o->len++;
}

static void out_pad(struct chematic_out *o, char c, int n) {
    while (n-- > 0) out_char(o, c);
}

static void out_field(struct chematic_out *o, const char *prefix, const char *body, size_t len,
                      int width, int left, int zero) {
    size_t plen = strlen(prefix);
    int pad = width - (int)(plen + len);
    if (!left && !zero) out_pad(o, ' ', pad);
    for (size_t i = 0; i < plen; i++) out_char(o, prefix[i]);
    if (!left && zero) out_pad(o, '0', pad);
    for (size_t i = 0; i < len; i++) out_char(o, body[i]);
    if (left) out_pad(o, ' ', pad);
}

int vsnprintf(char *s, size_t n, const char *fmt, va_list ap) {
    struct chematic_out o = {s, n, 0};
    for (; *fmt; fmt++) {
        if (*fmt != '%') {
            out_char(&o, *fmt);
            continue;
        }
        fmt++;
        int left = 0, plus = 0, space = 0, alt = 0, zero = 0;
        for (;; fmt++) {
            if (*fmt == '-') left = 1;
            else if (*fmt == '+') plus = 1;
            else if (*fmt == ' ') space = 1;
            else if (*fmt == '#') alt = 1;
            else if (*fmt == '0') zero = 1;
            else break;
        }
        int width = 0;
        if (*fmt == '*') {
            width = va_arg(ap, int);
            if (width < 0) {
                left = 1;
                width = -width;
            }
            fmt++;
        } else {
            while (isdigit((unsigned char)*fmt)) width = width * 10 + (*fmt++ - '0');
        }
        int precision = -1;
        if (*fmt == '.') {
            fmt++;
            precision = 0;
            if (*fmt == '*') {
                precision = va_arg(ap, int);
                fmt++;
            } else {
                while (isdigit((unsigned char)*fmt)) precision = precision * 10 + (*fmt++ - '0');
            }
        }
        int size = 0; /* 1 long, 2 long long, -1 short, -2 char, 3 size_t */
        for (;; fmt++) {
            if (*fmt == 'l') size = size == 1 ? 2 : 1;
            else if (*fmt == 'h') size = size == -1 ? -2 : -1;
            else if (*fmt == 'z' || *fmt == 't') size = 3;
            else if (*fmt == 'j') size = 2;
            else if (*fmt == 'L' || *fmt == 'q') size = 2;
            else break;
        }
        char conv = *fmt;
        if (!conv) break;
        if (left) zero = 0;
        char body[512];
        char prefix[4] = "";
        switch (conv) {
        case 'd':
        case 'i':
        case 'u':
        case 'x':
        case 'X':
        case 'o': {
            unsigned long long u;
            int negative = 0;
            if (conv == 'd' || conv == 'i') {
                long long v = size == 2 ? va_arg(ap, long long)
                            : size == 1 ? va_arg(ap, long)
                            : size == 3 ? (long long)va_arg(ap, ptrdiff_t)
                                        : va_arg(ap, int);
                if (size == -1) v = (short)v;
                if (size == -2) v = (signed char)v;
                negative = v < 0;
                u = negative ? 0 - (unsigned long long)v : (unsigned long long)v;
            } else {
                u = size == 2 ? va_arg(ap, unsigned long long)
                  : size == 1 ? va_arg(ap, unsigned long)
                  : size == 3 ? va_arg(ap, size_t)
                              : va_arg(ap, unsigned int);
                if (size == -1) u = (unsigned short)u;
                if (size == -2) u = (unsigned char)u;
            }
            unsigned base = conv == 'o' ? 8 : (conv == 'x' || conv == 'X') ? 16 : 10;
            const char *digits = conv == 'X' ? "0123456789ABCDEF" : "0123456789abcdef";
            char tmp[64];
            size_t len = 0;
            while (u) {
                tmp[len++] = digits[u % base];
                u /= base;
            }
            if (precision < 0 && !len) tmp[len++] = '0';
            while ((int)len < precision) tmp[len++] = '0';
            for (size_t i = 0; i < len; i++) body[i] = tmp[len - 1 - i];
            if (negative) strcpy(prefix, "-");
            else if ((conv == 'd' || conv == 'i') && plus) strcpy(prefix, "+");
            else if ((conv == 'd' || conv == 'i') && space) strcpy(prefix, " ");
            if (alt && base == 16 && len) strcpy(prefix, conv == 'X' ? "0X" : "0x");
            out_field(&o, prefix, body, len, width, left, zero && precision < 0);
            break;
        }
        case 'f':
        case 'F':
        case 'e':
        case 'E':
        case 'g':
        case 'G': {
            double v = va_arg(ap, double);
            int negative = v < 0 || (v == 0 && 1 / v < 0);
            if (negative) v = -v;
            size_t len = chematic_wasm_format_double(body, sizeof body, v, conv,
                                                     precision < 0 ? 6 : precision, alt);
            if (len > sizeof body) len = sizeof body;
            if (negative) strcpy(prefix, "-");
            else if (plus) strcpy(prefix, "+");
            else if (space) strcpy(prefix, " ");
            int finite = v - v == 0;
            out_field(&o, prefix, body, len, width, left, zero && finite);
            break;
        }
        case 'c':
            body[0] = (char)va_arg(ap, int);
            out_field(&o, "", body, 1, width, left, 0);
            break;
        case 's': {
            const char *str = va_arg(ap, const char *);
            if (!str) str = "(null)";
            size_t len = 0;
            while (str[len] && (precision < 0 || (int)len < precision)) len++;
            out_field(&o, "", str, len, width, left, 0);
            break;
        }
        case 'p': {
            uintptr_t u = (uintptr_t)va_arg(ap, void *);
            char tmp[32];
            size_t len = 0;
            do {
                tmp[len++] = "0123456789abcdef"[u % 16];
                u /= 16;
            } while (u);
            for (size_t i = 0; i < len; i++) body[i] = tmp[len - 1 - i];
            out_field(&o, "0x", body, len, width, left, 0);
            break;
        }
        case 'n':
            *va_arg(ap, int *) = (int)o.len;
            break;
        case '%':
            out_char(&o, '%');
            break;
        default:
            out_char(&o, '%');
            out_char(&o, conv);
            break;
        }
    }
    if (o.cap) o.buf[o.len < o.cap ? o.len : o.cap - 1] = 0;
    return o.len > INT_MAX ? INT_MAX : (int)o.len;
}

int vsprintf(char *s, const char *fmt, va_list ap) { return vsnprintf(s, (size_t)INT_MAX, fmt, ap); }

int snprintf(char *s, size_t n, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int r = vsnprintf(s, n, fmt, ap);
    va_end(ap);
    return r;
}

int sprintf(char *s, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int r = vsprintf(s, fmt, ap);
    va_end(ap);
    return r;
}

int vfprintf(FILE *f, const char *fmt, va_list ap) {
    (void)f;
    return vsnprintf(NULL, 0, fmt, ap);
}

int fprintf(FILE *f, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int r = vfprintf(f, fmt, ap);
    va_end(ap);
    return r;
}

int printf(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    int r = vfprintf(stdout, fmt, ap);
    va_end(ap);
    return r;
}

/* ---- files: none --------------------------------------------------------- */

FILE *fopen(const char *path, const char *mode) {
    (void)path;
    (void)mode;
    errno = EINVAL;
    return NULL;
}
int fclose(FILE *f) { (void)f; return 0; }
int feof(FILE *f) { (void)f; return 1; }
int ferror(FILE *f) { (void)f; return 0; }
int fflush(FILE *f) { (void)f; return 0; }
int fgetc(FILE *f) { (void)f; return EOF; }
int getc(FILE *f) { return fgetc(f); }
char *fgets(char *s, int n, FILE *f) { (void)s; (void)n; (void)f; return NULL; }
int fputc(int c, FILE *f) { (void)f; return (unsigned char)c; }
int putc(int c, FILE *f) { return fputc(c, f); }
int fputs(const char *s, FILE *f) { (void)s; (void)f; return 0; }
int puts(const char *s) { (void)s; return 0; }
size_t fread(void *p, size_t size, size_t n, FILE *f) { (void)p; (void)size; (void)n; (void)f; return 0; }
size_t fwrite(const void *p, size_t size, size_t n, FILE *f) { (void)p; (void)size; (void)f; return n; }
int fseek(FILE *f, long off, int whence) { (void)f; (void)off; (void)whence; return -1; }
long ftell(FILE *f) { (void)f; return -1; }

/* ---- time ---------------------------------------------------------------- */

void _ftime(struct _timeb *t) {
    t->time = 0;
    t->millitm = 0;
    t->timezone = 0;
    t->dstflag = 0;
}
