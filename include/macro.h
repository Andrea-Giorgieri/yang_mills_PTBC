#ifndef MACRO_H
#define MACRO_H

#include "../config.h"
#include "accel.h"

// to activate posix_memalign in stdlib.h (needs to be defined before stdlib is included)
#define _POSIX_C_SOURCE 200809L
#include <stdlib.h>

#define MIN_VALUE 1.0e-13
#define INT_ALIGN 16
#define DOUBLE_ALIGN 32
#define STD_STRING_LENGTH 150

// sites per block of the AoSoA storage of the gauge links (configure variable Link_block, default 32; 1 = AoS); see
// docs/link_layout.md. The default here is used only if config.h does not define LINK_BLOCK.
#ifndef LINK_BLOCK
#define LINK_BLOCK 32
#endif
#if LINK_BLOCK < 1 || LINK_BLOCK > 256 || (LINK_BLOCK & (LINK_BLOCK - 1)) != 0
#error "LINK_BLOCK (configure variable Link_block) must be a power of 2 from 1 to 256"
#endif

// the theta term multiplies the topological charge: it needs a defined charge and is implemented in 4 dimensions,
// so it is available only for SU(N), N >= 2, in 4D
#if defined(THETA_MODE) && !(STDIM == 4 && NCOLOR > 1)
#error "the theta term can be used only for 4D SU(N) with N >= 2 (configure N_c >= 2, ST_dim = 4)"
#endif

static const double PI = 3.141592653589793238462643383279502884197169399375105820974944;
static const double PI2 = 6.283185307179586476925286766559005768394338798750211641949889;
static const double HALF_PI = 1.570796326794896619231321691639751442098584699687552910487472;
static const double PI2_N = 6.283185307179586476925286766559005768394338798750211641949889 / (double)NCOLOR;

// maximum power of Polyakov loops
#define MAX_POLY_PWR (NCOLOR / 2 + 1)


// function to access matrix elements
#define m(X,Y) ((X) * NCOLOR + (Y))

// function to validate conditions
#define REQUIRE(cond, ...)                                    \
    do {                                                      \
        if (!(cond)) {                                        \
            fprintf(stderr,                                   \
                    "ERROR (%s:%d:%s): ",                     \
                    __FILE__, __LINE__, __func__);            \
            fprintf(stderr, __VA_ARGS__);                     \
            fprintf(stderr, "\n");                            \
            exit(EXIT_FAILURE);                               \
        }                                                     \
    } while (0)

// function for debugging checks
#ifdef DEBUG
#define ASSERT(cond, ...)                                     \
    do {                                                      \
        if (!(cond)) {                                        \
            fprintf(stderr,                                   \
                    "ASSERTION FAILED (%s:%d:%s): ",          \
                    __FILE__, __LINE__, __func__);            \
            fprintf(stderr, __VA_ARGS__);                     \
            fprintf(stderr, "\n");                            \
            abort();                                          \
        }                                                     \
    } while (0)
#else
#define ASSERT(cond, fmt, ...) ((void)0)
#endif

// function for debugging checks inside functions marked with ACC_ROUTINE_SEQ (callable on GPU):
// on GPU fprintf and abort are not available, so a failed check is only printed and execution continues
#if defined(DEBUG) && defined(OPENACC_MODE)
#define ASSERT_DEV(cond, ...)                                 \
    do {                                                      \
        if (!(cond)) {                                        \
            printf("ASSERTION FAILED (%s:%d): %s\n",          \
                   __FILE__, __LINE__, #cond);                \
        }                                                     \
    } while (0)
#else
#define ASSERT_DEV(cond, ...) ASSERT(cond, __VA_ARGS__)
#endif

// function for probing numeric variables (cast as double)
#define PROBE(x)                                              \
    fprintf(stderr, "[PROBE] %s:%d:%s: %s = %g\n",            \
            __FILE__, __LINE__, __func__, #x, (double)(x))

// function to print flags
#define HERE(msg)                                             \
    do {                                                      \
        fprintf(stderr, "[HERE] %s:%d:%s: %s\n",              \
                __FILE__, __LINE__, __func__, (msg));         \
    } while(0)

// function to check pointer alignment
#ifdef DEBUG
#include <stdint.h>
#define IS_ALIGNED(p, byte_align)                             \
do {                                                          \
    REQUIRE((uintptr_t)(p) % (size_t)(byte_align) == 0,       \
    "pointer is not aligned to %zu bytes",                    \
    (size_t)(byte_align));                                    \
} while (0)
#else
#define IS_ALIGNED(p, byte_align) ((void)0)
#endif

// way to print a macro: if
// #define val1 val2
// then QUOTEME(val1) give the string "val2"
#define _QUOTEME(x) #x
#define QUOTEME(x) _QUOTEME(x)

#ifdef __GNUC__
#define GCC_VERSION (__GNUC__ * 10000 + __GNUC_MINOR__ * 100 + __GNUC_PATCHLEVEL__)
#endif

#endif
