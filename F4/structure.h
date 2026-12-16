#ifndef STRUCTURE_H
#define STRUCTURE_H

#include <stddef.h>
#include <stdint.h>

enum { MAX_VARS = 16 };

typedef struct {
    uint32_t exp[MAX_VARS]; /* seules les n premieres cases */
} Monomial;

typedef struct {
    uint32_t coeff; /*  Dans F_p (implémentation à venir)*/
    Monomial mono;
} Term;

typedef struct {
    size_t len;
    Term *terms; /* tableau dynamique possede */
} Poly;

typedef struct {
    size_t i, j, degPPCM; /* i < j */
    Monomial ppcm;
} Paire;

typedef struct matrix {
    size_t rows, cols;
    uint32_t **data;
} matrix;


#endif
