
#ifndef ORDRES_H
#define ORDRES_H

#include "structure.h"

int cmp_lex(const Monomial M1, Monomial M2);
int cmp_deglex(const Monomial M1, const Monomial M2);
int cmp_degrevlex(const Monomial M1, const Monomial M2);


typedef int (*CmpMonomial)(const Monomial, const Monomial);
typedef int (*CmpQsort)(const void *, const void *);

CmpQsort adapter_cmp(CmpMonomial cmp);

#endif