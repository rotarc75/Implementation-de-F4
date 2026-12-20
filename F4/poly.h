#ifndef POLY_H
#define POLY_H

#include "structure.h"

int mdeg(Monomial M);
int sont_egaux(Monomial M1, Monomial M2);
Monomial LM(Poly P);
Term LT(Poly P);
Monomial ppcm(Monomial M1, Monomial M2);
int divise(Monomial M1, Monomial M2);
Term divide(Monomial M, Term T);
Monomial divideMonomes(Monomial M1, Monomial M2);
Term produit_terms(Term T1, Term T2);
Monomial produit_monomes(Monomial M1, Monomial M2);
Poly produit_term_poly(Term T, Poly P);
Poly produit_monome_poly(Monomial M, Poly P);




#endif