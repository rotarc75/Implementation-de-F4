#ifndef F4_H
#define F4_H

#include "structure.h"

/*
@brief : Renvoie une base de Gröebner d'un idéal G.
@param[in] G :
*/
void F4(Poly **G, size_t *cardG, size_t p, int (*cmp)(const Monomial,const Monomial));

#endif