#ifndef GAUSS_H
#define GAUSS_H

#include "structure.h"


// Cette fonction ne modifie pas le nombre de lignes de la matrice. C'est un pivot en place
// ATTENTION : NE DOIS PAS MODIFIER L'ORDRE DES COLONNES
// p représente le premier de F_p
// Renvoie la rang de la matrice
size_t gauss(matrix *M, uint32_t p);

#endif