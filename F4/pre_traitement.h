#ifndef PRE_TRAITEMENT_H
#define PRE_TRAITEMENT_H

#include "structure.h"

// Ce type a pour but de stocker toutes les infos dont on aura besoin pour la construction de la matrice de Macaulay
typedef struct ContexteMacaulay {
    int cardG;
    Poly *G; // ensemble des polynômes de départ

    int nbPairesCritiques;
    Monomial *ppcmPairesCritiques;
    Paire *pairesCritiques;

    int nbLignesMacaulay;
    int capLignesMacaulay;
    Poly *lignesMacaulay;

    int nbMonomesMacaulay;
    int capMonomesMacaulay;
    Monomial *monomesMacaulay;
} ContexteMacaulay;


typedef struct Macaulay {

    Poly *lignes;
    Monomial *colonnes;
    matrix matrice;

} Macaulay;

void free_macaulay(Macaulay *M);

Macaulay matrice_macaulay(Poly *G, int cardG, int (*cmp)(const Monomial, const Monomial));

#endif