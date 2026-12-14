#ifndef PAIRES_H
#define PAIRES_H

#include "structure.h"

typedef struct EnsemblePaires{
    size_t cap;
    size_t len;
    Paire *tab;
} EnsemblePaires;

EnsemblePaires init_paires(Poly *G, size_t cardG);
EnsemblePaires choix_paires(EnsemblePaires *P);
void ajout_paires(EnsemblePaires *P, size_t nbAjouts, Poly *G, size_t cardG);
void liberer_paires(EnsemblePaires *P);


#endif
