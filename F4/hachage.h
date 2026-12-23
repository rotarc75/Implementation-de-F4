#ifndef HACHAGE_H
#define HACHAGE_H


#include "structure.h"

typedef struct caseH {
    uint8_t est_occupee;
    Monomial valeur;
} caseH;

typedef struct hachage{
    caseH *tab;
    size_t len;
    size_t cap;
} hachage;

hachage init_hachage(size_t len);
void ajout(hachage *H, Monomial valeur);
int recherche(const hachage H, Monomial valeur);


#endif