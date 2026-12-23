#include <assert.h>
#include <stdio.h>
#include <stdlib.h>

#include "hachage.h"

#define facteurCharge 0.6

size_t h(Monomial M);
hachage agrandir(hachage *H);

hachage init_hachage(size_t cap){
    assert( cap > 0);
    hachage H;
    H.len = 0;
    H.cap = cap;
    if ( ! (H.tab = calloc(H.cap, sizeof(caseH))) ){
        fprintf(stderr,"Erreur d'allocation : init_hachage\n");
        exit(EXIT_FAILURE);
    }

    return H;
}

hachage agrandir(hachage *H){
    hachage H1;
    H1.len = 0;
    H1.cap = 2*H->cap;
    if (!(H1.tab = calloc(H1.cap, sizeof(caseH)))){
        fprintf(stderr, "Erreur d'allocation : agrandir.");
        exit(EXIT_FAILURE);
    }

    for (size_t k = 0; k < H->cap; k++){
        if (H->tab[k].est_occupee) ajout(&H1,H->tab[k].valeur);
    }

    free(H->tab);

    return H1;
}

void ajout(hachage *H, Monomial valeur){

    if (recherche(*H,valeur)) return;

    if ( (double) ((H->len + 1)) / H->cap >= facteurCharge) *H = agrandir(H);

    size_t cle = h(valeur);
    size_t k = 0;

    while (H->tab[(cle + k) % H->cap].est_occupee) k++;

    H->tab[(cle + k) % H->cap] = (caseH){.est_occupee = 1, .valeur = valeur };
    H->len++;

}

int recherche(const hachage H, Monomial valeur){

    size_t cle = h(valeur);
    size_t k = 0;

    while (H.tab[(cle + k) % H.cap].est_occupee){
        if (sont_egaux(H.tab[(cle+k) % H.cap].valeur,valeur)) return 1;
        k++;
    }
    return 0;
}
