#include <stdlib.h>
#include <stdio.h>

#include "paires.h"
#include "poly.h"


// On suppose que |G| > 1. Si |G| = 1 on a pas besoin de faire tout ça, G est déjà une bdg.

EnsemblePaires init_paires(Poly *G, size_t cardG){

    EnsemblePaires P = {
        .cap = cardG*(cardG-1)/2,
        .tab = malloc(cardG*(cardG-1) * sizeof(Paire) / 2)
    };

    if (P.tab == NULL && cardG > 1){
        fprintf(stderr, "Erreur d'allocation.");
        exit(EXIT_FAILURE);
    }

    size_t k = 0;
    for (size_t i = 0; i < cardG; i++){
        for (size_t j = i+1; j < cardG; j++){
            Monomial lcm = ppcm(G[i].terms[0].mono,G[j].terms[0].mono);

            // critère du produit de Buchberger
            // if (mdeg(lcm) == mdeg(G[i].terms[0].mono) + mdeg(G[j].terms[0].mono)){
            //     continue;
            // }

            P.tab[k] = (Paire){.i = i, .j = j, .degPPCM = mdeg(lcm), .ppcm = lcm};
            k++;

        }
    }
    P.len = k;

    return P;
}


EnsemblePaires choix_paires(EnsemblePaires *P){

    size_t nbPairesCritiques = 0;
    size_t min_mdeg = P->tab[0].degPPCM;

    // On calcul le mdeg minimum et le nombre de paires critiques parmi celles restantes !
    for (size_t k = 0; k < P->len; k++){

        if (P->tab[k].degPPCM < min_mdeg){
            min_mdeg = P->tab[k].degPPCM;
            nbPairesCritiques = 1;
        } else if (P->tab[k].degPPCM == min_mdeg){
            nbPairesCritiques++;
        }

    }

    EnsemblePaires PairesCritiques = {
        .len = nbPairesCritiques,
        .cap = nbPairesCritiques,
        .tab = malloc( (nbPairesCritiques) * sizeof(Paire)),
    };

    if (PairesCritiques.tab == NULL) {
        fprintf(stderr,"Erreur d'allocation : choix des paires critiques.");
        exit(EXIT_FAILURE);
    }

    size_t indice_pc = 0;
    size_t indice_pnc = 0;
    // On garde toutes les paires et le ppcm associé dont le mdeg est minimal
    for (size_t k = 0; k < P->len; k++){

        if (P->tab[k].degPPCM == min_mdeg){
            PairesCritiques.tab[indice_pc] = P->tab[k];
            indice_pc++;
        } else {
            P->tab[indice_pnc] = P->tab[k];
            indice_pnc++;
        }

    }

    P->len -= indice_pc;

    return PairesCritiques;
}


void ajout_paires(EnsemblePaires *P, size_t nbAjouts, Poly *G, size_t cardG){

    size_t indice_paire = P->len;
    size_t m = cardG - nbAjouts;
    size_t nbNouvellesPaires = m*nbAjouts+nbAjouts*(nbAjouts-1)/2;

    if (P->cap < P->len + nbNouvellesPaires){
        P->cap = P->cap + nbNouvellesPaires;
        if (!(P->tab = realloc(P->tab, P->cap * sizeof(Paire))) && P->cap != 0){
            fprintf(stderr,"Erreur d'allocation : ajouts_paires");
            exit(EXIT_FAILURE);
        }
    }

    // Pour chaque nouveau polynôme g_l ...
    for (size_t l = m; l < cardG; l++){

        // ... on ajoute les paires (g_k,g_l) k < l
        for (size_t k = 0; k < l; k++){

            Monomial M = ppcm(G[k].terms[0].mono,G[l].terms[0].mono);
            if (mdeg(M) == mdeg(G[k].terms[0].mono) + mdeg(G[l].terms[0].mono)){
                continue;
            }
            P->tab[indice_paire] = (Paire){ .i = k, .j = l, .degPPCM = mdeg(M),
                .ppcm = M};

            indice_paire++;

        }

    }

    P->len = indice_paire;
}

void liberer_paires(EnsemblePaires *P){
    free(P->tab);
}
