#include "poly.c"
#include <stdio.h>


// Ce type a pour but de stocker toutes les infos dont on aura besoin pour la construction de la matrice de Macaulay
typedef struct ContexteMacaulay {
    int cardG;
    Poly *G; // ensemble des polynômes de départ

    int nbPairesCritiques; // nombre de paires dont le mdeg(LM) est minimal
    Monomial *ppcmPairesCritiques; //
    Paire *pairesCritiques; // l'ensemble des paires choisies pour la suite

    int nbLignesMacaulay;
    int capLignesMacaulay;
    Poly *lignesMacaulay; // moities des S-polynômes (cardinal 2*nbPairesCritiques)

    int nbMonomesMacaulay;
    int capMonomesMacaulay;
    Monomial *monomesMacaulay; // l'ensemble des monômes apparaissant dans les termes des S-polynômes de toutes les paires
} ContexteMacaulay;


ContexteMacaulay contexte = {
    .cardG = 0,
    .G = NULL,

    .nbPairesCritiques = 0,
    .ppcmPairesCritiques = NULL,
    .pairesCritiques = NULL,

    .nbLignesMacaulay = 0,
    .capLignesMacaulay = 0,
    .lignesMacaulay = NULL,

    .nbMonomesMacaulay = 0,
    .capLignesMacaulay = 0,
    .monomesMacaulay = NULL
};



// Hypothèse : |G| >= 2. Si C'est 1 renvoyer directement G !


// On prend les paires telles que mdeg(LM) est minimal et on les stockes dans contexte.Paires
void choix_paires(){

    int min_mdeg = mdeg(ppcm(LM(contexte.G[0]),LM(contexte.G[1])));
    int mdeg_actuel;
    int nbPairesCritiques = 0;

    // On calcul le mdeg minimum et le nombre de paires critiques
    for (int i = 0; i < contexte.cardG; i++){
        for (int j = i+1; j < contexte.cardG; j++){

            mdeg_actuel = mdeg(ppcm(LM(contexte.G[i]),LM(contexte.G[j])));
            if (mdeg_actuel < min_mdeg){
                min_mdeg =  mdeg_actuel;
                nbPairesCritiques = 1;
            } else if (mdeg_actuel == min_mdeg){
                nbPairesCritiques++;
            }

        }
    }

    contexte.nbPairesCritiques = nbPairesCritiques;
    contexte.pairesCritiques = malloc( (nbPairesCritiques) * sizeof(Paire));
    contexte.ppcmPairesCritiques = malloc( (nbPairesCritiques) * sizeof(Monomial));

    if (contexte.pairesCritiques == NULL || contexte.ppcmPairesCritiques == NULL) {
        fprintf(stderr,"Erreur d'allocation : choix des paires critiques.");
        exit(EXIT_FAILURE);
    }

    int k = 0;
    // On garde toutes les paires et le ppcm associé dont le mdeg est minimal
    for (int i = 0; i < contexte.cardG; i++){
        for (int j = i+1; j < contexte.cardG; j++){

            mdeg_actuel = mdeg(ppcm(LM(contexte.G[i]),LM(contexte.G[j])));
            if (mdeg_actuel == min_mdeg){

                contexte.pairesCritiques[k] = (Paire){.i = i, .j = j};
                contexte.ppcmPairesCritiques[k] = ppcm(LM(contexte.G[i]),LM(contexte.G[j]));
                k++;
            }
        }

    }

}


// Calculer les deux parties du S-polynôme de chaque paire critique
void nouveaux_poly(){

    choix_paires();


    Poly S1,S2;
    int nb_paires = contexte.nbPairesCritiques;
    contexte.lignesMacaulay = malloc( 2* nb_paires * sizeof(Poly) );

    if (contexte.lignesMacaulay == NULL) {
        fprintf(stderr,"Erreur d'allocation.");
        exit(EXIT_FAILURE);
    }

    // On parcourt les paires critiques et on calcul les deux parties du S-polynôme de chaque paire
    for (int k = 0; k < nb_paires; k++){

        // Calcul des deux termes du S-polynômes de la paire (g_i, g_j)
        int i = contexte.pairesCritiques[k].i;
        int j = contexte.pairesCritiques[k].j;

        Term T1 = divide(contexte.ppcmPairesCritiques[k], LT(contexte.G[i]));
        S1 = produit_term_poly(T1, contexte.G[i]);

        Term T2 = divide(contexte.ppcmPairesCritiques[k], LT(contexte.G[j]));
        S2 = produit_term_poly(T2, contexte.G[j]);

        contexte.lignesMacaulay[2*k] = S1;
        contexte.lignesMacaulay[2*k+1] = S2;

    }

}


/* Etape pour calculer la matrice de Macaulay :

    - Determiner tous les monômes des S-polynômes de paires critiques
    - Les trier dans l'ordre décroissant. (vraiment obligé ? Qu'est ce que ça change ?)
    - Pour chacun d'entre eux :
        Regarder s'il est dans la liste des ppcm des paires critiques !
        Si c'est le cas on ne fait rien.
        Sinon On regarde dans G s'il y a un LM qui le divise. Dans ce cas on ajoute une nouvelle ligne à notre matrice : M/LM(g_i) * g_i
    - On rempli la matrice

*/

// Determiner tous les monômes qui apparaissent dans les S-polynômes de toutes les paires
void monomes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    int borne = 0;
    int indice_monome = 0;
    int nb_poly = 2 * contexte.nbPairesCritiques;

    //Calcul d'une borne pour le nombre de monomes
    for (int k = 0; k < contexte.nbLignesMacaulay; k++){
        borne += contexte.lignesMacaulay[k].len;
    }

    contexte.capMonomesMacaulay = borne;

    contexte.monomesMacaulay = malloc(borne * sizeof(Monomial));
    if (contexte.monomesMacaulay == NULL) {
        fprintf(stderr,"Erreur d'allocation : monomes_macaulay.");
        exit(EXIT_FAILURE);
    }

    // On parcourt toutes les moities de S-polynômes
    for (int k = 0; k < nb_poly; k++){

        Poly P = contexte.lignesMacaulay[k];

        for (int l = 0; l < P.len; l++){

            // On l'ajoute à monome_macaulay s'il n'est pas dans la liste des monômes déjà présents.
            int est_dedans = 0;
            for (int p = 0; p < indice_monome; p++){
                if (cmp(P.terms[l].mono, contexte.monomesMacaulay[p]) == 0 ){
                    est_dedans = 1;
                    break;
                }
            }

            if (!est_dedans){
                contexte.monomesMacaulay[indice_monome] = P.terms[l].mono;
                indice_monome++;
            }

        }
    }

    contexte.nbMonomesMacaulay = indice_monome;
}




// Construire la matrice de Macaulay
void *lignes_colonnes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    monomes_macaulay(cmp);

    // TODO : trier les monomes dans l'ordre décroissant ?

    int flag = 0;
    int indice_nouveau = contexte.nbMonomesMacaulay;

    for (int k = 0; k < contexte.nbMonomesMacaulay; k++){

        // Est ce qu'il est dans les ppcm des paires critiques ?
        for (int l = 0; l < contexte.nbPairesCritiques; l++){

            if ( cmp(contexte.monomesMacaulay[k], contexte.ppcmPairesCritiques[l]) == 0 )
                flag == 1;

        }

        if (flag ==  1) continue; // On passe au monome suivant

        // On regarde si un LM de G divise le monome courant. Si c'est le cas on ajoute une nouvelle ligne.
        for (int l = 0; l < contexte.cardG; l++){

            if (cmp(contexte.monomesMacaulay[k],LM(contexte.G[l])) == 0) {

                contexte.lignesMacaulay[indice_nouveau] = contexte.G[l] ;
                indice_nouveau++;

                // TODO : Regarder s'il faut ajouter les monomes de G[l] s'ils ne sont pas déjà dans la liste


            }
        }


    }
}


// Remplissage de la matrice, grâce aux lignes et colonnes calculées.
matrix *matrice_macaulay(int (*cmp)(const Monomial, const Monomial));


