#include "poly.c"
#include <stdio.h>

/* A IMPLEMENTER :


    Contexte : I = <g_1,...,g_m> un idéal de k[x_1,...,x_n]
        On pose G = {g_1,...,g_m}

    Etape de l'algorithme.


    1) Pré-traitement des polynômes :
        - Choix des paires à traiter
        - Calcul des demi S-polynômes
        - Calcul de la matrice de Macaulay

    2) Pivot de Gauss (réduction de la matrice de Macaulay)

    3) Determiner les polynômes à ajouter à G.

    Répéter tant qu'on ajouter des polynômes à G.

*/


// Pré-traitement des polynômes :


// Ce type a pour but de stocker toutes les infos dont on aura besoin pour la construction de la matrice de Macaulay
typedef struct ContexteMacaulay {
    int cardG;
    Poly *G; // ensemble des polynômes de départ
    int nbPairesCritiques; // nombre de paires dont le mdeg(LM) est minimal
    Monomial *ppcmPairesCritiques; // dans l'ordre (0,1), (0,2), ..., (0,m-1), (1,2), ..., (m-2,m-1) de longueur cardG*(cardG-1)/2
    Paire *pairesCritiques; // l'ensemble des paires choisies pour la suite
    Poly *lignesMacaulay; // de cardinal 2*nb_paires_min
    int nbMonomesMacaulay;
    Monomial *monomesMacaulay; // l'ensemble des monômes apparaissant dans les termes des S-polynômes de toutes les paires
} ContexteMacaulay;

ContexteMacaulay contexte = {
    .cardG = 0,
    .G = NULL,
    .nbPairesCritiques = 0,
    .ppcmPairesCritiques = NULL,
    .pairesCritiques = NULL,
    .lignesMacaulay = NULL,
    .monomesMacaulay = NULL
};

void calcul_des_ppcm();
void choix_paires();
void nouveaux_poly(int (*cmp)(const Monomial, const Monomial));
void *lignes_colonnes_macaulay(int (*cmp)(const Monomial, const Monomial));
matrix *matrice_macaulay(int (*cmp)(const Monomial, const Monomial));



// TODO : Ecrire une fonction qui initialise contexteMacaulay correctement ou alors bien gérer ça pendant l'exécution !


// Calculer les ppcm des LM de chaque paire
// void calcul_des_ppcm(){

//     int k = 0;
//     int m = contexte.cardG;
//     contexte.ppcmLMpaires = malloc( (m*(m-1)/2) * sizeof(Monomial));

//     if (contexte.ppcmLMpaires == NULL) {
//         fprint(stderr,"Erreur d'allocation : liste des PPCM.");
//         exit(EXIT_FAILURE);
//     }

//     for (int i = 0; i < contexte.cardG ; i++){
//         for (int j = i+1; j < contexte.cardG ; j++){

//             contexte.ppcmLMpaires[k] = ppcm(LM(contexte.G[i]), LM(contexte.G[j]));
//             k++;

//         }
//     }
// }



/*
Est ce qu'il ne serait pas plus efficace de ne pas stocker tous les ppcm
et de simplement stocker les PPCM paires critiques ?

Puisque mnt LM est en temps constant probablement que si !
proposition : On regarde les mdeg de la même manière mais au lieu de parcourir
les ppcm pre-calculés on les calcul. On fera donc le nombre de paires critiques
appels supplémentaires mais en mémoire on gagne m*(m-1) / 2 - nbPAiresCritiques.
Au final il est bien plus interessant de ne pas stocker les ppcm surtout si la
base G est grosse. Et il n'y a plus besoin d'appeler calcul_des_ppcm !
Autre avantage : on a plus à s'embeter avec le théorème de Reczulski qui,
malheureusement est faux...
*/


// On prend les paires telles que mdeg(LM) est minimal et on les stockes dans contexte.Paires
void choix_paires(){

    calcul_des_ppcm();

    int L = contexte.cardG * (contexte.cardG - 1) / 2; // nombre de paires distinctes (i,j) avec i < j

    int min_mdeg = 10000; // mettre le premier mdeg
    int mdeg_actuel;
    int nbPairesCritiques = 0;

    // On calcul le mdeg minimum et le nombre de paires critiques
    for (int i = 0; i < contexte.cardG; i++){
        for (int j = i+1; j < contexte.cardG; j++){

            mdeg_actuel = mdeg(ppcm(LM(contexte.G[i]),LM(contexte.G[i])));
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
        fprint(stderr,"Erreur d'allocation : liste des paires Critiques.");
        exit(EXIT_FAILURE);
    }

    int k = 0;
    // On garde toutes les paires et le ppcm associé dont le mdeg est minimal
    for (int i = 0; i < contexte.cardG; i++){
        for (int j = i+1; j < contexte.cardG; j++){

            mdeg_actuel = mdeg(ppcm(LM(contexte.G[i]),LM(contexte.G[i])));
            if (mdeg_actuel == min_mdeg){

                contexte.pairesCritiques[k] = (Paire){.i = i, .j = j};
                contexte.ppcmPairesCritiques[k] = ppcm(LM(contexte.G[i]),LM(contexte.G[i]));
                k++;
            }
        }

    }


}



// Calculer les deux parties du S-polynôme de chaque paire critique
void nouveaux_poly(int (*cmp)(const Monomial, const Monomial)){

    choix_paires(cmp);

    int nb_paires = contexte.nbPairesCritiques;
    int m = contexte.cardG;
    Poly S1,S2;
    Monomial ppcmLM;

    // On parcourt les paires critiques et on calcul les deux parties du S-polynôme de chaque paire
    for (int k = 0; k < nb_paires; k++){

        // Calcul des deux termes du S-polynômes de la paire (g_i, g_j)
        int i = contexte.pairesCritiques[k].i;
        int j = contexte.pairesCritiques[k].j;
        ppcmLM = contexte.ppcmLMpaires[j + i*m - (i*(i+1))/2]; // Théorème de Reczulski

        Term T1 = divide(ppcmLM, LT(contexte.G[i]));
        S1 = produit_term_poly(T1, contexte.G[i]);

        Term T2 = divide(ppcmLM, LT(contexte.G[j]));
        S2 = produit_term_poly(T2, contexte.G[j]);

        contexte.lignesMacaulay[2*k] = S1;
        contexte.lignesMacaulay[2*k+1] = S2;

    }

}


// Determiner tous les monômes qui apparaissent dans les S-polynômes de toutes les paires
void monomes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    int nb_poly = 2 * contexte.nbPairesCritiques;
    int indice_monome = 0;
    // On parcourt toutes les moities de S-polynômes
    for (int k = 0; k < nb_poly; k++){

        // On parcourt les termes du polynôme actuel et on ajoute les monômes s'il n'est pas dedans à contexte.monomesMacaulay
        for (int i = 0; i < contexte.lignesMacaulay[k].len; i++){

            int est_dedans = 0;
            for (int j = 0; j < i; j++){
                if (cmp(contexte.lignesMacaulay[k].terms[i].mono, contexte.monomesMacaulay[j]) == 0){
                    est_dedans = 1;
                    break;
                }
            }

            if (!est_dedans){
                contexte.monomesMacaulay[indice_monome] = contexte.lignesMacaulay[k].terms[i].mono;
                indice_monome++;
            }

        }

    }

    contexte.nbMonomesMacaulay = indice_monome + 1;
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

// Construire la matrice de Macaulay
void *lignes_colonnes_macaulay(int (*cmp)(const Monomial, const Monomial)){

    monomes_macaulay(cmp);

    // TODO : trier les monomes dans l'ordre décroissant ?

    int m = contexte.cardG;
    int indice_nouveau = contexte.nbMonomesMacaulay;
    int flag = 0;
    Monomial ppcmLM;


    for (int k = 0; k < contexte.nbMonomesMacaulay; k++){

        // Est ce qu'il est divisible par un ppcm des LM ?
        for (int l = 0; l < contexte.nbPairesCritiques; l++){

            int i = contexte.pairesCritiques[l].i;
            int j = contexte.pairesCritiques[l].j;
            ppcmLM = contexte.ppcmLMpaires[j + i*m - (i*(i+1))/2]; // Théorème de Reczulski

            if ( cmp(ppcmLM, contexte.monomesMacaulay[k]) == 0 ) {
                flag = 1;
                break; // il est dans la liste des ppcm des LM donc on ne fait rien
            }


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


