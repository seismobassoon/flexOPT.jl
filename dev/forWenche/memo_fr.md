# Mémo pour Wenche : tomographie Vp et Vs avec des noyaux de temps de trajet à fréquence finie

**Nobuaki Fuji, avec Claude (assistant IA d'Anthropic)**

Version : 22 décembre 2026. Version en chinois traditionnel : [memo_zh-TW.md](memo_zh-TW.md) (même contenu).

Nous n'avons encore rien calculé avec tes données. Merci de lire ce mémo et de répondre aux questions de la section 3. Nous calculerons ensuite les SGT (tenseurs de Green en déformation) et les noyaux selon tes choix.

## 1. Qui fait quoi

1. **Toi** : tu mesures les décalages de temps par corrélation croisée, tu prépares la fenêtre temporelle de chaque « séisme – station – composante – phase », et tu choisis la bande de fréquence, les voxels et le modèle 1D.
2. **Nous (flexOPT)** : nous calculons les SGT dans ta bande de fréquence, puis, à la volée, le noyau « banana-doughnut » de chaque donnée, c'est-à-dire une ligne de la matrice $A$.
3. Les noyaux sur la grille fine sont trop volumineux et ne sont pas conservés. Nous stockons seulement **$A$ intégrée sur les voxels**, dans un fichier HDF5 par séisme, avec les données $d$.
4. **Toi** : tu ajoutes l'amortissement et le lissage, et tu fais l'inversion. Cette étape est rapide, tu peux la refaire autant que tu veux.

![Répartition du travail](figures/fig1_workflow_fr.png)

*Figure 1 : répartition du travail. Cadres en tirets : toi ; cadres pleins : nous.*

$$d_i=\sum_j A_{ij}\,m_j,\qquad A_{ij}=\int_{V_j}K_i(\mathbf r)\,dV$$

- $i$ : couple séisme–station, composante, phase, type d'observation (temps de trajet, éventuellement amplitude)
- $j$ : voxel × paramètre ($\delta\ln V_p$ ou $\delta\ln V_s$)
- $d_i = T_{obs}-T_{ref}$, **positif si l'observation arrive après la forme d'onde de référence**. Une vitesse plus rapide donne donc en général un décalage négatif.

Avec $A$ et $d$, on obtient la matrice normale complète, avec tous ses **termes non diagonaux** (ils décrivent les compromis entre voxels et entre Vp et Vs ; ils sont importants, il ne faut pas garder seulement la diagonale) :

$$G=A^TC_d^{-1}A,\qquad g=A^TC_d^{-1}d$$

Tu choisis librement $C_d$, $C_m$, la matrice de lissage $L$ et le coefficient $\lambda$ ($m$ est la perturbation par rapport au modèle de référence) :

$$\hat m=\left(G+C_m^{-1}+\lambda^2L^TL\right)^{-1}g$$

## 2. De la dérivée de Fréchet de la forme d'onde au banana-doughnut du temps de trajet

On connaît souvent l'un ou l'autre, sans voir le lien. Le noyau de temps de trajet est simplement **l'intégrale pondérée en temps du noyau de forme d'onde**.

![Du noyau de forme d'onde au noyau de temps de trajet](figures/fig2_waveform_to_traveltime_fr.png)

*Figure 2 : exemple réel calculé avec flexOPT dans PREM (onde S, composante T, source à 600 km, distance 60°, périodes ≥ 50 s, $\delta\ln V_s$). (a) Forme d'onde de référence et poids $J(t)$. (b) Noyau de forme d'onde à trois instants (coupe le long du grand cercle). (c) Noyau de temps de trajet, après intégration pondérée en temps. (d) Section transversale de ce noyau à mi-trajet. (e) et (f) Noyau de forme d'onde aux deux points marqués en (d), le cercle (sur le rai) et le carré (hors du rai), comparé au poids $J$ ; chaque courbe est divisée par son maximum dans la fenêtre. Bleu : l'onde arrive en avance si la vitesse augmente. Zone grise : la fenêtre ; tirets : le rai.*

1. **Noyau de forme d'onde** $K_u(\mathbf r,t)$ : le changement de la forme d'onde à l'instant $t$ pour une petite anomalie de vitesse au point $\mathbf r$. À chaque point $\mathbf r$ correspond donc un signal dans le temps.

   $$\delta u(t)=\int K_u(\mathbf r,t)\,\delta\ln V_s(\mathbf r)\,dV$$

2. **Le décalage par corrélation croisée** est, pour une petite perturbation, une pondération linéaire de $\delta u$ ($W$ est ta fenêtre, $\dot u$ la dérivée temporelle de la référence) :

   $$\delta T=\int J(t)\,\delta u(t)\,dt,\qquad J(t)=-\frac{W(t)\,\dot u(t)}{\int W\,\dot u^2\,dt}$$

   Vérification : si toute l'onde arrive en retard de $\tau$, alors $\delta u\approx-\tau\,\dot u$, et on retrouve $\delta T=\tau$.

3. En combinant les deux, il ne reste qu'un nombre par point $\mathbf r$. C'est le banana-doughnut :

   $$K_T(\mathbf r)=\int J(t)\,K_u(\mathbf r,t)\,dt$$

**Pourquoi un trou au milieu ?** L'onde diffractée par un point du rai arrive en même temps que l'onde S directe, avec une forme proche de $\ddot u$, orthogonale à $\dot u$. Les contributions positives et négatives se compensent et l'intégrale est faible : c'est surtout l'amplitude qui change, peu le temps. Un peu à l'écart du rai, l'onde diffractée arrive un peu plus tard et recouvre en partie $\dot u$ : l'intégrale devient grande. Dans cet exemple, la valeur sur le rai est environ un cinquième de celle du carré ; elle n'est pas exactement nulle, car les périodes sont longues et la fenêtre est finie.

La tache bleue en bas de (d), près de la CMB, n'est pas une erreur : ScS arrive vers 1080 s et entre en partie dans cette fenêtre. **Le noyau est sensible à toutes les ondes présentes dans la fenêtre.**

**En pratique :**

- Ton filtre et ta fenêtre entrent dans $u$, $W$ et $J$ : ils **changent directement la forme du noyau**. C'est pourquoi la section 3 pose des questions aussi précises.
- Le noyau d'amplitude utilise **le même** $K_u$, avec le poids $J_A=W\,u/\int W\,u^2\,dt$. Ajouter l'amplitude ne coûte donc presque aucun calcul de SGT.

## 3. Ce que tu dois décider

| | Question | Notre conseil |
|---|---|---|
| **a. Mesure** | Type de filtre, fréquences de coupure basse et haute, nombre de pôles (ordre), causal ou à phase nulle (aller-retour) ? En aller-retour, le nombre de pôles est-il celui d'un passage ou le total ? Apodisation de la fenêtre ? | Le noyau doit utiliser exactement le même filtre que les données |
| **b. Forme d'onde de référence** | Corrélation avec un synthétique (quel code, quel modèle, avec ou sans Q, quelle fonction source), ou avec d'autres stations (corrélation multi-stations, par exemple) ? | Si c'est une différence entre stations, le noyau doit aussi être une différence : dis-le-nous absolument |
| **c. Corrections déjà faites** | Ellipticité, croûte, topographie, relocalisation ? | En donner la liste, pour ne pas corriger deux fois |
| **d. Bande et opérateur** | Période minimale ? OPT3 ou OPT5 ? | Voir section 4 |
| **e. Phases et composantes** | Quelles phases (P, PcP, Pdiff, S, ScS, Sdiff…), sur Z, R ou T ? | |
| **f. Voxels** | De la CMB jusqu'à quelle profondeur ? Pas en latitude et longitude ? Épaisseur des couches ? | Voir section 5 |
| **g. Amplitude** | Temps de trajet seuls, ou aussi l'amplitude $\delta\ln A$ ? | Commencer par les temps seuls. L'amplitude dépend de Q, de la force de la source et du gain des stations ; on peut la stocker à part plus tard |
| **h. $C_d$** | Écart-type $\sigma_i$ de chaque donnée ? | Une matrice diagonale est un bon point de départ, voir section 6. Modifiable ensuite |
| **i. Termes de séisme et de station** | Inverser aussi le temps origine, l'hypocentre et les corrections de station ? | Oui, sauf si tu utilises des temps différentiels (ScS−S, par exemple). On peut aussi les ajouter plus tard |
| **j. $C_m$ et lissage** | Des contraintes à ajouter ? | Peut attendre ; on peut aussi les stocker dans le même fichier |
| **k. Modèle 1D** | PREM, ak135, iasp91, ou ton propre modèle ? | Le même que celui de $T_{ref}$, voir section 7 |
| **l. Quantité de données** | Environ combien de séismes, de profondeurs de source différentes, et de mesures au total ? | Cela fixe la taille de $A$ (section 5) et le temps de calcul |

### Le tableau des données

Il nous faut un fichier CSV avec une ligne par mesure, au format de [pairs_template.csv](pairs_template.csv) (les valeurs y sont fictives) :

- **séisme** : identifiant, temps origine, latitude, longitude, profondeur, six composantes du tenseur des moments (convention r, t, p du GCMT, en N·m)
- **station** : réseau, nom, latitude, longitude, altitude
- **mesure** : composante, phase, début et fin de la fenêtre (**en secondes après le temps origine**), décalage de temps, $\sigma$, coefficient de corrélation, et nom du groupe (par phase, par exemple, pour changer ensuite le poids d'un groupe entier)
- si tu utilises l'amplitude : $\delta\ln A$ et son $\sigma$

## 4. La bande de fréquence, et OPT3 ou OPT5

Le volume des SGT croît à peu près comme le **cube** de la fréquence maximale (nombre de fréquences × de rayons × d'angles). Passer d'une période minimale de 20 s à 10 s multiplie donc le stockage par 8 environ. Choisis la période minimale dont tu as vraiment besoin.

Dans un modèle 1D, toutes les stations en surface partagent un seul SGT côté récepteur, et il faut un SGT côté source par profondeur de source différente. Le coût dépend donc surtout du **nombre de profondeurs de source différentes**, pas du nombre de stations.

Nos tests existants (PREM élastique, périodes ≥ 20 s, source à 500 km, erreur relative par rapport à une solution de référence) :

| Opérateur | Pas radial | Erreur P-SV | Erreur SH | Temps CPU (1 cœur) |
|---|---|---|---|---|
| OPT3 | 5 km | 7,2 % | 0,13 % | 264 s |
| OPT5 | 10 km | 0,58 % | 0,027 % | 180 s |
| OPT5 | 5 km | 0,047 % | 0,0006 % | 356 s |

- **Ondes S sur la composante T seulement** : OPT3 suffit, et nos noyaux de temps de trajet ont été testés avec OPT3 jusqu'ici.
- **Pour Vp (ondes P, composantes Z ou R)** : nous conseillons OPT5, moins coûteux à précision égale.
- Ce sont des erreurs sur les sismogrammes synthétiques, pas sur les noyaux. Nous validerons les noyaux OPT5 avant le calcul réel.

## 5. Les voxels

Le nombre d'inconnues est $N=2\times$ le nombre de voxels (Vp et Vs). $A$ est en simple précision ; $G=A^TC_d^{-1}A$ est en double précision, en ne gardant que la moitié symétrique :

| Domaine | Pas horizontal | Épaisseur | $N$ | $A$, 100 000 données | $A$, 1 million de données | $G$ |
|---|---|---|---|---|---|---|
| 500 km au-dessus de la CMB | 5° × 5° | 50 km | 51 840 | 21 Go | 207 Go | 11 Go |
| 500 km au-dessus de la CMB | 2° × 2° | 50 km | 324 000 | 130 Go | 1,3 To | 420 Go |
| Manteau entier | 10° × 10° | 100 km | 37 584 | 15 Go | 150 Go | 6 Go |
| Manteau entier | 5° × 5° | 100 km | 150 336 | 60 Go | 601 Go | 90 Go |

Quand il y a moins de données que $N$, $A$ est plus petite que $G$. Nous conseillons une grille à surface égale, car une grille régulière en latitude et longitude donne des voxels trop petits près des pôles. À la CMB, 5° représentent environ 300 km.

![Voxels et rais](figures/fig3_voxels_fr.png)

*Figure 3 : rais S (trait noir plein) et ScS (tirets orange) dans PREM, source à 600 km, distance 65°. La grille est schématique.*

**Important : si tu n'inverses que la région proche de la CMB, les anomalies du manteau au-dessus affectent aussi les temps de trajet, et elles seront projetées à tort dans tes voxels.** Trois solutions :

1. mettre des voxels dans tout le manteau, grossiers en haut et fins en bas (notre conseil) ;
2. corriger d'abord les temps de trajet pour le manteau supérieur aux voxels, avec un modèle 3D existant ;
3. utiliser des temps différentiels (ScS−S, PcP−P), ce qui réduit l'effet sans le supprimer.

## 6. En gardant $A$, ce qu'on peut changer ou non

**Libre après le calcul** :

- les poids des données $C_d$, le retrait de mauvaises données, le poids de chaque phase
- les termes de séisme et de station (quelques colonnes à ajouter à côté de $A$)
- $C_m$, le lissage, l'amortissement

**Impossible à changer après le calcul** (il faudrait recalculer les noyaux) :

- la grille de voxels (on peut regrouper des voxels ensuite, pas les diviser)
- le filtre, les fenêtres, le modèle 1D

Tu peux inverser directement avec $A$, par LSQR par exemple, sans former $G$. Si $N$ n'est pas trop grand, tu peux aussi former $G$ complète et calculer la matrice de résolution. Le résidu de chaque donnée est simplement $d-A\hat m$.

Pour $C_d$, la matrice diagonale $C_d=\mathrm{diag}(\sigma_i^2)$ est un bon point de départ. On peut estimer $\sigma_i$ à partir du rapport signal sur bruit, du coefficient de corrélation ou de la cohérence entre stations voisines. Les erreurs des données d'un même séisme sont en réalité corrélées (temps origine, position) : les termes du point i de la section 3 servent à traiter cela.

**S'il y a trop de données pour stocker $A$** : nous accumulerons à la volée $G$ complète et $g=A^TC_d^{-1}d$ (par groupe de phases), sans garder $A$. Tous les termes non diagonaux restent présents, mais $C_d$, le retrait des mauvaises données et les termes correctifs devront alors être décidés avant le calcul.

### Contenu des fichiers HDF5 (proposition)

Un fichier par séisme :

| Nom | Contenu |
|---|---|
| `/A` | nombre de données × $N$, simple précision, **non pondérée** |
| `/d`, `/sigma` | décalages de temps et écarts-types |
| `/data` | les lignes de ton tableau CSV pour ce séisme |

Et un fichier commun :

| Nom | Contenu |
|---|---|
| `/voxels` | centre, limites et volume de chaque voxel |
| `/parameters` | à quel voxel et quel paramètre correspond l'inconnue $j$ |
| `/prior/Cm`, `/prior/L` | tes contraintes et ta matrice de lissage (facultatif) |
| `/config` | filtre, opérateur, modèle 1D, commit de flexOPT |

Pour l'article, nous tracerons aussi quelques exemples de noyaux (un ou deux par phase) : une coupe verticale le long du grand cercle et des coupes horizontales à quelques profondeurs.

## 7. Un modèle 1D, ou « plusieurs modèles 1D »

Le plus simple et le plus cohérent est un seul modèle 1D pour tout le globe, le même que celui de $T_{ref}$.

Si tu as déjà un modèle 3D, nous pouvons en extraire quelques modèles 1D régionaux et en attribuer un à chaque couple séisme–station. Cela reste grossier :

- un trajet n'utilise qu'un seul modèle 1D, donc les différences entre le côté source, le milieu et le côté station sont ignorées ;
- il faut recalculer un jeu de SGT par modèle ;
- le décalage de temps doit être calculé par rapport au **même** modèle 1D, sinon $d$ et $A$ sont incohérents.

Pour une première inversion, nous conseillons donc un seul modèle 1D.

## 8. Installer flexOPT

Tu n'as pas besoin d'installer flexOPT pour répondre aux questions ci-dessus, ni pour utiliser le fichier HDF5 (`h5py` en Python suffit). Si tu veux calculer des noyaux toi-même, voici les étapes.

### Ordinateur portable (macOS ou Linux)

```sh
curl -fsSL https://install.julialang.org | sh   # puis rouvrir le terminal
juliaup add 1.12
git clone https://github.com/seismobassoon/flexOPT.jl flexOPT
cd flexOPT
julia +1.12 --project=. -e 'using Pkg; Pkg.instantiate()'
julia +1.12 --project=. dev/spherical1DelasticKernel/run.jl k1     # test
```

Il faut Julia **1.12**. La première installation télécharge et compile beaucoup de paquets : compte environ 6 Go de disque ; sur une machine Linux à 4 cœurs, la compilation seule a pris 17 minutes. Le test `k1` vérifie les SGT dans PREM (réciprocité, précision de l'interpolation) ; il dure environ 4 minutes, et `reciprocity ... worst relative difference` doit être de l'ordre de $10^{-10}$.

Si tu avais déjà téléchargé flexOPT, fais d'abord un `git pull` : les versions du 17 au 22 décembre 2026 échouaient sur une machine fraîchement installée, c'est maintenant corrigé.

Sur une machine sans écran (un cluster, par exemple), la compilation signale un échec de `GLMakie` : ces calculs n'en ont pas besoin, tu peux l'ignorer. Sur notre machine de test, `GMT` a aussi échoué, sans effet sur ce calcul.

Sous Windows, utilise WSL2 et suis les étapes Linux (nous n'avons pas testé Windows).

Pour utiliser les notebooks Jupyter, lance aussi `julia +1.12 scripts/install_notebook_kernel.jl`.

### Cluster (Slurm)

1. Sur un **nœud de connexion qui a accès à Internet**, installe juliaup, fais le `git clone` et télécharge les paquets. Si ton répertoire personnel est petit, place d'abord les paquets sur un autre disque :

   ```sh
   export JULIA_DEPOT_PATH=/ton_grand_disque/julia_depot # aussi dans le job
   JULIA_PKG_PRECOMPILE_AUTO=0 julia +1.12 --project=. -e 'using Pkg; Pkg.instantiate()'
   ```

2. La compilation et les calculs se font sur un nœud de calcul, pas sur le nœud de connexion :

   ```sh
   #!/bin/bash
   #SBATCH --job-name=flexopt-k1
   #SBATCH --partition=ta_partition
   #SBATCH --ntasks=1
   #SBATCH --cpus-per-task=4
   #SBATCH --mem=16G
   #SBATCH --time=04:00:00
   export JULIA_DEPOT_PATH=/ton_grand_disque/julia_depot
   cd /ton_chemin/flexOPT
   julia +1.12 --project=. -e 'using Pkg; Pkg.precompile()'
   julia +1.12 --project=. dev/spherical1DelasticKernel/run.jl k1
   ```

Ce calcul n'utilise que le CPU, il ne faut pas de GPU. Pour le calcul réel, chaque profondeur de source peut être un job indépendant, donc la parallélisation est facile.

Pour toute publication utilisant flexOPT, merci de le citer comme indiqué dans le `README.md` du dépôt, avec le commit utilisé (`git rev-parse --short HEAD`).

## 9. État actuel du code

- **Existe déjà** : les noyaux de temps de trajet des ondes S (composante T) dans PREM ($\delta\ln V_s$, $\delta\ln V_p$, densité), à environ 2 % d'une corrélation croisée calculée en perturbant directement le modèle ; et le code des noyaux d'amplitude et de Q sur la composante T.
- **À faire après ta réponse** : ajouter ton filtre et la fonction source aux noyaux, valider les ondes P (composantes Z et R), valider les noyaux OPT5, intégrer sur les voxels et écrire $A$ en HDF5.

Le code est dans `dev/spherical1DelasticKernel/`, et l'exemple de noyau de temps de trajet est `stages/k4_traveltime.jl`. La méthode suit Zhao & Chevrot (2011, *GJI* 185, 922).

Pour toute question, écris à Nobu.
