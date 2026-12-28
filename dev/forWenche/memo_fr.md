# Mémo pour Wenche : tomographie Vp et Vs avec des noyaux à fréquence finie

**Nobuaki Fuji, avec Claude (assistant IA d'Anthropic)**

Version : 22 décembre 2026. Version en chinois traditionnel : [memo_zh-TW.md](memo_zh-TW.md) (même contenu).

Ce mémo explique comment calculer toi-même, sur ton cluster, la matrice $A$ de ta tomographie : temps de trajet et amplitude, Vp et Vs, composantes Z, R et T. Les scripts sont dans `dev/forWenche/` du dépôt flexOPT. La section 8 (résolution et filtrage tomographique) s'adresse surtout à Frédéric. Nous n'avons rien calculé avec tes données.

## 1. Vue d'ensemble

![Étapes du travail](figures/fig1_workflow_fr.png)

*Figure 1 : les étapes. Cadres en tirets : tes données et tes choix ; bleu : flexOPT ; vert : inversion et résolution. Tout est en Julia.*

1. **Mesurer** les décalages de temps $d$ (et les amplitudes) par corrélation croisée, avec une fenêtre pour chaque « séisme – station – composante – phase ».
2. **Choisir** le filtre, le modèle 1D et les voxels, dans un seul fichier de configuration.
3. **Calculer les SGT** (tenseurs de Green en déformation). Leur fréquence maximale dépend de ton filtre.
4. **Calculer $A$ à la volée** : le noyau « banana-doughnut » de chaque donnée est calculé, intégré sur les voxels, puis oublié. On ne garde que $A$, dans un fichier HDF5 par séisme.
5. **Inverser**, puis calculer la **résolution**. Ces étapes n'ont plus besoin des SGT.

$$d_i=\sum_j A_{ij}\,m_j,\qquad A_{ij}=\int_{V_j}K_i(\mathbf r)\,dV$$

- $i$ : une mesure (séisme, station, composante, phase, temps ou amplitude)
- $j$ : voxel × paramètre ($\delta\ln V_p$ ou $\delta\ln V_s$)
- $d_i = T_{obs}-T_{ref}$, **positif si l'observation arrive après la forme d'onde de référence**, ou $d_i=\ln(A_{obs}/A_{ref})$ pour l'amplitude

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

- Ton filtre et ta fenêtre entrent dans $u$, $W$ et $J$ : ils **changent directement la forme du noyau**.
- Le noyau d'amplitude utilise **le même** $K_u$, avec le poids $J_A=W\,u/\int W\,u^2\,dt$. L'ajouter ne demande aucun SGT de plus.

## 3. Ce que tu dois décider

Copie `dev/forWenche/config_example.jl` et modifie-le. Les valeurs marquées `[SGT]` dans ce fichier obligent à recalculer les SGT si tu les changes ; les autres obligent seulement à recalculer $A$.

| Choix | Dans la configuration | Notre conseil |
|---|---|---|
| **a. Filtre** | `filter` : type, fréquences de coupure, nombre de pôles, un passage ou aller-retour | **Exactement** celui des données. `poles` est le N de `scipy.signal.butter`, `corners` d'ObsPy ou `n` de SAC, pour un seul passage |
| **b. Forme d'onde de référence** | `stf`, `record`, `attenuation` | Même fonction source, même type de signal (déplacement, vitesse ou accélération) et même Q que tes synthétiques |
| **c. Modèle 1D** | `model` | Celui de $T_{ref}$. PREM est prêt, sans océan |
| **d. Opérateur** | `scheme`, `h` | OPT5 avec `h = 10.0` pour des périodes ≥ 20 s (section 4) |
| **e. Fenêtres** | colonnes du CSV, `ramp` | En secondes après le temps origine (temps du centroïde si `stf` est centrée dessus) |
| **f. Voxels** | `layers`, `dlat`, `quadKm` | Section 5 |
| **g. Amplitude** | `amplitude = true` | La calculer, mais commencer l'inversion par les temps seuls : l'amplitude dépend aussi de Q, de la force de la source et du gain des stations |
| **h. $C_d$, $C_m$, lissage, termes de séisme et de station** | à l'inversion | Peut attendre (section 7) |

Trois points à vérifier avant de lancer le calcul :

- Si tes données sont des **différences entre deux stations** (corrélation multi-stations) ou entre deux phases (ScS−S), la ligne de $A$ est la différence des deux lignes correspondantes : mets les deux mesures dans le CSV, puis soustrais les lignes.
- Fais la liste des **corrections déjà faites** (ellipticité, croûte, topographie, relocalisation), pour ne pas corriger deux fois. Les scripts supposent une Terre sphérique et des stations à la surface.
- Un seul modèle 1D pour tout le globe est le choix le plus cohérent. Avec plusieurs modèles 1D régionaux, il faut un jeu de SGT par modèle, et $T_{ref}$ doit être calculé dans le même modèle que le noyau.

### Le tableau des données

Un fichier CSV avec une ligne par mesure, au format de [pairs_template.csv](pairs_template.csv) (valeurs fictives) :

- **séisme** : identifiant, temps origine, latitude, longitude, profondeur, six composantes du tenseur des moments dans l'ordre $M_{rr}, M_{tt}, M_{pp}, M_{rt}, M_{rp}, M_{tp}$ (GCMT, en N·m)
- **station** : réseau, nom, latitude, longitude, altitude
- **mesure** : composante (Z, R ou T), phase, début et fin de la fenêtre, décalage de temps, $\sigma$, coefficient de corrélation, $\delta\ln A$ et son $\sigma$ (laisser vide si absent), nom du groupe

## 4. Du filtre aux SGT

**Pourquoi les SGT dépendent du filtre.** Un filtre de Butterworth ne coupe pas net : il laisse passer de l'énergie au-delà de sa fréquence de coupure. Les SGT doivent donc aller plus haut. Le script choisit la fréquence maximale là où le filtre tombe à 2 %. Par exemple, pour un filtre 0,01–0,04 Hz (25–100 s) à 4 pôles en aller-retour, les SGT vont jusqu'à 0,062 Hz (16 s). Avec moins de pôles ou un seul passage, il faut aller encore plus haut.

Le filtre lui-même n'est **pas** appliqué aux SGT, mais aux poids $J$ et $J_A$. Avec les mêmes SGT, tu peux donc essayer un autre filtre, une autre fenêtre ou une autre fonction source, tant que la fréquence maximale suffit (fixe alors `sgtFmax`) : il suffit de refaire l'étape w2.

**Ce qui est calculé.** Dans un modèle 1D, un SGT ne dépend que de la profondeur de la source, du rayon et de la distance angulaire. Il faut donc :

- un seul SGT côté récepteur (force à la surface), commun à toutes les stations et à toutes les composantes ;
- un SGT côté source par **profondeur de source différente**. `depthStep = 5.0` arrondit les profondeurs à 5 km pour en réduire le nombre.

Le volume des SGT croît à peu près comme le **cube** de la fréquence maximale. Choisis la période minimale dont tu as vraiment besoin.

Précision des sismogrammes (PREM élastique, périodes ≥ 20 s, source à 500 km, erreur relative par rapport à une solution de référence) :

| Opérateur | Pas radial | Erreur P-SV | Erreur SH | Temps CPU (1 cœur) |
|---|---|---|---|---|
| OPT3 | 5 km | 7,2 % | 0,13 % | 264 s |
| OPT5 | 10 km | 0,58 % | 0,027 % | 180 s |
| OPT5 | 5 km | 0,047 % | 0,0006 % | 356 s |

OPT5 est donc le bon choix dès que tu utilises les composantes Z ou R. OPT3 suffit pour les ondes S sur T.

## 5. Les voxels

Des voxels de 5° × 5° sont trop grands : 5° font 300 km à la CMB et 550 km près de la surface, alors que la longueur d'onde S à 25 s est de 180 km à la CMB. Nous proposons **2° dans les 1000 km du bas (120 km à la CMB) et 4° au-dessus**. C'est la configuration d'exemple. Les cellules ont presque toutes la même surface, sans resserrement aux pôles.

Des voxels plus petits que la résolution ne posent pas de problème si on lisse l'inversion. L'inverse n'est pas vrai : **on peut regrouper des voxels après le calcul, jamais les diviser**. Le temps de calcul des noyaux dépend peu de la taille des voxels, car la distance entre les points d'intégration (`quadKm`) est fixée par la longueur d'onde. C'est surtout la taille de $A$ qui augmente.

$N=2\times$ le nombre de voxels (Vp et Vs). $A$ est en simple précision, pour **une** observable (double ces tailles si tu gardes aussi l'amplitude). $G=A^TC_d^{-1}A$ est en double précision, moitié symétrique seulement :

| Domaine | Voxels | $N$ | $A$, 100 000 données | $A$, 1 million de données | $G$ |
|---|---|---|---|---|---|
| 500 km au-dessus de la CMB, 10 couches | 2° | 206 240 | 82 Go | 825 Go | 170 Go |
| Manteau, 23 couches | 5° | 75 992 | 30 Go | 304 Go | 23 Go |
| **Manteau, 23 couches** | **2° en bas, 4° en haut** | **273 216** | **109 Go** | **1,1 To** | **299 Go** |
| Manteau, 23 couches | 2° partout | 474 352 | 190 Go | 1,9 To | 900 Go |

Avec ces voxels, on garde $A$ et on inverse par LSQR. On ne forme pas $G$, mais tous ses **termes non diagonaux** (compromis entre voxels, et entre Vp et Vs) sont pris en compte, puisque LSQR utilise $A$ entière.

![Voxels et rais](figures/fig3_voxels_fr.png)

*Figure 3 : rais S (trait noir plein) et ScS (tirets orange) dans PREM, source à 600 km, distance 65°. La grille est schématique.*

**Garde des voxels dans tout le manteau, même si seule la région de la CMB t'intéresse.** Les anomalies du manteau au-dessus affectent aussi tes données ; sans voxels pour les recevoir, elles seraient projetées à tort près de la CMB. Autrement, il faut d'abord corriger les données avec un modèle 3D existant. Les temps différentiels (ScS−S, PcP−P) réduisent l'effet sans le supprimer.

## 6. Lancer le calcul

Installe d'abord flexOPT (section 10). Toutes les commandes se lancent depuis le dossier `flexOPT`.

### Étape w0 : vérifier la taille du calcul

```sh
cp dev/forWenche/config_example.jl ma_config.jl      # puis modifie pairsFile, outDir, filter...
julia +1.12 --project=. -t 4 dev/forWenche/run.jl w0 --config=ma_config.jl
```

`w0` affiche la fréquence maximale, la taille des SGT et de $A$, la mémoire nécessaire, et la liste numérotée des SGT (`disks`) et des séismes (`events`). Il prépare aussi les matrices du solveur : lance-le **une fois avant** les jobs parallèles. Dans le fichier de configuration, donne des chemins complets pour `pairsFile` et `outDir`.

### Étape w1 : les SGT

```sh
julia +1.12 --project=. -t 32 dev/forWenche/run.jl w1 --config=ma_config.jl            # tous
julia +1.12 --project=. -t 32 dev/forWenche/run.jl w1 --config=ma_config.jl --job=1    # le numéro 1 seulement
```

Chaque fréquence est écrite dans son propre fichier. Si le job est interrompu, relance la même commande : il reprend où il s'était arrêté.

### Étape w2 : $A$ à la volée

```sh
julia +1.12 --project=. -t 32 dev/forWenche/run.jl w2 --config=ma_config.jl --job=1    # séisme numéro 1
```

Pour chaque point d'intégration $\mathbf r$, chaque fréquence $\omega_k$ et chaque mesure $i$ :

1. on lit la déformation $\varepsilon^S$ due à la source et $\varepsilon^R$ due à une force à la station (réciprocité), par interpolation et rotation des SGT ;
2. on les combine pour obtenir le noyau de forme d'onde $K(\mathbf r,\omega_k)=-\varepsilon^R:\delta C:\varepsilon^S$, avec $\delta C$ pour $\delta\ln V_p$ ou pour $\delta\ln V_s$ (l'autre vitesse et la densité restent fixes) ;
3. on somme sur les fréquences et sur les points du voxel :

$$A_{ij}=\mathrm{Re}\sum_k c_{ik}\int_{V_j}K(\mathbf r,\omega_k)\,dV,\qquad c_{ik}\propto F(\omega_k)\int J_i(t)\,e^{i\omega_k t}\,dt$$

$F$ contient le filtre et la fonction source. $J_i$ est le poids de la section 2, pour le temps ou pour l'amplitude. Les composantes Z, R et T ne diffèrent que par la direction de la force à la station.

### Sur le cluster (Slurm)

Modifie la partition, la mémoire et la durée dans `dev/forWenche/slurm/submit.sh`, puis, avec les deux nombres donnés par `w0` :

```sh
export JULIA_DEPOT_PATH=/ton_grand_disque/julia_depot
bash dev/forWenche/slurm/submit.sh ma_config.jl NOMBRE_DE_SGT NOMBRE_DE_SEISMES
```

Il y a un job par SGT, puis un job par séisme. Nous n'avons pas pu essayer ce script sur un vrai cluster : commence par un seul séisme.

**Ordre de grandeur du temps de calcul** (extrapolé de nos petits tests, à vérifier sur ton premier séisme) : quelques heures·cœur par SGT, et environ une minute·cœur par station et par composante dans w2, pour la configuration d'exemple. Pour 100 000 mesures, cela fait de l'ordre de 2000 heures·cœur. Plusieurs phases sur la même composante d'une station coûtent à peine plus qu'une seule.

### Ce que contiennent les fichiers

| Fichier | Nom | Contenu |
|---|---|---|
| `A/<séisme>.h5` | `A_dT`, `A_dlnA` | données × $N$, simple précision, **non pondérées** ; en s et sans unité, pour $\delta\ln V=1$ |
| | `dT_s`, `sigma_dT_s`, `dlnA`, `sigma_dlnA` | tes mesures (NaN si absentes) |
| | `net`, `sta`, `component`, `phase`, `group`, `window_s` | la description de chaque ligne |
| `voxels.h5` | `bounds`, `volume_km3` | pour chaque voxel : rayons, latitudes et longitudes limites ; volume |
| | `parameter`, `voxel` | l'inconnue $j$ : 1 = $\delta\ln V_p$, 2 = $\delta\ln V_s$ ; numéro du voxel |
| | `config`, `commit` | ta configuration et la version de flexOPT |

L'ordre des inconnues est : d'abord tous les $\delta\ln V_p$, puis tous les $\delta\ln V_s$. En Julia :

```julia
using JLD2
A, d = jldopen(f -> (f["A_dT"], f["dT_s"]), "A/EXAMPLE_1.h5")      # A : (N, données)
```

En Julia, chaque **colonne** est donc une mesure. En Python (h5py), les mêmes fichiers se lisent dans l'autre sens : (données, $N$).

## 7. L'inversion

$$\hat m=\left(A^TC_d^{-1}A+C_m^{-1}+\lambda^2D^TD\right)^{-1}A^TC_d^{-1}d$$

Le script `invert_and_filter.jl` résout ce système par LSQR, sans former $A^TC_d^{-1}A$ :

```sh
julia +1.12 --project=. -t 32 dev/forWenche/invert_and_filter.jl invert DOSSIER \
      --sigma-m=0.01 --lam=100 --out=modele.h5
```

- `DOSSIER` est ton `outDir`. `--sigma-m` est l'écart-type a priori de $\delta\ln V$ ($C_m=\sigma_m^2 I$), `--lam` le poids $\lambda$ des différences $D$ entre voxels voisins. Les valeurs ci-dessus ne sont que des exemples : trace la courbe en L pour choisir.
- $C_d=\mathrm{diag}(\sigma_i^2)$ vient du CSV. On peut estimer $\sigma_i$ à partir du rapport signal sur bruit, du coefficient de corrélation ou de la cohérence entre stations voisines.
- Un terme par séisme (temps origine, position) et un terme par station sont inversés en même temps. `--event-term=0 --station-term=0` les supprime.
- `--observable=dT`, `dlnA` ou `both` choisit les données.
- **Mémoire** : $A$ n'a pas besoin de tenir en mémoire. Le système garde ce qui tient et relit le reste sur le disque à chaque itération. Sur notre machine à 4 cœurs et 15 Go, avec la grille d'exemple, une itération prend environ 0,3 s pour 10 Go en mémoire, et 13 s pour 20 Go relus sur le disque. Il faut souvent des centaines d'itérations : prends si possible un nœud qui a plus de mémoire que la taille de $A$.

**Ce que tu peux changer sans refaire $A$** : $C_d$, les données rejetées, les poids par phase, les termes de séisme et de station, $C_m$, le lissage. **Ce qui oblige à refaire $A$** : le filtre, les fenêtres, la fonction source, le modèle 1D, des voxels plus fins.

## 8. Résolution et filtrage tomographique (pour Frédéric)

Le modèle obtenu n'est pas la Terre, mais la Terre vue à travers la tomographie. En remplaçant $d$ par $A\,m_{vrai}$ + bruit $n$ dans la formule de la section 7 :

$$\hat m=R\,m_{vrai}+A^{\dagger}n,\qquad R=A^{\dagger}A,\qquad A^{\dagger}=\left(A^TC_d^{-1}A+C_m^{-1}+\lambda^2D^TD\right)^{-1}A^TC_d^{-1}$$

$R$ est la **matrice de résolution**. Pour comparer un modèle 3D (géodynamique, par exemple) à la tomographie, il faut d'abord le filtrer : on compare $\hat m$ à $R\,m_{3D}$, et non à $m_{3D}$ (Ritsema et al., 2007).

**On n'a pas besoin de former $R$.** Avec $N\approx270\,000$, elle occuperait environ 600 Go. Il suffit de calculer des données synthétiques $d_{syn}=A\,m_{3D}$, puis de les inverser **exactement comme les vraies données** : le résultat est $R\,m_{3D}$.

```sh
julia +1.12 --project=. -t 32 dev/forWenche/invert_and_filter.jl filter DOSSIER \
      --input=m3d.h5 --sigma-m=0.01 --lam=100 --out=filtre.h5
```

- `m3d.h5` contient un vecteur `m` : $N$ valeurs, $\delta\ln V_p$ puis $\delta\ln V_s$, moyennées sur les voxels, **par rapport au même modèle 1D** que les noyaux. La fonction `voxelAverage` du script fait cette moyenne (exemple ci-dessous).
- Utilise les mêmes $C_d$, $\sigma_m$, $\lambda$ et termes de séisme et de station que pour l'inversion réelle : $R$ dépend de tous ces choix.
- `--noise` ajoute un bruit gaussien d'écart-type $\sigma_i$. En répétant avec plusieurs `--seed`, on voit quelles structures filtrées résistent au bruit (Freissler et al., 2020).

Pour préparer `m3d.h5` à partir de deux fonctions `dlnVp(r, lat, lon)` et `dlnVs(r, lat, lon)` (km, degrés) :

```julia
include(abspath("dev/forWenche/invert_and_filter.jl"))
b = readData("DOSSIER/voxels.h5", "bounds")
jldsave("m3d.h5"; m = vcat(voxelAverage(dlnVp, b), voxelAverage(dlnVs, b)))
```

Deux autres usages :

- `spike DOSSIER --lat=0 --lon=180 --radius=3600 --par=Vs` : réponse à une anomalie dans un seul voxel (une colonne de $R$). On voit dans quelles directions elle s'étale, et combien de Vs passe dans Vp.
- `matrix DOSSIER` : $R$ complète, pour une petite grille (moins de 30 000 inconnues environ).

**Limite** : ce filtre suppose que la théorie qui a servi à calculer $A$ est exacte (perturbation linéaire autour d'un modèle 1D). Il ne contient pas les erreurs dues à une forte hétérogénéité 3D. Pour les évaluer, il faut des sismogrammes synthétiques 3D, mesurés comme les données.

## 9. Ce qui a été vérifié

Le test `w3` additionne une ligne de $A$ sur tous les voxels d'une région, et la compare à la mesure sur des sismogrammes recalculés dans le modèle où Vp (ou Vs) a changé de 0,1 % dans cette région. Réglages : PREM avec Q, OPT5 avec un pas de 10 km, filtre 0,005–0,02 Hz (50–200 s) à 4 pôles en aller-retour, source à 500 km de profondeur, distance 60°.

| Région | Donnée, paramètre | $\delta T$ par corrélation croisée (s) | $\delta T$ par la formule linéaire (s) | $\delta T$ par $A$ (s) | Écart $A$ – linéaire | Écart sur $\delta\ln A$ |
|---|---|---|---|---|---|---|
| 3630–5600 km | P sur Z, Vp | −0,416 | −0,430 | −0,430 | 0,1 % | 0,8 % |
| 3630–5600 km | P sur R, Vp | −0,430 | −0,435 | −0,435 | 0,1 % | 0,1 % |
| 3630–5600 km | S sur R, Vs | −0,611 | −0,615 | −0,619 | 0,6 % | 1,8 % |
| 3630–5600 km | S sur T, Vs | −0,744 | −0,747 | −0,747 | 0,1 % | 5,1 % |
| 3630–5600 km | S sur Z, Vs | −0,214 | −0,189 | −0,163 | 14 % | 10 % |
| tout le manteau | P sur Z, Vp | −0,532 | −0,554 | −0,551 | 0,5 % | 45 % |
| tout le manteau | P sur R, Vp | −0,547 | −0,559 | −0,551 | 1,4 % | 37 % |
| tout le manteau | S sur R, Vs | −0,912 | −0,918 | −0,908 | 1,0 % | 44 % |
| tout le manteau | S sur T, Vs | −1,005 | −1,008 | −1,010 | 0,2 % | 53 % |
| tout le manteau | S sur Z, Vs | −0,725 | −0,678 | −0,710 | 4,7 % | 37 % |

- **Temps de trajet** : $A$ reproduit la formule linéaire de la section 2 à 1,5 % près pour P et S sur leurs composantes principales. L'onde S sur Z est moins bonne (5 à 14 %) : elle est faible, et mélangée à d'autres ondes dans la fenêtre.
- **Choisis des fenêtres propres.** La corrélation croisée et la formule linéaire diffèrent de 0,3 à 4 % sur les phases bien isolées, et de 7 à 13 % pour S sur Z.
- **Amplitude** : bonne dans le manteau inférieur (0,1 à 10 %), **fausse si on inclut le voxel qui contient la source** (37 à 53 % sur la somme). La déformation y est singulière. Sans la couche de la source, P sur Z revient à 0,4 %. Dans chaque ligne d'amplitude, mets donc à zéro les voxels qui entourent la source de ce séisme.
- Les effets croisés (Vs sur P, Vp sur S/T) sont très petits ; leur valeur relative n'est pas fiable.
- La chaîne complète, du CSV aux fichiers HDF5 de $A$, a été exécutée sur un petit exemple. Le filtre est identique à celui de `scipy`. Le filtrage tomographique par LSQR redonne $R\,m$ calculé explicitement à $3\times10^{-5}$ près, sur un problème synthétique de 624 inconnues.

**Pas encore vérifié** : les périodes plus courtes que 50 s, ScS, les ondes diffractées (Pdiff, Sdiff), le script Slurm, macOS et Windows. Avant le calcul complet, lance `w3` chez toi, puis un seul séisme dans ta bande de fréquence avec deux valeurs de `quadKm` (100 et 60, par exemple) : $A$ ne doit presque pas changer.

```sh
julia +1.12 --project=. -t 4 dev/forWenche/run.jl w3      # environ une heure la première fois
```

## 10. Installer flexOPT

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

Si tu avais déjà téléchargé flexOPT, fais d'abord un `git pull` : les versions du 17 au 22 décembre 2026 échouaient sur une machine fraîchement installée, et les scripts `dev/forWenche/` datent du 22 décembre.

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

Ce calcul n'utilise que le CPU, il ne faut pas de GPU. Le calcul réel est décrit dans la section 6.

Pour toute publication utilisant flexOPT, merci de le citer comme indiqué dans le `README.md` du dépôt, avec le commit utilisé (il est écrit dans `voxels.h5`).

## Références

- Zhao, L. & Chevrot, S. (2011), *Geophys. J. Int.* 185, 922 : méthode des noyaux.
- Ritsema, J., McNamara, A. K. & Bull, A. L. (2007), Tomographic filtering of geodynamic models: Implications for model interpretation and large-scale mantle structure, *J. Geophys. Res.* 112, B01, [doi:10.1029/2006JB004566](https://doi.org/10.1029/2006JB004566).
- Freissler, R., Zaroli, C., Lambotte, S. & Schuberth, B. S. A. (2020), Tomographic filtering via the generalized inverse: a way to account for seismic data uncertainty, *Geophys. J. Int.* 223, 254–269, [doi:10.1093/gji/ggaa231](https://doi.org/10.1093/gji/ggaa231).

Pour toute question, écris à Nobu.
