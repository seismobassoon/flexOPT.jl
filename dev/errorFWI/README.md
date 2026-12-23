# dev/errorFWI — erreur de l'opérateur direct et biais de la FWI

Écrit par Claude pour N. Fuji. Rien n'est modifié hors de `dev/errorFWI/`.

## Notation et décisions (N. Fuji, 22/12/2026)

* OPT, sans marque : `A u = Γ f`. Les deux côtés sont OPT. Erreur `ε = u − u_ex`.
* Conventionnel, « moins bien approximé », avec un tilde : `Ã ũ = Γ̃ f`. Erreur `ε̃ = ũ − u_ex`.
* **Ã = différences finies classiques** (collocation, O(2,2)). Le « FD3 » de `helpers/cmame` a une fonction
  test boîte sur [ν−1, ν+1] ; il n'est gardé qu'en note secondaire (`CONVbox`).
* `u_ex` : solution exacte aux nœuds ; `J̃` : dérivées de Fréchet du schéma Ã ; `R` : extraction aux récepteurs.
* Champ d'erreur : `Ã e = A ũ − Γ f` (premier ordre) ou `A e = A ũ − Γ f` (exactement `ũ − u`).
* Biais prédit : `δm ≈ −(J̃ᵀJ̃)⁻¹ J̃ᵀ R e`.
* Chaque recette est divisée par ΣΓ. Sinon les lignes de A et de Ã n'ont pas la même échelle.

| nom dans le code | recette flexOPT |
|---|---|
| `CONVfd` (Ã) | forme forte, `orderB = −1`, `supplementaryOrder = 0`, `testIntegrationBounds = ν ± 1e-3` |
| `OPT3w` (A) | OPT3 faible, `:weak_operator_optimized` (comme `helpers/famousOperators`) |
| `OPT3` | OPT3 faible, `:hierarchical_constrained` (défaut de flexOPT ; étape A seulement) |
| `CONVbox` | « FD3 » de cmame, test boîte (note secondaire) |

## Lancer (depuis la racine du dépôt)

```sh
julia --project=. dev/errorFWI/run.jl recipes            # une fois ; seule étape qui charge flexOPT
julia --project=. dev/errorFWI/run.jl stepA
julia --project=. dev/errorFWI/run.jl stepB1 CONVfd      # idem OPT3w, CONVbox (en parallèle)
julia --project=. dev/errorFWI/run.jl stepB2 data homog  # idem anomaly
julia --project=. -t 2 dev/errorFWI/run.jl stepB2 fwi homog CONVfd   # idem anomaly, OPT3w
julia --project=. -t 2 dev/errorFWI/run.jl stepC homog CONVfd OPT3w   # synthétique, puis noyau ; X X avant X Y
julia --project=. dev/errorFWI/run.jl stepC plot
julia --project=. dev/errorFWI/run.jl stepD lin CONVfd OPT3w     # bruit : synthétique, noyau ; 4 cas ; après stepC
julia --project=. -t 2 dev/errorFWI/run.jl stepD newton CONVfd OPT3w
julia --project=. -t 2 dev/errorFWI/run.jl stepD mc CONVfd OPT3w 1:16 30,10,3    # tirages, S/B
julia --project=. dev/errorFWI/run.jl stepD check        # inversions contre premier ordre, mêmes tirages
julia --project=. dev/errorFWI/run.jl stepD plot         # EF_PPW=20 : lin et plot seulement
julia --project=. dev/errorFWI/run.jl stepE model        # Marmousi-2 lissé ; EF_SIG=50|100|200 (m) ; EF_GEO=surf : réseau en surface
julia --project=. -t 2 dev/errorFWI/run.jl stepE fwd OPT3w 1 2 3 4 6    # traces sur h/q ; idem CONVfd ; h/6 = données (≈ 2 à 10 min)
julia --project=. -t 2 dev/errorFWI/run.jl stepE checks OPT3w           # idem CONVfd ; puis : stepE conv, stepE shift
julia --project=. -t 2 dev/errorFWI/run.jl stepE lin OPT3w              # OPT3w d'abord, puis CONVfd : J, erreurs des traces, e
julia --project=. -t 2 dev/errorFWI/run.jl stepE fwi CONVfd CONVfd true 1e-3   # synthétique, noyau, départ (true, smooth, smoothref), régularisation
julia --project=. dev/errorFWI/run.jl stepE compare
julia --project=. -t 4 dev/errorFWI/run.jl stepF ref 4       # puis ref 6 (après stepE lin ; 1,5 à 5 min) ; EF_GEO=surf idem
EF_PPW=20 julia --project=. -t 4 dev/errorFWI/run.jl stepF lin          # et EF_PPW=10 ; h = 12,5 et 25 m
EF_PPW=20 julia --project=. -t 4 dev/errorFWI/run.jl stepF fwi CONVfd 1e-3     # idem OPT3w ; dernier argument facultatif : ε
julia --project=. dev/errorFWI/run.jl stepF compare
julia --project=. dev/errorFWI/run.jl stepG interfaces     # Marmousi-2 en polygones : interfaces connues, triées par contraste
julia --project=. -t 3 dev/errorFWI/run.jl stepG seafloor   # fond marin SH contre l'exact ; puis : stepG plot ; stepG stability
export OPENBLAS_NUM_THREADS=1                               # étape H : toujours (sinon les threads BLAS saturent la machine)
julia --project=. -t 3 dev/errorFWI/run.jl stepH interface 10 1.0 0.5   # inclinaison, pas ; puis stepH plot, consinterface, layer OPT5w 4, fade OPT5w 4, fadecompare
julia --project=. dev/errorFWI/run.jl stepH water           # spectres dans l'eau ; idem image (contrainte image), vs0 (Vs = 0 dans l'eau)
julia --project=. -t 3 dev/errorFWI/run.jl stepH marmousi OPT5w:ref:1 OPT5w:ref:2/3 OPT5w:ref:0.5   # h = 1 : 12,5 m ; idem CONVcons:none:1, OPT3w:cond:1 ; puis stepH compare
julia --project=. -t 3 dev/errorFWI/run.jl stepH marmousi OPT3w:cond:1:0.3:0.3   # deux derniers nombres : décalage de la roche et du fond marin (en mailles de 12,5 m) ; puis stepH shiftcompare
julia --project=. -t 3 dev/errorFWI/run.jl stepI adjoint OPT3w:ref   # adjoint discret sur petit cas ; stepI cost 1.0 (durées, mémoire) ; stepI gradient 1.0 ; stepI hessian, puis stepI hessian CONVcons:cond (petites inversions)
julia --project=. dev/errorFWI/stages/figures_phone.jl      # figures lisibles sur téléphone, depuis les caches
julia --project=. -t 2 dev/errorFWI/run.jl stepE lin CONVcons   # CONV conservatif ; puis stepE fwi CONVcons CONVcons true 1e-3
julia --project=. dev/errorFWI/run.jl stepB2 plot        # EF_RIDGE=1e-2 : autre régularisation ; EF_PPW=20 : 20 pts/λ
```

Sorties (ignorées par git) : `outputs/stepA`, `outputs/stepB1`, `outputs/stepB2`, `outputs/stepC`, `outputs/stepD`, `outputs/stepE`, `outputs/stepF`, `outputs/stepG`, `outputs/stepH`, `outputs/stepI`, `outputs/figures` (figures pour le téléphone), caches dans `outputs/cache`.

## État (22/12/2026)

**Étape A, 1D homogène** (`outputs/stepA/bias1D.csv`). C = 0,2 ; biais sur c :
FD classique +2,02 % (10 pts/λ), +0,504 % (20) ; OPT3w +0,077 %, +0,0050 % ; boîte −1,76 %, −0,482 %.
Les recettes OPT3 gardent un petit terme en h² (poids voisins de 1/12, pas égaux) ; des poids 1/12 exacts
redonnent les valeurs du test Python (0,075 % et 0,0045 %).

**Étape B1, vérifications 2D SH** (`outputs/stepB1/checks_*.csv`). Limite C = 0,70 pour tous ; gradient adjoint =
différences finies à 2e-8 près (5e-8 pour la boîte) ; réciprocité exacte en homogène, en O(h²) quand μ varie.

**Étape B2, FWI 2D SH** (`outputs/stepB2/bias2D_ridge*.csv`, `bias_*.png`, `wiggles_*.png`).
10 pts/λ, réseau carré de 5 λ, 4 sources, 40 récepteurs, C = 0,4, B-splines espacées de 1,2 λ, données OPT3w
sur grille h/3 (erreur estimée 0,04 %), bords u = 0 identiques sur toutes les grilles.
Biais sur μ à l'intérieur du réseau : environ +2,8 à +2,9 % en moyenne avec Ã, +0,14 % avec A. Ã crée une fausse
anomalie au centre du milieu homogène.

Milieu homogène, FD classique, biais sur μ (%) et écart relatif entre carte prédite et carte obtenue :

| pts/λ | régularisation | moyenne | centre | moyenne prédite Ã / A | centre prédit Ã / A | écart des cartes Ã / A |
|---|---|---|---|---|---|---|
| 10 | 1e-4 | 2,79 | 9,68 | 3,07 / 1,97 | 9,75 / 8,32 | 13 % / 29 % |
| 10 | 1e-3 | 2,80 | 9,39 | 3,09 / 1,96 | 9,66 / 8,08 | 12 % / 28 % |
| 10 | 1e-2 | 2,81 | 6,94 | 3,11 / 2,00 | 7,75 / 6,09 | 13 % / 28 % |
| 20 | 1e-4 | 0,812 | 2,74 | 0,750 / 0,798 | 2,37 / 2,98 | 13 % / 7 % |
| 20 | 1e-3 | 0,815 | 2,66 | 0,754 / 0,800 | 2,31 / 2,89 | 13 % / 7 % |
| 20 | 1e-2 | 0,804 | 2,10 | 0,750 / 0,788 | 1,82 / 2,30 | 12 % / 7 % |

OPT3w, 1e-3 : moyenne 0,145 % puis 0,0102 %, centre 0,57 % puis 0,039 % (10 puis 20 pts/λ).

* La moyenne ne dépend presque pas de la régularisation. La fausse anomalie au centre est présente à tous les
  réglages, toujours positive, mais sa valeur en dépend (6,9 à 9,7 % à 10 pts/λ, 8,1 % à 1e-5).
* **Le classement des deux e s'inverse** : Ã est meilleur à 10 pts/λ, A à 20. L'écart de la version A est divisé
  par 4 quand h est divisé par 2, comme attendu pour un terme en h² ; celui de la version Ã ne baisse pas (12-13 %).
  L'avantage de Ã à 10 pts/λ peut donc être une compensation d'erreurs : ne pas en faire un argument général.

**Étape C, erreur du synthétique ou du noyau ?** (`outputs/stepC/separation*.csv`, `separation_*.png`)
On cherche m tel que `J_Y(m)ᵀ (R u_X(m) − d) + λ m = 0` : X fait le synthétique, Y le noyau (champ direct et champ
adjoint). Même λ absolu et même référence (μ = 1) dans les quatre cas, pas de recherche linéaire, 8 itérations de
plus après convergence. Biais sur μ (%) dans le réseau :

| cas | synthétique / noyau | moyenne | centre | résidu initial → final | effet du noyau (écart relatif des cartes) |
|---|---|---|---|---|---|
| homogène, 10 pts/λ | A / A | 0,145 | 0,57 | 0,032 → 0,026 | |
| | A / Ã | 0,051 | 0,40 | 0,032 → 0,029 | 60 % (0,10 point) |
| | Ã / A | 2,36 | 3,61 | 0,489 → 0,288 | 46 % (1,5 point) |
| | Ã / Ã | 2,80 | 9,44 | 0,489 → 0,277 | |
| anomalie, 10 pts/λ | A / A | 0,143 | 0,64 | 0,539 → 0,025 | |
| | A / Ã | 0,056 | 0,50 | 0,539 → 0,027 | 56 % (0,10 point) |
| | Ã / A | 2,49 | 2,18 | 0,777 → 0,279 | 60 % (2,1 points) |
| | Ã / Ã | 2,94 | 11,2 | 0,777 → 0,265 | |
| homogène, 20 pts/λ | A / A | 0,0102 | 0,039 | 0,0022 → 0,0017 | |
| | A / Ã | 0,0099 | 0,044 | 0,0022 → 0,0017 | 12 % (0,0015 point) |
| | Ã / A | 0,791 | 2,22 | 0,137 → 0,076 | 11 % (0,10 point) |
| | Ã / Ã | 0,815 | 2,66 | 0,137 → 0,075 | |

* L'ordre de grandeur du biais, et surtout sa moyenne, vient du synthétique.
* L'hypothèse « le noyau ne compte pas à convergence » ne tient que si le résidu final est petit. Avec Ã à 10 pts/λ il
  reste 28 % de résidu (dispersion non ajustable) : le noyau explique alors la plus grande part de la fausse anomalie
  au centre (9,4 % avec Ã / Ã, 3,6 % avec Ã / A).
* L'effet absolu du noyau (en points) est divisé par 14 (Ã) et 70 (A) de 10 à 20 pts/λ. C'est compatible avec un
  produit erreur du noyau (h²) × résidu (h² pour Ã, h⁴ pour A), soit 16 et 64.

**Étape D, bruit** (`outputs/stepD/noise*.csv`, `noise_pairs*.csv`, `noise_check.csv`, `noise*.png`)
Milieu homogène, régularisation 1e-3, même λ et même référence que l'étape C.

* **Bruit** : gaussien, indépendant d'une trace à l'autre, stationnaire, de même bande que la source
  (spectre d'amplitude f² exp(−f²/f0²)), ajouté aux données brutes.
* **Définition de S/B** : rms du signal sans bruit / rms (d'ensemble) du bruit, sur tous les échantillons utilisés
  (traces à plus de 2,5 λ, fenêtre 0..T entière, donc **y compris la partie calme avant les arrivées**).
  Un S/B pris sur les arrivées seules donnerait des nombres plus grands.
* **Tirages** : graines fixes (`Xoshiro(20261222 + k)`), les mêmes pour les quatre cas et tous les S/B. 16 inversions non linéaires
  par cas à S/B = 30, 10, 3 ; 8 à S/B = 1 ; S/B = 100 : premier ordre et un seul tirage.
* **Premier ordre** : δm = K⁻¹ J_Yᵀ n, avec K = ∂g/∂m + λ (différences finies du gradient, second ordre compris). La formule usuelle
  (J_YᵀJ_X + λ) à la place de K se trompe de moins de 2 % avec le synthétique A, mais de −9 à −13 % (Ã/Ã) et +30 à +38 % (Ã/A)
  avec Ã à 10 pts/λ, parce que le résidu sans bruit reste grand.

S/B où l'écart type du bruit égale le biais numérique (en dessous, le bruit domine) :

| | biais sans bruit A ; Ã (%) | écart type à S/B = 10, A ; Ã (%) | S/B d'égalité, A | S/B d'égalité, Ã |
|---|---|---|---|---|
| 10 pts/λ, moyenne du réseau | 0,145 ; 2,80 | 0,030 ; 0,036 | 2,1 | 0,13 * |
| 10 pts/λ, centre | 0,57 ; 9,4 | 0,26 ; 0,30 | 4,6 | 0,32 * |
| 10 pts/λ, rms par nœud | 0,17 ; 3,2 | 0,20 ; 0,22 | 11,5 | 0,69 * |
| 20 pts/λ, moyenne | 0,0102 ; 0,815 | 0,031 ; 0,032 | 30 | 0,39 * |
| 20 pts/λ, centre | 0,039 ; 2,66 | 0,26 ; 0,26 | 66 | 0,97 * |
| 20 pts/λ, rms par nœud | 0,0124 ; 0,915 | 0,20 ; 0,20 | 161 | 2,2 |

(*) S/B < 1 : extrapolation du premier ordre, hors de son domaine vérifié. 20 pts/λ : formule usuelle seule, sans inversion bruitée.

* **Pas de seuil universel.** Le biais est cohérent dans l'espace, le bruit non : le S/B d'égalité change d'un facteur 5 entre
  moyenne et nœud. Il dépend aussi de la quantité de données (écart type attendu en 1/√N ; non testé ici), de la bande et de λ.
  Pour un biais « négligeable » (un tiers de l'écart type), diviser ces S/B par 3.
* **Validité du premier ordre**, contre les inversions sur les mêmes tirages (écart rms / écart type) : environ 1 % à S/B = 30, 1,5 à
  3,5 % à 10, 5 à 11 % à 3, 13 à 36 % à 1 pour A/A et Ã/Ã. Le bruit déplace peu le biais jusqu'à S/B = 3 (≤ 0,024 point) ; à S/B = 1,
  la moyenne monte de 0,073 ± 0,014 point (A/A) et 0,085 ± 0,017 (Ã/Ã).
* **À S/B = 1, 4 inversions sur 8 n'ont pas convergé** dans chacun des deux cas mixtes (A/Ã et Ã/A). Elles sont exclues : les
  valeurs mixtes à S/B = 1 sont seulement indicatives. Toutes les autres inversions ont convergé.
* Incertitude d'un écart type : ± 18 % avec 16 tirages, ± 27 % avec 8. Les niveaux de S/B partagent les mêmes tirages : leurs
  écarts ne sont pas indépendants.

L'erreur du noyau agit-elle sur le bruit ? Différence appariée (même bruit, noyau A ou Ã), écart type rapporté à celui du bruit,
au premier ordre, donc le même à tout S/B :

| | moyenne | centre | rms par nœud |
|---|---|---|---|
| synthétique A, 10 pts/λ | 1,01 | 0,83 | 0,83 |
| synthétique Ã, 10 pts/λ | 0,55 | 0,44 | 0,49 |
| synthétique A, 20 pts/λ | 0,19 | 0,15 | 0,16 |
| synthétique Ã, 20 pts/λ | 0,19 | 0,15 | 0,16 |

* **Oui, même avec un synthétique A.** Le noyau Ã augmente l'écart type du bruit de 58 % (moyenne) et 43 % (centre, nœud) à 10 pts/λ,
  mais de 3 à 5 % à 20. Vérifié par les 16 paires à S/B = 30, 10, 3 (nœud : 0,055, 0,165, 0,55 point ; premier ordre 0,056, 0,167, 0,56).
* Avec A à 10 pts/λ, cet effet aléatoire dépasse l'effet du noyau sans bruit sous S/B ≈ 3 (moyenne), 13 (centre), 16 (nœud).
* Contre l'attente : Ã/Ã n'amplifie presque pas le bruit par rapport à A/A (+11 à +21 % à 10 pts/λ). C'est le mélange des deux
  opérateurs, synthétique A et noyau Ã, qui est le plus bruité.

**Étape E, Marmousi-2 lissé** (`outputs/stepE/*.csv`, `*.png`). Choix de N. Fuji (22/12/2026) : SH, pas l'élastique.

* **Modèle** : Vs et ρ de Marmousi-2, fichier `tomography_model_marmousi2.xyz.bin` de l'exemple specfem2d (10 m, fait à partir des SEGY de
  Martin et al., léger lissage pour 5 Hz ; chemin : `EF_MARMOUSI2`). Fenêtre x 9,0–10,8 km, profondeur 1,1–2,9 km, 650 m sous le
  fond marin. Lissage gaussien ajouté, σ = 100 m. Modèle continu = série de B-splines cubiques, la même sur toutes les grilles.
* **Échelle** : h = 25 m, f0 = 3,22 Hz ; points par longueur d'onde à f0 : 10 (min), 17 (médiane), 28 (max). Vs 806–2290 m/s, μ × 9,6.
  À 6,5 Hz et 25 m (2017), la même fenêtre a 5,0 / 8,6 / 14 points.
* **Vérifications** : stable sur 3000 pas (C local ≤ 0,4) et 2000 pas (0,6) ; gradient à 3e-7, jacobien à 8e-8. Données : A sur h/6, erreur
  estimée 0,02 % (A à h : 0,82 %) ; Ã extrapolé retrouve ces données à 0,03 % près.
* **Ordre réel** : Ã 2 ; **A 2 aussi** dès h/2 (écarts entre grilles successives), contre 4 en homogène. Erreur des traces à h :

| lissage σ | Ã | A | rapport |
|---|---|---|---|
| 50 m | 27,7 % | 1,57 % | 18 |
| 100 m | 24,1 % | 0,82 % | 29 |
| 200 m | 24,9 % | 0,75 % | 33 |

Inversion : μ = μ_vrai (1 + Σ m_k φ_k), ρ connu, sans bruit ; le biais est donc en % de μ local. Même λ absolu pour A et Ã. Statistiques dans le
réseau (réseau carré : mêmes positions qu'à l'étape B2) :

| réseau | régularisation | Ã : moyenne ; rms ; min / max (%) | A : moyenne ; rms ; min / max (%) | rapport des rms |
|---|---|---|---|---|
| carré | 1e-4 | 1,10 ; 1,71 ; −3,4 / 3,4 | −0,017 ; 0,090 ; −0,21 / 0,22 | 19 |
| carré | 1e-3 | 1,10 ; 1,68 ; −2,6 / 3,5 | −0,016 ; 0,080 ; −0,20 / 0,22 | 21 |
| carré | 1e-2 | 1,19 ; 1,48 ; −1,1 / 3,1 | −0,012 ; 0,053 ; −0,10 / 0,14 | 28 |
| surface | 1e-3 | 0,51 ; 1,97 ; −3,7 / 5,0 | −0,071 ; 0,130 ; −0,39 / 0,18 | 15 |

Prédictions du biais, régularisation 1e-3 (écart relatif des cartes ; corrélation) :

| prédiction | Ã, carré | Ã, surface | A, carré | A, surface |
|---|---|---|---|---|
| `A e = A ũ − Γ f` | 0,27 ; 0,94 | 0,81 ; 0,64 | | |
| `Ã e = A ũ − Γ f` | 0,23 ; 0,96 | 0,36 ; 0,93 | | |
| erreur vraie des traces | 0,27 ; 0,94 | 0,85 ; 0,63 | 0,004 ; 1,00 | 0,02 ; 1,00 |
| formule homogène, points par λ locaux | 0,69 ; 0,42 | 0,97 ; 0,36 | 1,08 ; 0,00 | 1,07 ; 0,18 |

* **Tient** : l'avantage de A (rms 15 à 28 fois plus petit ; 19 en homogène à 10 pts/λ) ; signe et moyenne positifs du biais de Ã ; fausses structures
  avec Ã ; moyenne presque insensible à la régularisation.
* **Ne tient plus** : l'ordre 4 de A ; la fausse anomalie unique et positive au centre (ici plusieurs taches des deux signes) ; pour A, le biais moyen de +0,14 %
  (ici il oscille autour de zéro).
* **Formule homogène locale** (relation de dispersion moyennée sur les angles et la bande ; en homogène elle donne 2,99 % pour 2,80 % obtenus) : bonne pour
  la moyenne de Ã dans le réseau carré (1,17 contre 1,10 %), pas pour la carte ; fausse pour A (rms 0,022 contre 0,080 %, corrélation nulle), dont le biais
  vient des variations de μ et ρ, absentes de la formule ; fausse aussi pour la moyenne de Ã en surface (1,17 contre 0,51 %).
* **Le meilleur e est ici `Ã e = …`** (à 25 m ; voir l'étape F pour 12,5 m et pour le test de la compensation), alors que ses traces sont très loin de l'erreur vraie (écart 56 % en carré, 71 % en surface ; 3 à 4 % pour `A e = …`). En
  surface il prédit mieux que l'erreur vraie elle-même : la limite est la linéarisation (41 % d'erreur de traces), et il y a compensation d'erreurs.
* **Noyau** (synthétique / noyau, carré, 1e-3) : Ã/A au lieu de Ã/Ã change la carte de 29 % (0,48 point rms) sans changer la moyenne ; A/Ã au lieu de
  A/A de 35 % (0,028 point). Résidu final de Ã : 13 %. Le noyau compte donc moins qu'en homogène à 10 pts/λ (46 et 60 %).
* **Départ plus lisse** (Vs lissé à σ = 300 m, erreur sur μ dans le réseau : 17 % rms, 45 % au plus ; décalage maximal des traces 0,31 période) : Ã et A
  retombent sur la même solution qu'en partant du vrai modèle (écart < 1e-5 %). Pas de saut de cycle.
* **Régularisation centrée sur le départ lisse** (cas pratique, vrai modèle inconnu) : erreur rms 2,73 % avec Ã, 2,21 % avec A. L'erreur de régularisation
  domine alors, et l'avantage de A sur l'erreur totale devient petit.
* Réseau « surface » : ligne à 150 m sous le haut de la fenêtre, 5 sources, 31 récepteurs, offsets > 250 m, bords u = 0 : ce n'est pas une surface libre.
  Depuis le modèle lisse, même solution aussi (écart ≤ 1e-5 %).

**Étape F, Marmousi-2 lissé à h = 25 et 12,5 m : quel e prédit le biais de Ã ?** (`outputs/stepF/*.csv`, `two_steps_*.png`)

* Même modèle continu, fenêtre, réseaux, f0, C, B-splines (300 m) et régularisation centrée sur le vrai modèle. **λ** : la fonction coût est une somme
  sur les pas de temps, donc JᵀJ double quand Δt est divisé par 2 ; λ(h/2) = 2 λ(h), avec λ(h) = régularisation × max diag JᵀJ de A à 25 m.
* **Données** : A sur h/4 et h/6, extrapolées à l'ordre 2. Incertitude 0,003 % (contre h/3, h/4) à 0,014 % (ordre 4 au lieu de 2) ; A à 12,5 m a
  0,18 % (carré) et 0,14 % (ligne), donc 13 à 15 fois plus que l'écart entre ordres 2 et 4. Les valeurs à 25 m changent un peu par rapport à l'étape E (données h/6).

Écart = carte prédite − carte obtenue, rms dans le réseau, en points de % de μ (en % du biais entre parenthèses) :

| réseau, régul. | h (m) | biais Ã : moyenne ; rms | biais A : moyenne ; rms | rapport | écart `Ã e` | écart `A e` | écart erreur vraie |
|---|---|---|---|---|---|---|---|
| carré, 1e-3 | 25 | 1,10 ; 1,68 | −0,017 ; 0,082 | 21 | 0,38 (22 %) | 0,46 (27 %) | 0,46 (27 %) |
| | 12,5 | 0,286 ; 0,417 | −0,007 ; 0,017 | 25 | 0,031 (7,4 %) | 0,027 (6,4 %) | 0,025 (5,9 %) |
| carré, 1e-4 | 25 | 1,10 ; 1,71 | −0,018 ; 0,091 | 19 | 0,45 (26 %) | 0,51 (30 %) | 0,51 (30 %) |
| | 12,5 | 0,283 ; 0,432 | −0,007 ; 0,019 | 23 | 0,036 (8,4 %) | 0,029 (6,6 %) | 0,027 (6,3 %) |
| carré, 1e-2 | 25 | 1,19 ; 1,48 | −0,013 ; 0,054 | 27 | 0,22 (15 %) | 0,36 (24 %) | 0,35 (24 %) |
| | 12,5 | 0,307 ; 0,375 | −0,007 ; 0,012 | 30 | 0,019 (5,0 %) | 0,022 (6,0 %) | 0,018 (4,7 %) |
| ligne, 1e-3 | 25 | 0,51 ; 1,97 | −0,073 ; 0,131 | 15 | 0,72 (36 %) | 1,61 (81 %) | 1,67 (85 %) |
| | 12,5 | 0,083 ; 0,538 | −0,014 ; 0,017 | 31 | 0,043 (7,9 %) | 0,114 (21 %) | 0,116 (22 %) |
| ligne, 1e-4 | 25 | 0,62 ; 5,75 | −0,075 ; 0,278 | 21 | 1,94 (34 %) | 5,12 (89 %) | 5,36 (93 %) |
| | 12,5 | 0,063 ; 1,50 | −0,016 ; 0,029 | 51 | 0,147 (9,8 %) | 0,367 (25 %) | 0,387 (26 %) |
| ligne, 1e-2 | 25 | 0,88 ; 1,55 | −0,011 ; 0,047 | 33 | 0,33 (21 %) | 1,05 (68 %) | 1,08 (70 %) |
| | 12,5 | 0,235 ; 0,404 | −0,008 ; 0,010 | 41 | 0,021 (5,3 %) | 0,056 (14 %) | 0,058 (14 %) |

Ordres observés entre les deux pas (trois régularisations) : biais de Ã 1,9 à 2,0 ; biais de A 2,1 à 2,3 (carré), 2,3 à 3,2 (ligne) ; écart `Ã e` 3,6 à 4,1 ;
écart `A e` 3,8 à 4,2 ; erreur vraie 3,8 à 4,3.

* **Les deux prédictions convergent**, à un ordre voisin de 4 en points (donc environ 2 en relatif). Aucune ne stagne ici, contrairement au milieu
  homogène où `Ã e` restait à 12-13 % ; cette stagnation reste inexpliquée.
* **Classement** : sur la ligne, `Ã e` est 2,2 à 3,2 fois meilleur, aux deux pas. Dans le carré, `Ã e` est meilleur à 25 m ; à 12,5 m les deux se valent (`A e` un peu
  meilleur à 1e-4 et 1e-3, `Ã e` à 1e-2). Il dépend donc de la géométrie : pas de vainqueur général.
* **Plancher attendu** : les deux e mesurent Ã contre A, pas contre la solution exacte. L'erreur propre de A est ici en h², comme celle de Ã : l'écart relatif ne
  devrait pas descendre sous (biais A / biais Ã), soit 2 à 4 % à 12,5 m. Il faudrait un pas plus fin pour le voir.

Test de la compensation. b = biais, p = prédiction ; L = b − p(erreur vraie) : linéarisation ; O = p(`Ã e`) − p(erreur vraie) : remplacement de A par Ã dans l'équation
de e. Donc b − p(`Ã e`) = L − O. **Test ε** : données calculées sur la même grille avec l'opérateur Ã + ε (A − Ã), 1e-3 (`epsilon_*.csv`) ; carré à 25 et 12,5 m, ligne à 25 m seulement.
La FWI de Ã sur la ligne à 25 m, 1e-4, n'avait pas convergé en 40 itérations : refaite en recalculant JᵀJ au modèle courant, elle converge.

* L et O ont presque la même carte (corrélation 0,84 à 0,96 dans tous les cas) et le même ordre (≈ 4) : ils s'annulent en partie. Sur la ligne, O ≈ 0,93 à 0,98 L :
  annulation presque complète. Dans le carré, O ≈ 1,4 à 1,6 L : O corrige trop, le gain est faible.
* Quand ε → 0, l'écart relatif des deux prédictions baisse comme ε et le rapport O/L reste stable : la compensation est **systématique, au second ordre**, pas un hasard à 10 pts/λ.
* Explication proposée : `Ã e = A ũ − Γ f` et J̃ utilisent le même champ ũ et le même Ã⁻¹. Comme Ã est affine en μ, si une variation δμ suffisait à transformer Ã en A, cette
  prédiction serait exacte, sans erreur de linéarisation ; l'erreur vraie, elle, en garde une. Le gain dépend de la part de A − Ã qu'un δμ peut imiter.

**Étape G, Marmousi, eau et discontinuités : inventaire et test du fond marin en SH** (23/12/2026 ; `outputs/stepG/`). Choix de N. Fuji : SH d'abord,
P-SV avec couplage fluide-solide ensuite ; interfaces connues (polygones de specfem2d), triées par contraste.

* **Modèle** : 435 polygones (`lib/marmousiMesh.jl`), eau comprise, fond marin plat à 475 m. Vs de la roche 273–2802 m/s (1 % sous 365 m/s).
* **Interfaces solide-solide** (`interfaces.csv`, `interfaces.png`), seuil sur le coefficient de réflexion SH à incidence normale :

| seuil | longueur (km) | paires de polygones | jonctions de 3 polygones ou plus | jonctions dans la fenêtre des étapes E et F |
|---|---|---|---|---|
| 0 | 1108 | 1027 | 610 | 161 |
| 0,02 | 948 | 867 | 381 | 112 |
| 0,05 | 624 | 679 | 183 | 61 |
| 0,1 | 284 | 407 | 33 | 14 |
| 0,2 | 103 | 194 | 3 | 1 |

  Épaisseur verticale entre deux interfaces de contraste ≥ 0,05 : médiane 60 m, 14 % sous 25 m, 1 % sous 7,5 m.
* **Fond marin sans traction** (`seafloor.csv`, `seafloor.png`), milieu homogène, solution exacte (source image), erreur L2 relative des traces brutes.
  « Avec » : cellules coupées et fantômes de flexOPT. « Sans » : un seul opérateur partout, μ = 0 et ρ = 1010/1960 de celui du solide dans l'eau.

| inclinaison | OPT5 avec, 10 / 20 / 40 pts/λ | OPT3 avec, 10 / 20 / 40 pts/λ | OPT3 sans, 10 / 20 pts/λ |
|---|---|---|---|
| 0° | 1,10 / 0,27 / 0,051 % | 2,43 / 0,52 / 0,084 % | 58 / 36 % |
| 10° | 1,85 / 0,22 % | 2,90 / 0,41 % | 62 / 32 % |
| 25° | 0,74 / 0,16 % | 1,90 / 0,42 % | 54 / 37 % |

  Ordre observé avec condition : 2 à 3. Fond plat posé sur les nœuds : ordre 5,7 (OPT5) et 4,0 (OPT3) ; à 0,37 h entre deux nœuds : 2,0 et 2,2. Sans
  surface : OPT5 0,22 / 0,0032 %, OPT3 1,67 / 0,10 %. C'est donc la surface entre les nœuds qui limite l'ordre ; un ajustement de degré 3 des fantômes ne change pas l'ordre.
* **Stabilité, 6000 pas** : OPT3 et OPT5 avec condition stables (0, 10, 25°). Sans condition, **CONV et OPT5 divergent** (vers 100–130 et 200–240 pas),
  aussi avec Δt/2, avec ρ constant, ou avec μ = 0,01 dans l'eau. OPT3 reste borné à 0 et 10°, mais croît d'un facteur 5000 entre les pas 1000 et 6000 à 25°.
  Saut solide-solide sans traitement (R = 0,1 à 0,3, 0 et 25°) : stable, sauf CONV à 25° et R = 0,3 (facteur 96).
* **CONV avec condition : n'existe pas dans flexOPT** (variante à contrainte image : étape H). Les cellules coupées de flexOPT demandent une forme faible.
* **Nitsche-OPT solide-solide : n'existe qu'en 3D élastique** (`dev/cutCells/nitsche3D`), une interface, deux milieux homogènes. Rien en 2D dans `src/` (prototype SH : étape H), ni
  pour plusieurs interfaces, des jonctions, des couches plus fines que le stencil, l'adjoint. Un prototype 2D SH peut s'écrire ici, sans toucher à `src/`.
* **P-SV** : surface libre 2D validée (OPT3, OPT5). Fluide-solide : `src/fluidSolid` (u+P, fréquence, OPT3, interface horizontale) et `uChiSystem`
  (temps, 2D, tests absents du dépôt). μ = 0 en déplacement : 54–74 % d'erreur.
* **Coût d'OPT5 SH en LU**, extrapolé de mesures jusqu'à 0,32 M nœuds sur un Mac chargé ; 6 s de signal, C = 0,4, par source, sans interfaces de Nitsche :

| domaine | h (m) | pts/λ à 3,22 Hz pour Vs min | nœuds (M) | pas | mémoire LU (Go) | marche |
|---|---|---|---|---|---|---|
| x 8–12 km | 12,5 | 7,8 | 0,08 | 3300 | 0,3 | 3 min |
| x 8–12 km | 6,25 | 15,5 | 0,31 | 6600 | 1,6 | 25 min |
| x 8–12 km | 3,125 | 31 | 1,24 | 13200 | 8 | 4,5 h |
| section entière | 6,25 | 13,6 | 1,32 | 6700 | 8 | 2,4 h |
| section entière | 3,125 | 27 | 5,27 | 13500 | 40 | 23 h |

  P-SV, estimation de structure seulement (non mesurée) : mémoire × 4, durée × 7 environ (2 inconnues, pas de temps fixé par Vp). Aucune mesure sur stella.

**Étape H, Nitsche-OPT 2D SH et référence dans Marmousi-2 simplifié** (23/12/2026 ; `lib/nitscheSH.jl`, `stages/stepH_*.jl`, `outputs/stepH/`). Choix de N. Fuji :
référence OPT5 + Nitsche sur les interfaces fortes, le reste lissé ; CONV sous forme conservative classique (μ aux demi-mailles), Vs = 0 dans l'eau pour « sans condition ».

* **Interface simple** (`interface.csv`, `interface.png`), exact en milieu stratifié, 0, 10, 25°, 10 / 20 / 40 pts/λ : OPT5 + Nitsche (degré 4) 0,24–0,34 / 0,009–0,013 / 0,0014 %
  (40 pts à 0° seulement) ; OPT3 + Nitsche (degré 2) 1,9–2,1 / 0,12–0,23 / 0,046–0,062 % ; sans Nitsche OPT5 4,0–6,4 / 1,5–1,8 / 0,7–0,8 %, OPT3 5,0–7,3 / 1,3–2,6 / 1,3 %.
  **CONV conservatif sans traitement : 30–39 / 7,9–9,1 / 1,8–2,2 %, ordre 2** (`interface_conservative.csv`). L'ancien CONV μu'' + μ'u' stagne à 8,5–10 %.
* **Couche mince** (μ 0,35, ρ 0,9 ; `layer_*.csv`), épaisseur 6, 1 et 0,3 maille, 0 et 10°, 10 / 20 pts/λ : OPT5 + Nitsche 0,7–4,7 / 0,16–0,31 % ; OPT3 + Nitsche 2,5–7,0 / 0,8–1,7 % ;
  sans Nitsche 20–35 / 4–24 %.
* **Milieux variables, contraste qui s'annule le long de l'interface** (`variable_media.csv`), contre OPT5 + Nitsche à 40 pts/λ (pas de solution exacte) : OPT5 0,28 / 0,007–0,008 %, OPT3 1,8 / 0,19–0,20 %.
* **Où cela casse** : (1) croissance lente, facteur 1 + 1e-5 à 1e-3 par pas selon la position, surtout pour une couche ; mesurée jusqu'à × 1,65 entre les pas 1000 et 6000 (couche de 0,3 maille, 10°) ;
  (2) croissance forte (0,07–0,13 par pas) quand une couche coupe un coin de la boîte à 25° en degré 4 : mode collé au bord, absent dans une boîte de 30 mailles ; OPT3 en degré 4 est instable (jusqu'à 0,13 par pas) :
  garder le degré 2 ; (3) jonctions triples : non prévues par la formulation (interfaces emboîtées), non testées.
* **Bogue corrigé** : variables partagées entre threads dans l'assemblage ; il faussait quelques calculs de couche inclinée. Les 18 valeurs d'interface simple à 10 et 20 pts/λ, refaites, sont identiques (`interface_check.csv`).
* **CONV conservatif avec Vs = 0 dans l'eau**, contre l'exact (`vs0.csv`), 10 / 20 pts/λ ; fond marin à 0,37 / 0,74 maille sous une ligne de nœuds en x = 75 (à 10 et 25° cette position varie le long du fond) :
  0° 67 / 40 %, 10° 73 / 33 %, 25° 65 / 30 % ; moyenne harmonique 20 / 11, 45 / 10, 35 / 13 %. Fond sur un nœud (`image.csv`) : 107 / 55 / 27 % ; à mi-maille : 69 / 34 / 16 %. Ordre 1, stable.
* **CONV avec contrainte image**, variante propre à CONV, **validée par N. Fuji (23/12/2026)** et gardée à côté de CONV avec Vs = 0 dans la comparaison et la FWI, fond plat sur un nœud ou à mi-maille : 25 / 5,6 / 1,3 % et 20 / 4,7 / 1,2 %, ordre 2, stable.
* **Divergence dans l'eau** (`water_spectra.csv`) : la forme μu'' + μ'u' n'est pas symétrique, valeurs propres négatives. Croissance par pas : CONV 22–26 %, OPT5 11–13 %, OPT3 0 à 0° et 0,17 % à 25°. Conservative : stable.
  Eau remplacée par un solide lent (Vs 291 m/s, **autre modèle**) : l'ancien CONV diverge encore (7,5–14 %), OPT3 et OPT5 au plus 1,4e-4 par pas.
* **Étape E refaite avec CONV conservatif**, h = 25 m (`outputs/stepE/conservative_bias.csv`) : biais rms sur μ 1,62 % (forme μu'' + μ'u' : 1,68 % ; OPT3 : 0,080 %) ; corrélation des deux cartes 0,998, écart relatif 6 %.
* **Modèle simplifié** (`marmousi_model.png`) : x 1,5–4,5 km, profondeur 0,4–3,1 km, fond marin à 475 m, cinq interfaces nettes (coefficient SH minimal 0,29 à 0,41, donc aucune ne passe sous 0,2 dans la fenêtre ;
  pente au plus 4,5°, couche la plus mince 6,3 mailles de 12,5 m, aucune jonction). Entre elles, Vs et ρ lissés (σ = 50 m) sans traverser une interface ; les interfaces aussi sont lissées. Vs 382–2600 m/s, f0 = 3,06 Hz, 3,7 s,
  une source à 1300 m, bords u = 0. Une interface qui passerait sous le seuil resterait nette jusqu'au bord de la fenêtre.
* **Référence** : 12,5 / 8,33 m contre 6,25 m : 0,163 / 0,015 %. Ordre estimé 5,4, donc erreur de la référence à 6,25 m de l'ordre de 0,004 % (auto-convergence de la même méthode). Sans croissance sur 9000 pas à 12,5 m.
* **Opérateurs** (`marmousi_compare.csv`, `marmousi_wiggles.png`), écart L2 relatif, traces brutes, h = 12,5 / 8,33 / 6,25 m :

| opérateur, sans Nitsche | capteurs à 500 m | ordre | capteurs à 2600 m | ordre |
|---|---|---|---|---|
| CONV, Vs = 0 dans l'eau | 106 / 75 / 55 % | 0,9 | 13,8 / 8,4 / 6,2 % | 1,2 |
| OPT3, Vs = 0 dans l'eau | 100 / 67 / 49 % | 1,0 | 19,1 / 13,1 / 9,2 % | 1,0 |
| OPT5, Vs = 0 dans l'eau | **diverge**, 1,4–1,5 % par pas | – | 10,8 / – / 4,0 % (avant l'arrivée de la divergence) | 1,4 |
| CONV, contrainte image | 31,7 / 15,9 / 9,0 % | 1,8 | 13,8 / 8,4 / 6,2 % | 1,2 |
| OPT3, cellules coupées | 1,53 / 0,36 / 0,18 % | 3,1 | 19,1 / 13,1 / 9,2 % | 1,0 |
| OPT5, cellules coupées | 0,18 / 0,060 / 0,050 % | 1,9 | 10,8 / 6,4 / 4,0 % | 1,4 |
| **OPT3 + Nitsche** (cellules coupées et cinq interfaces) | 1,52 / – / 0,13 % | 3,5 | 0,65 / – / 0,19 % | 1,7 |

  Le fond marin domine à 500 m, les interfaces à 2600 m : **là, OPT3 sans Nitsche fait moins bien que CONV conservatif**. L'ancien CONV avec image (forme μu'' + μ'u') : 92–93 % à 2600 m aux trois pas, et croissance de 0,2–0,3 % par pas ;
  sans condition il diverge (4 % par pas). OPT3 avec Vs = 0 reste borné ici (fond plat sur les nœuds), contrairement au fond incliné à 25°. Eau remplacée par un solide lent (autre modèle, h = 12,5 m) : traces bornées, à 85–89 % de la référence à 500 m.

* **Placement de la grille** (`marmousi_shift.csv`), écart à 500 / 2600 m, chaque cas contre sa propre référence OPT5 + Nitsche ; source et capteurs fixes :

| h | décalage | CONV, contrainte image | OPT3, cellules coupées |
|---|---|---|---|
| 12,5 m | aucun | 31,7 / 13,8 % | 1,53 / 19,1 % |
| 12,5 m | interfaces et roche 0,3 h | 32,3 / 13,1 % | 1,59 / 16,6 % |
| 12,5 m | interfaces et roche 0,6 h | 33,0 / 14,8 % | 1,64 / 16,9 % |
| 12,5 m | tout, fond marin compris, 0,3 h | 26,2 / 13,1 % | 1,43 / 16,6 % |
| 6,25 m | aucun | 8,98 / 6,19 % | 0,18 / 9,24 % |
| 6,25 m | interfaces et roche 0,3 h | 9,08 / 5,87 % | 0,16 / 8,65 % |

  Sous les interfaces, OPT3 sans Nitsche reste moins bon que CONV dans tous ces cas. Ce n'est pas général : sur une seule interface à 40 pts/λ, OPT3 (1,3 %) bat CONV (1,8–2,2 %).
  La contrainte image n'accepte qu'un fond sur un nœud ou à mi-maille : pour 0,3 h elle prend 0,5 h, donc 0,2 h d'erreur de position. Référence du dernier décalage : 8,33 contre 6,25 m, 0,38 / 0,013 %.

**Étape I, préparation de la FWI dans Marmousi-2 simplifié** (23/12/2026 ; `lib/adjointSH.jl`, `stages/stepI_*.jl`, `outputs/stepI/`). FWI : étape J.

* **Adjoint discret** : les matrices de la marche sont déjà réduites aux inconnues libres (`E'ME` pour les cellules coupées, `X'MX` pour Nitsche, matrice image pour CONV, μ = 0 dans l'eau). Leur transposée simple,
  marchée à rebours, est l'adjoint exact : aucune condition adjointe à écrire. Dérivées de A par rapport aux coefficients : 36 couleurs de splines, différences centrées (exactes sans Nitsche, A étant affine en μ).
* **Tests** (`adjoint_tests.csv`, boîte 72 × 54, fond marin, deux interfaces à 4°, 120 coefficients) : produit scalaire 2e-15 à 3e-14 ; différences finies, direction au hasard 2e-11 à 2e-10, paramètres isolés 3e-11 à 2e-9,
  pour CONV (Vs = 0, image), OPT3 et OPT5 (Vs = 0, cellules coupées, Nitsche). OPT5 + Nitsche : 2 paramètres isolés au lieu de 5.
* **Nitsche** : X dépend de μ. Le figer dans la dérivée donne une erreur de gradient de 2,1e-4 (OPT3 ; pas mesuré pour OPT5) et évite de réassembler 72 fois par modèle. Sur le petit cas, le modèle converge au même endroit à 0,009 % de μ près (écart relatif des cartes d'erreur 0,2 %).
* **OPT5 avec Vs = 0** : adjoint exact, mais la marche diverge, donc son adjoint aussi : exclu.
* Somme du gradient par corrélations sur le motif creux de A (`correlationGradient`) : même résultat à 2e-15, coût par pas : 2,6 ms (CONV) à 20 ms (OPT5 + Nitsche) à 12,5 m.

* **Dispositif proposé, à valider par N. Fuji** : μ = μ_vrai (1 + Φ m), splines tous les 150 m (483 coefficients), ρ connu ; interfaces et fond marin connus et fixes ; 8 sources (4 à 1300 m, 4 à 2500 m), 42 capteurs
  (500 et 2600 m, tous les 125 m), T = 4,6 s ; données OPT5 + Nitsche à 6,25 m, les mêmes pour tous, traces brutes ; crête 1e-3 × max diag JᵀJ, λ identique pour tous ; JᵀJ d'OPT3 (cellules coupées, 12,5 m) comme
  préconditionneur, sauf Vs = 0 (J propre), gradient exact de chaque opérateur ; départ au vrai modèle, puis lissé. OPT5 + Nitsche = témoin (même méthode que les données). Ensuite seulement : interfaces inconnues.
* **Durées et mémoire estimées** (`estimate_fwi.csv`, `stages/stepI_estimate.py`), un processus, 8 sources ; mesurées sur un Mac chargé par d'autres calculs, donc à un facteur 2 près  :

| opérateur | itérations | 12,5 m : gradient (min) ; FWI (h) ; mémoire (Go) | 6,25 m : idem |
|---|---|---|---|
| CONV, contrainte image | 18 | 1,3 ; 0,4 ; 0,8 | 9,4 ; 3,0 ; 6,1 |
| OPT3, cellules coupées | 5 | 7,0 ; 0,7 ; 1,6 | 57,5 ; 5,7 ; 9,3 |
| OPT3 + Nitsche | 5 | 11,9 ; 1,2 ; 2,7 | 84,7 ; 8,5 ; 13,6 |
| OPT5, cellules coupées | 5 | 14,3 ; 1,4 ; 3,1 | 161,8 ; 16,2 ; 15,6 |
| CONV, Vs = 0 | 74 | 1,5 ; 1,9 ; 0,8 | 9,7 ; 12,2 ; 6,1 |
| OPT3, Vs = 0 | 49 | 8,5 ; 7,1 ; 1,6 | 68,7 ; 57,2 ; 9,5 |
| OPT5 + Nitsche (témoin) | 5 (supposé) | 36,4 ; 3,6 ; 7,6 | 184,5 ; 18,4 ; 33,5 |

  En plus, à 12,5 m : données environ 1,5 h ; J d'OPT3 (cellules coupées) environ 0,5 h par sources et capteurs, au lieu de 21 h par marches linéarisées (483 par source) ; J propre à chaque opérateur Vs = 0, 10 et 33 min ;
  dérivées d'OPT5 + Nitsche, X figé : jusqu'à 5 h. Itérations : celles du petit cas, à confirmer dans Marmousi.
* **J par sources et capteurs** (`lib/hessianSH.jl`, `stepI hessian`, `hessian_J.csv`) : la marche est invariante en temps, donc une marche par source et une marche adjointe par capteur (impulsion au dernier pas) suffisent.
  Petit cas, 3 sources, 14 capteurs, 120 coefficients : même J que les marches linéarisées à 2–4e-14 (CONV Vs = 0 et image, OPT3 cellules coupées et Nitsche). Fréquences jusqu'à 3 f0 seulement : J à 0,3 %, JᵀJ à 0,01–0,02 %.
* **JᵀJ n'est que le préconditionneur** (`hessian_choice_*.csv`, L-BFGS) : il n'est ni dans la fonction minimisée ni dans la crête, sauf l'échelle λ = 1e-3 max diag JᵀJ, fixée une fois pour tous avec le J d'OPT3 (cellules coupées).
  Avec condition au fond marin ou Nitsche, le modèle convergé est le même avec tous les J essayés, à 1e-4 % de μ près (avec la seule diagonale de JᵀJ, 60 itérations ne suffisent pas).
* **Avec Vs = 0, non** : OPT3 avec le J de CONV va vers un autre modèle (49 % d'écart entre les deux erreurs, erreur rms 43,6 contre 42,9 %, règle à 4e-3 après 60 itérations). CONV : deux minimums, tous deux convergés (règle < 3e-6) : fonction 0,146 et erreur rms 48,5 % avec son propre J, 0,255 et 45,2 % avec le J d'OPT3 ;
  avec le J de CONV image, μ part si loin que la marche explose. Prendre le J propre à l'opérateur (ou celui d'OPT3 pour OPT3), et dire
  dans le papier que ce modèle n'est pas unique. Erreurs rms sur μ du petit cas (capteurs à 2 mailles sous le fond marin, données OPT5 + Nitsche, même grille) :
  CONV Vs = 0 48 %, OPT3 Vs = 0 43 %, CONV image 7,4 %, OPT3 1,69 %, OPT5 1,44 %, OPT3 + Nitsche 0,66 %.
* **Arrêt commun** (`stopping_rule_*.csv`) : max |Φ H0⁻¹ g| < 1e-5 (0,001 % de μ), H0 = JᵀJ + λI d'OPT3, g gradient total de l'opérateur. L'erreur vraie reste sous 4 fois cette valeur près de la convergence.

**Étape J, FWI SH dans Marmousi-2 simplifié, h = 12,5 m** (23/12/2026, accord de N. Fuji pour les quatre opérateurs avec condition au fond marin ; `stages/stepJ_*.jl`, `outputs/stepJ/`, figures 8 à 10 dans `outputs/figures/`).

* Dispositif de l'étape I : 483 coefficients de μ, 8 sources, 42 capteurs (traces à moins de 312 m de la source exclues), données OPT5 + Nitsche à 6,25 m, départ au vrai modèle, λ et arrêt communs (1e-5) tirés de JᵀJ d'OPT3.
* Vérifications : OPT5 + Nitsche à 12,5 m contre les données, 0,15 % ; JᵀJ d'OPT3 contre différences finies, 0,3 à 0,5 % ; gradient contre différences finies, 9e-8 (CONV), 3e-5 (OPT3 + Nitsche, X figé). OPT3 et OPT5 avec condition : pas revérifié ici, seulement étape I.
* Résultats (`bias.csv`, par couche `bias_layers.csv`). Zone éclairée = nœuds où 1 − variance a posteriori / a priori > 0,9, avec JᵀJ d'OPT3 et λ : 41 % de la roche (68 % de la couche 1, 39 % de la couche 4, presque rien ailleurs).

| opérateur | rms éclairé (%) | moyenne éclairée (%) | rms partout (%) | moyenne partout (%) | traces avant → après (%) | itérations |
|---|---|---|---|---|---|---|
| CONV, contrainte image | 5,93 | +1,82 | 4,63 | +0,34 | 32,8 → 18,6 | 51 |
| OPT3, condition seule | 0,81 | −0,15 | 1,92 | −0,53 | 7,50 → 2,83 | 7 |
| OPT5, condition seule | 0,62 | −0,08 | 1,48 | −0,16 | 4,34 → 1,98 | 6 |
| OPT3 + Nitsche | 0,24 | +0,02 | 0,22 | +0,01 | 1,42 → 1,25 | 5 |

* Sans Nitsche, OPT3 et OPT5 se trompent surtout près des interfaces, le plus dans la couche mince 5 (rms 5,6 et 4,1 %, comme CONV 4,6 % ; OPT3 + Nitsche 0,28 %).
* **Prédictions linéaires** (`predictions.csv`), δm = −(J̃ᵀJ̃ + λ)⁻¹ J̃ᵀ e, A = OPT3 + Nitsche même grille, JᵀJ d'OPT3 pour tous. Écart relatif au biais obtenu, zone éclairée : avec la vraie erreur 78 % (CONV), 37 % (OPT3), 23 % (OPT5) ; avec A e = Aũ − Γf 78, 46, 46 %.
  Pour CONV, la rms prédite est bonne (5,9 %) mais pas la carte (corrélation 0,66) : à 33 % d'erreur sur les traces, le problème n'est plus linéaire.
* **Ã e = Aũ − Γf ne marche pas ici** : traces fausses de 100 à 200 %, cartes sans rapport utile. Aussi pour OPT3 contre OPT3 + Nitsche (seules les interfaces diffèrent) et pour CONV contre OPT3 sans Nitsche. Cela marchait dans Marmousi lissé sans eau.
  Expliqué à l'étape K : interface nette, plus la dispersion de CONV dans le volume ; l'échelle des lignes n'y est pour rien.
* Limites : une seule maille, départ au vrai modèle seulement (pas d'autre départ essayé pour CONV), interfaces et ρ connus, mêmes méthodes (Nitsche) pour les données et pour le meilleur opérateur.

**Étape K, pourquoi Ã e = Aũ − Γf échoue** (23/12/2026, petit cas 72 × 54, une source, 14 capteurs, μ 1 / 3,2 ; `stages/stepK_replacement.jl`, `outputs/stepK/`). R = |ẽ − e| / |e| sur les traces ; A e = r redonne ũ − u_A à 1e-10 près ou mieux.

* **Deux causes distinctes.**
  1. *Dispersion de Ã dans le volume* : CONV contre OPT3 sans aucune frontière, R = 69 % à 10 points par λ (f0), 17 % à 20. Baisse comme h². ẽ se propage avec la mauvaise phase.
  2. *Interface nette* : OPT3 contre OPT3 + Nitsche (même volume), R = 51 à 60 % à h = 1. Avec z0 à mi-maille, |ẽ − e| / |u| vaut 3,5, 3,6, 3,6 % pour h = 1, 1/3, 1/5 alors que e baisse (4,7, 1,6, 0,9 %) : R monte à 75, 229, 385 %.
* **Contrôle à 3 points** (`controls.csv`) : Ã et A conservatifs, seul le μ effectif de la maille d'interface change (moyenne arithmétique ou harmonique). ẽ / e = 0,728, 0,728, 0,727 pour les trois h ; rapport μ_A / μ_Ã de cette maille : 0,726.
  Donc près de l'interface A − Ã est du même ordre que A sur une maille, quel que soit h : ẽ n'est pas une correction du second ordre. Avec Nitsche, le résidu s'étale sur plusieurs nœuds (prolongements ajustés sur ũ, qui n'a pas le bon coude) et c'est pire.
* Résidu : 99 à 100 % de |r|² à moins de 1,5 maille de l'interface (OPT3 contre Nitsche). Avec CONV, 12 à 26 % seulement à h = 1 : le reste est la dispersion.
* **Hors de cause** : échelle des lignes (rapport des masses 0,97 à 1,04 à l'interface ; brut 51 %, corrigé 59 %, masse complète 52 %) ; pénalité 0, 10, 100 (même R à 0,2 point près) ; termes de saut (49 % sans) ; fond marin plat avec contrainte image, sur un nœud (63 % avec, 69 % sans frontière ; rapport des masses 2,15 sans effet). Fond marin entre deux nœuds : pas testé.
* Contraste : R = 2, 7, 13, 18, 51, 113 % pour μ2/μ1 = 1,05, 1,2, 1,5, 2, 3,2, 6. Position dans la maille : 24 à 65 %, sans tendance simple.
* Interface lissée : à h = 0,5, CONV donne 14 % (w = 1 à 4), comme sans frontière (17 %), contre 43 % pour l'interface nette avec Nitsche (4°).
* **Variantes** (R à 4° ; temps de marche pour h = 0,5, où A e coûte 2,1 à 2,8 s) :

| variante | OPT3 / OPT3 + Nitsche, h = 1 ; 0,5 | CONV / OPT3 + Nitsche, h = 1 ; 0,5 | temps (OPT3 ; CONV) |
|---|---|---|---|
| Ã e | 60 ; 88 % | 69 ; 43 % | 2,0 ; 0,25 s |
| résidu lissé 1-2-1 | 49 ; 77 % | 57 ; 38 % | idem |
| lignes de A à moins de 1,5 maille | 10 ; 11 % | 66 ; 15 % | 2,3 ; 0,46 s |
| lignes de A à moins de 3 mailles | 0,9 ; 1,4 % | 66 ; 14 % | 2,1 ; 0,59 s |
| Ã e puis 1, 2, 3 corrections du défaut | 16, 7, 2 ; 22, 8, 3 % | 80, 114, 177 (diverge) ; 9, 4, 1 % | une marche de Ã + un résidu de plus chacune |

  Résidu nœud par nœud (P'MX au lieu de X'MX) : 55 au lieu de 60 %, ne répare pas. OPT3 + Nitsche pour corriger, OPT5 + Nitsche pour le résidu : 12 à 13 % (h = 1 et 0,5), 2 % après une correction ; 0,15 s contre 0,40 s à h = 1.
* **Conséquence pour le papier** : garder A e = Aũ − Γf (exact, une marche de A par source, donc le prix de u_A). Ã e seulement si le milieu est lisse et Ã assez fin (R est de l'ordre de |Ã⁻¹A − 1|), ou avec les lignes de A près des interfaces.

## Limites

* Étape H : une source, une fenêtre, SH seulement ; référence vérifiée contre l'exact sur des cas simples, pas dans Marmousi par un autre code.
* La régularisation compte hors du réseau : à 1e-5, μ y dérive fortement pendant l'inversion. Référence : 1e-3.
* L'anomalie vraie est représentable exactement par la base de l'inversion : cela isole l'erreur d'opérateur,
  mais ce n'est pas un test de résolution.
* Bruit idéalisé (gaussien, indépendant entre traces, étape D, homogène seulement), ρ connu, une seule bande de fréquence, deux finesses de grille en 2D homogène, deux dans Marmousi-2, une seule avec l'anomalie.
* Étape E : μ est cherché sous la forme μ_vrai (1 + Φ m), donc le vrai modèle est représentable ; une seule fenêtre de Marmousi-2.

## Questions ouvertes

* Milieu homogène : pourquoi l'écart de la carte prédite avec `Ã e = …` reste-t-il à 12-13 % entre 10 et 20 pts/λ, alors qu'il baisse d'un facteur 3 à 5 (en relatif) dans Marmousi-2 ? Un calcul à
  30 ou 40 pts/λ dirait s'il finit par baisser (en 1D, les deux versions se rejoignent à 40).
* Garder OPT3w comme A dans le papier, ou le réglage par défaut de flexOPT ?
* Étape H : origine de la croissance lente (1e-5 à 1e-3 par pas) de Nitsche-OPT avec des couches ?
* Étape H : jonctions triples (183 au seuil 0,05), pour garder nettes plus d'interfaces ou une fenêtre plus complexe.
