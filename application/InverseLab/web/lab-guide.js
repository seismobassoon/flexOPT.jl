// flexOPT Lab — fiches de TP / lab sheets (Claude-authored, after N. Fuji's Colab notebook "PI TP à l'aide de DF").
// LabGuide.html(task, {pde, form, prob, T}) returns the HTML of the sheet for the current task.
window.LabGuide = (() => {
  // operator 𝔏 and its perturbation δ𝔏 for each PDE (field u, adjoint field λ)
  const OPS = {
    SH: { L: 'ρ ∂ₜ²u − ∇·(μ ∇u)', dL: 'δρ ∂ₜ²u − ∇·(δμ ∇u)', Km: 'K<sub>μ</sub>(x) = ∫ ∇λ·∇u dt,&nbsp;&nbsp; K<sub>ρ</sub>(x) = ∫ λ ∂ₜ²u dt',
      adj: ['même équation, temps inversé (auto-adjointe)', 'same equation, reversed time (self-adjoint)'] },
    GPR: { L: 'ε ∂ₜ²E + σ ∂ₜE − ∇·(ν ∇E)', dL: 'δε ∂ₜ²E + δσ ∂ₜE − ∇·(δν ∇E)', Km: 'K<sub>ε</sub>(x) = ∫ λ ∂ₜ²E dt,&nbsp;&nbsp; K<sub>σ</sub>(x) = ∫ λ ∂ₜE dt',
      adj: ['temps inversé ; le terme σ∂ₜ change de signe : l\'adjoint amplifie là où le direct atténue, ce qui reste stable car on remonte le temps', 'reversed time; the σ∂ₜ term flips sign: the adjoint grows where the forward decays, which stays stable because time runs backwards'] },
    diffusion: { L: 'c ∂ₜu − ∇·(K ∇u)', dL: 'δc ∂ₜu − ∇·(δK ∇u)', Km: 'K<sub>K</sub>(x) = ∫ ∇λ·∇u dt,&nbsp;&nbsp; K<sub>c</sub>(x) = ∫ λ ∂ₜu dt',
      adj: ['−c∂ₜλ − ∇·(K∇λ) : résolu en remontant le temps, c\'est encore une diffusion', '−c∂ₜλ − ∇·(K∇λ): solved backwards in time, it is again a diffusion'] },
    advdiff: { L: '∂ₜC + v·∇C − ∇·(K ∇C)', dL: '−∇·(δK ∇C)  (ou δv·∇C)', Km: 'K<sub>K</sub>(x) = ∫ ∇λ·∇C dt',
      adj: ['−∂ₜλ − v·∇λ − ∇·(K∇λ) : le vent est inversé. L\'advection n\'est pas auto-adjointe, il faut vraiment résoudre l\'équation adjointe', '−∂ₜλ − v·∇λ − ∇·(K∇λ): the wind is reversed. Advection is not self-adjoint, the adjoint equation really has to be solved'] },
    elastic: { L: 'ρ ∂ₜ²u − ∇·(C : ∇u)', dL: 'δρ ∂ₜ²u − ∇·(δC : ∇u)', Km: 'K<sub>μ</sub>(x) = ∫ ∇λ : δC/δμ : ∇u dt',
      adj: ['auto-adjointe (C a les symétries majeures) : temps inversé', 'self-adjoint (C has the major symmetries): reversed time'] },
    helmholtz: { L: '−ρω²u − ∇·(μ ∇u)', dL: '−δρ ω²u − ∇·(δμ ∇u)', Km: 'K<sub>μ</sub>(x) = Re[ ∇λ*·∇u ]',
      adj: ['𝐋ᴴ (transposée conjuguée) : une seule résolution de plus', '𝐋ᴴ (conjugate transpose): one more solve'] },
    static: { L: '−∇·(C : ∇u)', dL: '−∇·(δC : ∇u)', Km: 'K<sub>μ</sub>(x) = ∇λ : δC/δμ : ∇u',
      adj: ['symétrique : même système, source au point de mesure', 'symmetric: same system, source at the data point'] },
  };
  const box = (T, title, inner) => `<section><h3>${T(...title)}</h3>${inner}</section>`;
  const P = (T, fr, en) => `<p>${T(fr, en)}</p>`;
  const OL = (T, items) => `<ol>${items.map(([fr, en]) => `<li>${T(fr, en)}</li>`).join('')}</ol>`;
  const UL = (T, items) => `<ul>${items.map(([fr, en]) => `<li>${T(fr, en)}</li>`).join('')}</ul>`;
  const EQ = (s) => `<div class="eq">${s}</div>`;

  function fsum(c) {
    const { T } = c;
    return box(T, ['Objectif', 'Goal'], P(T, 'Retrouver des sismogrammes à partir de solutions en fréquence, et voir ce que coûtent les choix d\'échantillonnage en ω.', 'Rebuild seismograms from frequency-domain solutions, and see what the choices of ω sampling cost.')) +
      box(T, ['Rappel', 'Reminder'],
        P(T, 'Avec la convention u(t) = (1/2π) ∫ U(ω) e<sup>iωt</sup> dω, l\'équation des ondes ρ∂ₜ²u − ∇·(μ∇u) = f devient, à chaque fréquence, un système linéaire :', 'With the convention u(t) = (1/2π) ∫ U(ω) e<sup>iωt</sup> dω, the wave equation ρ∂ₜ²u − ∇·(μ∇u) = f becomes, at each frequency, a linear system:') +
        EQ('[ −ω²ρ + iω ρ σ(x) − ∇·(μ∇·) ] U(x, ω) = W(ω) δ(x − s),&nbsp;&nbsp; W(ω) = ∫ w(t) e<sup>−iωt</sup> dt') +
        P(T, 'σ(x) est l\'amortissement des couches absorbantes, le même qu\'en temps. Comme u est réel, on ne garde que ω > 0 :', 'σ(x) is the damping of the absorbing layers, the same as in time. Since u is real, only ω > 0 is kept:') +
        EQ('u(x, t) ≈ (1/π) Re Σ<sub>k</sub> U(x, ω<sub>k</sub>) e<sup>iω<sub>k</sub>t</sup> Δω') +
        UL(T, [['<b>Δω</b> : une somme discrète est périodique, de période 2π/Δω. Trop peu de fréquences → les arrivées tardives reviennent au début (repliement temporel).', '<b>Δω</b>: a discrete sum is periodic, with period 2π/Δω. Too few frequencies → late arrivals come back at the start (time aliasing).'],
          ['<b>[ω<sub>min</sub>, ω<sub>max</sub>]</b> : couper la bande de l\'ondelette donne des oscillations (Gibbs) et déforme l\'impulsion. ω<sub>min</sub> trop grand : on perd la partie basse fréquence, celle dont l\'inversion a besoin pour éviter les sauts de cycle.', '<b>[ω<sub>min</sub>, ω<sub>max</sub>]</b>: cutting the wavelet band gives ringing (Gibbs) and distorts the pulse. ω<sub>min</sub> too large: the low-frequency part is lost, the part inversion needs to avoid cycle skipping.'],
          ['<b>ω « numérique »</b> : le schéma saute-mouton ne résout pas −ω² mais −(2 sin(ωΔt/2)/Δt)². Avec cette substitution, les deux calculs résolvent exactement la même équation discrète et coïncident à 10⁻³ près ; avec le ω continu, il reste la dispersion du schéma temporel.', '<b>"Numerical" ω</b>: the leapfrog scheme does not solve −ω² but −(2 sin(ωΔt/2)/Δt)². With this substitution both calculations solve exactly the same discrete equation and agree to 10⁻³; with the continuous ω, the dispersion of the time scheme remains.']])) +
      box(T, ['À faire', 'To do'], OL(T, [
        ['Cocher « Sommer sur les fréquences », garder les réglages par défaut, lancer : les deux traces doivent se superposer.', 'Tick "Sum over frequencies", keep the default settings, run: both traces should overlap.'],
        ['Diminuer le nombre de fréquences jusqu\'à voir le repliement ; noter la période 2π/Δω affichée.', 'Lower the number of frequencies until aliasing appears; note the displayed period 2π/Δω.'],
        ['Réduire ω<sub>max</sub>, puis augmenter ω<sub>min</sub> : décrire ce qui change dans les traces.', 'Lower ω<sub>max</sub>, then raise ω<sub>min</sub>: describe what changes in the traces.'],
        ['Décocher « ω numérique » : où apparaît l\'écart ?', 'Untick "numerical ω": where does the misfit appear?'],
      ])) +
      box(T, ['Pour le compte rendu', 'For the report'], UL(T, [
        ['Combien de résolutions de Helmholtz faut-il pour une trace de durée T sans repliement ? Comparer au coût d\'une simulation temporelle.', 'How many Helmholtz solves does a trace of length T need without aliasing? Compare with the cost of one time simulation.'],
        ['Pourquoi l\'inversion en fréquence part-elle des basses fréquences ?', 'Why does frequency-domain inversion start from low frequencies?'],
      ]));
  }

  function sim(c) {
    const { T, pde } = c, o = OPS[pde];
    if (pde === 'helmholtz' && c.fsum) return fsum(c);
    const time = !['helmholtz', 'static'].includes(pde);
    return box(T, ['Objectif', 'Goal'], P(T, 'Prendre en main le solveur et l\'équation choisie : regarder la fonction de Green avant d\'en dériver quoi que ce soit.', 'Get to know the solver and the chosen equation: look at the Green function before differentiating anything.')) +
      box(T, ['Rappel', 'Reminder'],
        P(T, 'L\'opérateur de votre EDP est', 'The operator of your PDE is') + EQ(`𝔏u = ${o.L} = f`) +
        P(T, 'La fonction de Green est la réponse à une source impulsionnelle en s, à t = 0 :', 'The Green function is the response to an impulsive source at s, at t = 0:') +
        EQ('𝔏 G(x, t; s) = δ(x − s) δ(t)') +
        P(T, 'Si 𝔏 est linéaire, toute solution est une somme de convolutions de G avec la source :', 'If 𝔏 is linear, every solution is a sum of convolutions of G with the source:') +
        EQ('u(x, t) = ∫ dτ ∫<sub>V</sub> dξ f(ξ, τ) G(x, t − τ; ξ)') +
        P(T, `Ici la source est ponctuelle (★) ${time ? 'avec la fonction source choisie (Ricker par défaut, ou gaussienne, ou créneau) pour les ondes, une impulsion gaussienne pour la diffusion' : 'et le problème est résolu directement (système linéaire)'} ; les traces aux ▲ sont donc G convolué avec l'ondelette. Par défaut les bords sont absorbants (couches éponges de 15 mailles, invisibles) et les unités sont celles de la grille (Δx = 1) ; voir « Unités physiques et bords » plus bas.`,
          `Here the source is a point (★) ${time ? 'with the chosen source function (Ricker by default, or Gaussian, or boxcar) for waves, a Gaussian pulse for diffusion' : 'and the problem is solved directly (linear system)'}; the traces at the ▲ are therefore G convolved with the wavelet. By default the edges absorb (15-cell sponge layers, not shown) and units are grid units (Δx = 1); see "Physical units and boundaries" below.`)) +
      box(T, ['À faire', 'To do'], OL(T, [
        ['Modèle homogène (« aucune »), une source, deux ou trois récepteurs : lancer, regarder le film et les traces.', 'Homogeneous model ("none"), one source, two or three receivers: run, watch the movie and the traces.'],
        ['Ajouter le disque (ou peindre une anomalie) et relancer : repérer l\'arrivée directe, les ondes réfléchies, transmises, diffractées.', 'Add the disc (or paint an anomaly) and run again: find the direct arrival, the reflected, transmitted and diffracted waves.'],
        ['Changer la forme (div / développée / figée) dans le modèle hétérogène : qu\'est-ce qui change dans les traces ? Et dans le modèle homogène ?', 'Change the form (div / expanded / frozen) in the heterogeneous model: what changes in the traces? And in the homogeneous model?'],
        ['Ondes : comparer OPT et CONV. Diffusion, advection : remarquer qu\'il n\'y a pas de front d\'onde mais une longueur de diffusion √(Kt).', 'Waves: compare OPT and CONV. Diffusion, advection: notice there is no wavefront but a diffusion length √(Kt).'],
        ['Rejouer le film plus lentement (vitesse 0.25×) ou le parcourir avec le curseur : suivre le front d\'onde et mesurer sa vitesse.', 'Replay the movie more slowly (0.25× speed) or scrub it with the slider: follow the wavefront and measure its speed.'],
        ['Plusieurs ★ tirent en même temps : vérifier la superposition (la somme de deux simulations à une source égale la simulation à deux sources). Une ligne de ▲ donne une section sismique.', 'Several ★ fire at the same time: check superposition (the sum of two one-source simulations equals the two-source simulation). A line of ▲ gives a seismic section.'],
        ['Télécharger les traces (CSV) et le film (WebM) pour le compte rendu.', 'Download the traces (CSV) and the movie (WebM) for the report.'],
      ])) +
      box(T, ['Unités physiques et bords', 'Physical units and boundaries'],
        P(T, 'Dans « Unités et bords », passez de « grille » (Δx = 1, sans dimension) à « SI » : vous donnez alors les vraies valeurs (μ en Pa, ρ en kg/m³, ε en F/m, σ en S/m, K en m²/s…), le pas Δx en m, et éventuellement Δt, la durée et f₀. Laissé vide, Δt est choisi automatiquement à 90 % de la limite de stabilité.',
          'In "Units and boundaries", switch from "grid" (Δx = 1, dimensionless) to "SI": you then give the real values (μ in Pa, ρ in kg/m³, ε in F/m, σ in S/m, K in m²/s…), the step Δx in m, and optionally Δt, the duration and f₀. Left empty, Δt is chosen automatically at 90 % of the stability limit.') +
        EQ('ondes / waves : C = c<sub>max</sub> Δt / Δx ≤ C<sub>max</sub>&nbsp;&nbsp;&nbsp; diffusion : K Δt / Δx² ≤ 0.2&nbsp;&nbsp;&nbsp; λ<sub>min</sub> / Δx = v<sub>min</sub> / (f₀ Δx) ≥ 6') +
        P(T, 'La ligne sous les réglages affiche le nombre de Courant et le nombre de mailles par longueur d\'onde : en rouge, le calcul diverge ou disperse.', 'The line under the controls shows the Courant number and the points per wavelength: in red, the run diverges or disperses.') +
        P(T, 'Chaque bord est <b>absorbant</b> (couche éponge), <b>libre</b> (traction nulle : surface de la Terre, réflexion totale sans changement de signe) ou <b>rigide</b> (u = 0 : réflexion avec changement de signe). En statique (InSAR) rien n\'est absorbé : « absorbant » y vaut surface libre en haut et rigide ailleurs.',
          'Each edge is <b>absorbing</b> (sponge layer), <b>free</b> (zero traction: the Earth\'s surface, total reflection without sign change) or <b>rigid</b> (u = 0: reflection with sign change). In statics (InSAR) nothing is absorbed: "absorbing" there means a free surface on top and rigid elsewhere.') +
        OL(T, [
          ['Ondes élastiques, surface libre en haut, source à 2 mailles de profondeur : repérer l\'onde de Rayleigh (lente, forte, le long de la surface).', 'Elastic waves, free top, source 2 cells deep: find the Rayleigh wave (slow, strong, along the surface).'],
          ['Mettre un bord rigide puis libre : comparer la polarité de la réflexion.', 'Set an edge rigid then free: compare the polarity of the reflection.'],
          ['Fonction source : comparer Ricker, gaussienne et fonction indicatrice (créneau) à même f₀. Regarder la vignette du spectre |S(f)| : laquelle a une moyenne non nulle ? Laquelle produit des vagues parasites derrière le front, et pourquoi la grille ne peut-elle pas la représenter ?', 'Source function: compare Ricker, Gaussian and indicator function (boxcar) at the same f₀. Look at the spectrum thumbnail |S(f)|: which one has a non-zero mean? Which one produces spurious ripples behind the front, and why can the grid not represent it?'],
          ['Choisir Δt un peu au-dessus de la limite affichée et lancer : que se passe-t-il ?', 'Pick Δt slightly above the displayed limit and run: what happens?'],
        ])) +
      box(T, ['Pour s\'amuser', 'For fun'], P(T, 'Le modèle peut venir d\'une photo, d\'un mot ou d\'un tirage « mystère » (niveaux de gris → facteur sur le paramètre). Cochez « Cacher le modèle » et échangez avec un voisin : il doit retrouver l\'image par les tâches 3 à 5, avec « modèle vrai : le mien ». Helmholtz : essayez aussi la somme sur les fréquences.', 'The model can come from a photo, a word or a "mystery" draw (grey levels → factor on the parameter). Tick "Hide the model" and swap with a neighbour: they must find the picture with tasks 3 to 5, using "true model: mine". Helmholtz: try the frequency sum too.')) +
      box(T, ['Pour le compte rendu', 'For the report'], UL(T, [
        ['Identifiez chaque arrivée sur une trace et justifiez par un temps de trajet (distance / vitesse) : les vitesses sont dans le tableau sous la carte, et le survol de la carte donne les valeurs en un point.', 'Identify each arrival on one trace and justify it with a travel time (distance / speed): the speeds are in the table under the map, and hovering over the map gives the values at a point.'],
        ['Pourquoi les formes div et figée donnent-elles la même chose en milieu homogène, et pas en milieu hétérogène ? Laquelle donne le bon coefficient de réflexion ?', 'Why do the div and frozen forms agree in a homogeneous medium but not in a heterogeneous one? Which gives the right reflection coefficient?'],
        ['À quoi servent les couches absorbantes ? Que verrait-on sans elles ?', 'What are the absorbing layers for? What would we see without them?'],
      ]));
  }

  function rec(c) {
    const { T, pde } = c;
    return box(T, ['Objectif', 'Goal'], P(T, 'Vérifier numériquement la réciprocité G(A, t; B) = G(B, t; A), et comprendre quand elle échoue. C\'est elle qui permet, à la tâche 3, de remplacer le champ « venant du récepteur » par un champ direct.', 'Check reciprocity G(A, t; B) = G(B, t; A) numerically, and understand when it fails. It is what lets us, in task 3, replace the field "coming from the receiver" by a forward field.')) +
      box(T, ['Rappel', 'Reminder'],
        P(T, 'On écrit les équations de Green pour deux sources, en a et en b :', 'Write the Green equations for two sources, at a and at b:') +
        EQ('𝔏 G(x, t; a) = δ(x − a) δ(t),&nbsp;&nbsp;&nbsp; 𝔏 G(x, t; b) = δ(x − b) δ(t)') +
        P(T, 'Si 𝔏 est hermitien (auto-adjoint), ⟨𝔏G<sub>a</sub>, G<sub>b</sub>⟩ − ⟨G<sub>a</sub>, 𝔏G<sub>b</sub>⟩ = 0 ; en intégrant sur le volume et en utilisant les Dirac des seconds membres :', 'If 𝔏 is hermitian (self-adjoint), ⟨𝔏G<sub>a</sub>, G<sub>b</sub>⟩ − ⟨G<sub>a</sub>, 𝔏G<sub>b</sub>⟩ = 0; integrating over the volume and using the Diracs on the right-hand sides:') +
        EQ('G(a, t; b) = G*(b, t; a)') +
        P(T, 'Avec les opérateurs localisés du cours (source u<sub>α</sub> = 𝔏⁻¹ℰ<sub>α</sub>1, capteur ℰ<sub>β</sub>) : ℰ<sub>β</sub> u<sub>α</sub> = ℰ<sub>α</sub> u<sub>β</sub>, si ℰ<sub>α</sub> et ℰ<sub>β</sub> sont symétriques. Ici les deux sont des points (même type de source et de capteur).', 'With the course\'s localised operators (source u<sub>α</sub> = 𝔏⁻¹ℰ<sub>α</sub>1, sensor ℰ<sub>β</sub>): ℰ<sub>β</sub> u<sub>α</sub> = ℰ<sub>α</sub> u<sub>β</sub>, if ℰ<sub>α</sub> and ℰ<sub>β</sub> are symmetric. Here both are points (same type of source and sensor).') +
        P(T, 'En discret : 𝔏 devient une matrice 𝐊, et auto-adjoint veut dire 𝐊 = 𝐊ᵀ (pour le produit scalaire choisi). Trois façons d\'écrire ∇·(μ∇u) sont proposées :', 'Discretely: 𝔏 becomes a matrix 𝐊, and self-adjoint means 𝐊 = 𝐊ᵀ (for the chosen inner product). Three ways of writing ∇·(μ∇u) are offered:') +
        UL(T, [
          ['<b>div</b> ∇·(μ∇u), discrétisée en flux : 𝐊 symétrique, réciprocité exacte (à 10⁻¹⁵ près).', '<b>div</b> ∇·(μ∇u), flux discretisation: symmetric 𝐊, exact reciprocity (to 10⁻¹⁵).'],
          ['<b>développée</b> μ∇²u + ∇μ·∇u : même physique continue, mais le terme ∇μ·∇u discrétisé n\'est pas symétrique ; réciprocité à l\'erreur de discrétisation près.', '<b>expanded</b> μ∇²u + ∇μ·∇u: same continuous physics, but the discretised ∇μ·∇u is not symmetric; reciprocity up to discretisation error.'],
          ['<b>figée</b> μ∇²u : une autre physique (c\'est l\'équation 𝔏 = −∂ₜ² + c²∇² du notebook Colab, avec μ = c²). Elle est symétrique pour le produit scalaire pondéré par 1/μ, d\'où G(A,B)/G(B,A) = μ(B)/μ(A).', '<b>frozen</b> μ∇²u: another physics (it is the 𝔏 = −∂ₜ² + c²∇² equation of the Colab notebook, with μ = c²). It is symmetric for the inner product weighted by 1/μ, hence G(A,B)/G(B,A) = μ(B)/μ(A).'],
        ]) +
        (pde === 'advdiff' ? P(T, 'Advection : v·∇ est antisymétrique ; aucun produit scalaire ne rend 𝔏 auto-adjoint. On a seulement G<sub>v</sub>(A, t; B) = G<sub>−v</sub>(B, t; A) : il faut inverser le vent.', 'Advection: v·∇ is antisymmetric; no inner product makes 𝔏 self-adjoint. One only has G<sub>v</sub>(A, t; B) = G<sub>−v</sub>(B, t; A): the wind must be reversed.') : '')) +
      box(T, ['À faire', 'To do'], OL(T, [
        ['Modèle homogène : tester. Les trois formes doivent être réciproques (pourquoi ?).', 'Homogeneous model: test. All three forms should be reciprocal (why?).'],
        ['Placer une nouvelle ★ (= A) dans le disque, B (dernier ▲) dehors : relancer et lire le tableau.', 'Place a new ★ (= A) inside the disc, B (last ▲) outside: run again and read the table.'],
        ['Forme figée : comparer le rapport mesuré G(A,B)/G(B,A) avec μ(B)/μ(A) affiché.', 'Frozen form: compare the measured ratio G(A,B)/G(B,A) with the displayed μ(B)/μ(A).'],
        ['Passer à l\'advection–diffusion : que devient la réciprocité ?', 'Switch to advection–diffusion: what happens to reciprocity?'],
      ])) +
      box(T, ['Pour le compte rendu', 'For the report'], UL(T, [
        ['Le tableau des écarts pour les trois formes, A dans et hors de l\'hétérogénéité.', 'The table of discrepancies for the three forms, A inside and outside the heterogeneity.'],
        ['Montrez que ⟨μ∇²u, v⟩<sub>1/μ</sub> = ⟨∇²u, v⟩ est symétrique et retrouvez le facteur μ(B)/μ(A).', 'Show that ⟨μ∇²u, v⟩<sub>1/μ</sub> = ⟨∇²u, v⟩ is symmetric and recover the factor μ(B)/μ(A).'],
        ['Pourquoi la réciprocité est-elle utile pour calculer des noyaux de sensibilité ?', 'Why is reciprocity useful for computing sensitivity kernels?'],
      ]));
  }

  function ker(c) {
    const { T, pde } = c, o = OPS[pde];
    return box(T, ['Objectif', 'Goal'], P(T, 'Calculer la dérivée de Fréchet des données par rapport au modèle, de deux façons indépendantes : en perturbant un point (Born) et par la méthode adjointe, et vérifier qu\'elles coïncident sans aucun facteur empirique.', 'Compute the Fréchet derivative of the data with respect to the model in two independent ways: by perturbing one point (Born) and by the adjoint method, and check that they agree with no empirical factor.')) +
      box(T, ['Rappel : l\'approximation de Born', 'Reminder: the Born approximation'],
        P(T, 'On perturbe l\'opérateur, 𝔏 → 𝔏 + δ𝔏, et on développe u = u₀ + u₁ + u₂ + … :', 'Perturb the operator, 𝔏 → 𝔏 + δ𝔏, and expand u = u₀ + u₁ + u₂ + …:') +
        EQ('𝔏u₀ = f,&nbsp;&nbsp; 𝔏u₁ = −δ𝔏 u₀,&nbsp;&nbsp; 𝔏u₂ = −δ𝔏 u₁, …') +
        P(T, 'Tronquer après u₁ est l\'approximation de Born : −δ𝔏u₀ est une source <i>virtuelle</i> qui rayonne avec l\'opérateur non perturbé. Pour votre EDP :', 'Truncating after u₁ is the Born approximation: −δ𝔏u₀ is a <i>virtual</i> source that radiates with the unperturbed operator. For your PDE:') +
        EQ(`δ𝔏u = ${o.dL}`) +
        P(T, 'Si δ𝔏 n\'agit qu\'en un point q, δ𝔏 = δ(x − q) 𝔪, la source virtuelle vaut −𝔪 G(q, t; s), et à l\'aide de la réciprocité :', 'If δ𝔏 acts only at one point q, δ𝔏 = δ(x − q) 𝔪, the virtual source is −𝔪 G(q, t; s), and with reciprocity:') +
        EQ('δG(x, t; s; q) = −∫₀<sup>∞</sup> dτ 𝔪 G(q, τ; s) G(q, t − τ; x)') +
        P(T, 'Lecture : la variation au récepteur x est la convolution, au point q, du champ venu de la source et du champ venu du récepteur. Dans le notebook Colab on la calculait point par point et on la comparait à la différence de deux simulations.', 'Reading: the change at receiver x is the convolution, at point q, of the field coming from the source and the field coming from the receiver. In the Colab notebook it was computed point by point and compared with the difference of two simulations.')) +
      box(T, ['Rappel : la méthode adjointe', 'Reminder: the adjoint method'],
        P(T, 'On prend une fonctionnelle des données, ici J = ½ Σ<sub>r</sub> Σ<sub>t</sub> u<sub>r</sub>(t)² (tous les ▲). Sa dérivée en tout point q demande seulement deux simulations :', 'Take a functional of the data, here J = ½ Σ<sub>r</sub> Σ<sub>t</sub> u<sub>r</sub>(t)² (all ▲). Its derivative at every point q needs only two simulations:') +
        OL(T, [['la simulation directe u (source en A), en gardant le champ ;', 'the forward simulation u (source at A), keeping the field;'],
          [`la simulation adjointe λ, source ℰ<sub>β</sub>ᵀ ∂J/∂d<sub>β</sub> = ℰ<sub>β</sub>ᵀ u<sub>β</sub>(t) en chaque ▲, ${o.adj[0]} ;`, `the adjoint simulation λ, source ℰ<sub>β</sub>ᵀ ∂J/∂d<sub>β</sub> = ℰ<sub>β</sub>ᵀ u<sub>β</sub>(t) at each ▲, ${o.adj[1]};`]]) +
        P(T, 'puis le noyau est un produit des deux champs (au signe près, selon la convention de l\'adjoint) :', 'then the kernel is a product of the two fields (up to sign, depending on the adjoint convention):') + EQ(o.Km) +
        P(T, 'En discret, le code fait exactement λᵀ (∂𝐊/∂m<sub>q</sub>) u avec la vraie transposée de 𝐊 : le gradient est exact au niveau du schéma, pas seulement à la limite continue.', 'Discretely, the code computes exactly λᵀ (∂𝐊/∂m<sub>q</sub>) u with the true transpose of 𝐊: the gradient is exact at the level of the scheme, not only in the continuous limit.')) +
      box(T, ['Film des dérivées partielles et noyau de temps de trajet', 'Partial-derivative movie and travel-time kernel'],
        P(T, 'Choisissez « film » : chaque image est K(x, t) = ∂u<sub>r</sub>(t)/∂m(x), la dérivée de la trace à l\'instant t (curseur rose sur la trace). C\'est une simulation adjointe dont la source est un Dirac en t au récepteur — par réciprocité, la convolution, au point x, du champ venu de la source et du champ venu du récepteur, comme dans le notebook Colab.', 'Choose "movie": each image is K(x, t) = ∂u<sub>r</sub>(t)/∂m(x), the derivative of the trace at time t (pink cursor on the trace). It is an adjoint simulation whose source is a Dirac at t at the receiver — by reciprocity, the convolution, at point x, of the field from the source and the field from the receiver, as in the Colab notebook.') +
        P(T, 'Le temps de trajet mesuré par corrélation croisée dans une fenêtre w(t) (Marquering et al. 1999 ; Tromp et al. 2005) se linéarise en', 'The travel time measured by cross-correlation in a window w(t) (Marquering et al. 1999; Tromp et al. 2005) linearises as') +
        EQ('δT = − ∫ w(t) u̇(t) δu(t) dt / ∫ w(t) u̇(t)² dt&nbsp;&nbsp;&nbsp;⇒&nbsp;&nbsp;&nbsp; K<sub>T</sub>(x) = − ∫ w(t) u̇(t) K(x, t) dt / N') +
        P(T, 'Le noyau de temps de trajet est donc l\'intégrale du film sur la fenêtre, pondérée par la vitesse particulaire u̇. On l\'obtient en une seule simulation adjointe, avec la source −w u̇ / N renversée en temps.', 'The travel-time kernel is therefore the integral of the movie over the window, weighted by the particle velocity u̇. It takes a single adjoint simulation, with the source −w u̇ / N reversed in time.')) +
      box(T, ['À faire', 'To do'], OL(T, [
        ['Film : placer la fenêtre sur l\'arrivée directe, puis sur une réflexion ; décrire comment les zones de Fresnel évoluent avec t.', 'Movie: put the window on the direct arrival, then on a reflection; describe how the Fresnel zones evolve with t.'],
        ['Temps de trajet : même fenêtre ; le noyau est-il nul sur le rai (« banana-doughnut ») ? Comparer avec le noyau en énergie. Cliquer sur le noyau : le rapport adjoint / différences finies doit valoir 1.', 'Travel time: same window; is the kernel zero on the ray ("banana-doughnut")? Compare with the energy kernel. Click on the kernel: the adjoint / finite-difference ratio should be 1.'],
        ['Modèle homogène, une ★ et un ▲ éloignés : calculer le noyau. Décrire sa forme (ellipses de foyers ★ et ▲, zones de Fresnel, changements de signe).', 'Homogeneous model, one ★ and one ▲ far apart: compute the kernel. Describe its shape (ellipses with foci ★ and ▲, Fresnel zones, sign changes).'],
        ['Ajouter des ▲ (ou une ligne) puis des ★ : J somme sur tous les récepteurs, les sources tirent ensemble. Comment le noyau se remplit-il ? C\'est déjà, à un pas près, le premier gradient d\'une inversion.', 'Add ▲ (or a line) then ★: J sums over all receivers, the sources fire together. How does the kernel fill in? Up to a step, it already is the first gradient of an inversion.'],
        ['Cliquer sur un lobe positif, un lobe négatif et une zone presque nulle : le rapport adjoint / Born doit valoir 1. Regarder aussi le sismogramme de Born δu<sub>B</sub> : quand arrive-t-il ?', 'Click on a positive lobe, a negative lobe and an almost-zero area: the adjoint / Born ratio should be 1. Look also at the Born seismogram δu<sub>B</sub>: when does it arrive?'],
        ['Refaire avec le disque, puis avec la forme figée : le rapport vaut toujours 1 (pourquoi ?), mais le noyau change.', 'Repeat with the disc, then with the frozen form: the ratio is still 1 (why?), but the kernel changes.'],
        ['Comparer les noyaux de plusieurs EDP : ondes, diffusion, advection–diffusion (vent inversé dans l\'adjoint), Helmholtz.', 'Compare the kernels of several PDEs: waves, diffusion, advection–diffusion (reversed wind in the adjoint), Helmholtz.'],
      ])) +
      box(T, ['Pour le compte rendu', 'For the report'], UL(T, [
        ['Dérivez la formule de δG ci-dessus (même de façon non rigoureuse) et reliez-la au noyau adjoint.', 'Derive the δG formula above (even non-rigorously) and relate it to the adjoint kernel.'],
        ['Combien de simulations faut-il pour la carte entière par Born point par point (comme dans le notebook), et par l\'adjoint ?', 'How many simulations does the whole map take with point-by-point Born (as in the notebook), and with the adjoint?'],
        ['Pourquoi le noyau d\'une onde a-t-il des zones de signes alternés, et celui de la diffusion non ?', 'Why does a wave kernel have zones of alternating sign, and a diffusion kernel not?'],
        ['Pour quelle taille de perturbation l\'approximation de Born cesse-t-elle d\'être bonne ?', 'For what perturbation size does the Born approximation stop being good?'],
      ]));
  }

  const PROB = {
    fwi_ac: [['Inversion de formes d\'onde acoustique', 'Acoustic waveform inversion'],
      ['Plusieurs tirs en surface, récepteurs en surface. Misfit J(m) = ½ Σ<sub>tirs</sub> Σ<sub>réc</sub> ∫ (u − d)² dt. Gradient par l\'adjoint (source adjointe = résidu, temps inversé), lissé, puis L-BFGS avec recherche linéaire.',
        'Several shots at the surface, receivers at the surface. Misfit J(m) = ½ Σ<sub>shots</sub> Σ<sub>rec</sub> ∫ (u − d)² dt. Gradient by the adjoint (adjoint source = residual, reversed time), smoothed, then L-BFGS with a line search.'],
      ['Que se passe-t-il si le modèle de départ est trop loin (saut de cycle) ? Comparez forme div et figée pour les données et pour l\'inversion.', 'What happens if the starting model is too far off (cycle skipping)? Compare div and frozen forms, for the data and for the inversion.']],
    fwi_el: [['Inversion de formes d\'onde élastique', 'Elastic waveform inversion'],
      ['Même chose en élastique P-SV, inversion de μ (donc de Vs). Les ondes de surface et les conversions P–S dominent les données.', 'Same thing in elastic P-SV, inverting μ (hence Vs). Surface waves and P–S conversions dominate the data.'],
      ['Quelles parties du modèle sont retrouvées ? Comparer avec l\'acoustique à acquisition égale.', 'Which parts of the model are recovered? Compare with the acoustic case for the same acquisition.']],
    gpr: [['Radar géologique', 'Ground-penetrating radar'],
      ['Équation des ondes amorties (Maxwell TE) ; on inverse la permittivité ε. La conductivité σ atténue : moins d\'énergie revient de la profondeur.', 'Damped wave equation (Maxwell TE); we invert the permittivity ε. The conductivity σ attenuates: less energy comes back from depth.'],
      ['Comment la profondeur de pénétration limite-t-elle la résolution ? Que changerait une fréquence plus basse ?', 'How does the penetration depth limit the resolution? What would a lower frequency change?']],
    sar: [['SAR = migration', 'SAR = migration'],
      ['Le radar à synthèse d\'ouverture est une migration : l\'image est le premier gradient de l\'inversion de formes d\'onde, 𝐉ᵀ(d − d₀), c\'est-à-dire une rétroprojection des données le long des isochrones.',
        'Synthetic-aperture radar is a migration: the image is the first gradient of waveform inversion, 𝐉ᵀ(d − d₀), that is, a back-projection of the data along isochrones.'],
      ['Pourquoi 𝐉ᵀ n\'est pas 𝐉⁻¹ ? Que faudrait-il pour une « vraie » inversion (amplitudes correctes) ?', 'Why is 𝐉ᵀ not 𝐉⁻¹? What would a "true" inversion (correct amplitudes) need?']],
    insar: [['InSAR : source de Mogi', 'InSAR: Mogi source'],
      ['Trois paramètres (position x, profondeur d, intensité) à partir du déplacement en surface. Metropolis–Hastings (20 000 pas, proposition adaptative) donne la loi a posteriori ; Gauss–Newton donne le maximum, avec Δm = (𝐉ᵀ𝐉)⁻¹𝐉ᵀ r.',
        'Three parameters (position x, depth d, strength) from the surface displacement. Metropolis–Hastings (20,000 steps, adaptive proposal) gives the posterior; Gauss–Newton gives the maximum, with Δm = (𝐉ᵀ𝐉)⁻¹𝐉ᵀ r.'],
      ['Pourquoi profondeur et intensité sont-elles corrélées ? Avec des données « solveur numérique », d est biaisé : distinguez erreur de mesure et erreur de théorie.', 'Why are depth and strength correlated? With "numerical solver" data, d is biased: tell measurement error from theory error.']],
    methane: [['Méthane : localiser et quantifier une fuite', 'Methane: locate and quantify a leak'],
      ['Advection–diffusion ; le problème est linéaire en la source s(x) : d = 𝐆s. On le résout par moindres carrés (CGNR), chaque itération coûtant une simulation directe et une adjointe (vent inversé).',
        'Advection–diffusion; the problem is linear in the source s(x): d = 𝐆s. It is solved by least squares (CGNR), each iteration costing one forward and one adjoint simulation (reversed wind).'],
      ['Où sont les capteurs utiles par rapport au vent ? Pourquoi la source retrouvée est-elle étalée dans la direction du vent ?', 'Where are the useful sensors relative to the wind? Why is the recovered source smeared along the wind?']],
  };

  function inv(c, checker) {
    const { T, prob } = c, p = PROB[prob] || PROB.fwi_ac;
    if (checker) return box(T, ['Objectif', 'Goal'], P(T, 'Savoir ce qu\'une inversion peut résoudre, indépendamment du vrai sous-sol.', 'Know what an inversion can resolve, independently of the true subsurface.')) +
      box(T, ['Rappel', 'Reminder'], P(T, 'Test en damier : même acquisition, même algorithme, même bruit, mais un modèle vrai fait de cases. Là où les cases sont retrouvées, le problème est bien posé ; ailleurs, l\'image montre l\'empreinte de l\'acquisition (traînées, flou), pas la Terre. C\'est une sonde de la matrice de résolution 𝐑 = 𝐆<sup>−g</sup>𝐆.', 'Checkerboard test: same acquisition, same algorithm, same noise, but a true model made of squares. Where the squares are recovered the problem is well posed; elsewhere the image shows the footprint of the acquisition (streaks, blur), not the Earth. It probes the resolution matrix 𝐑 = 𝐆<sup>−g</sup>𝐆.')) +
      box(T, ['À faire', 'To do'], OL(T, [['Lancer avec des cases de 12, puis 6, puis 18 mailles.', 'Run with squares of 12, then 6, then 18 cells.'], ['Augmenter le bruit.', 'Increase the noise.'], ['Comparer avec l\'inversion du vrai modèle (tâche 4).', 'Compare with the inversion of the true model (task 4).']])) +
      box(T, ['Pour le compte rendu', 'For the report'], UL(T, [['Quelle taille de case est résolue, et où ? Reliez-la à la longueur d\'onde et à la géométrie.', 'Which square size is resolved, and where? Relate it to the wavelength and the geometry.'], ['Un damier bien retrouvé garantit-il que l\'anomalie de la tâche 4 est vraie ? (limites du test)', 'Does a well-recovered checkerboard guarantee that the task-4 anomaly is real? (limits of the test)']]));
    return box(T, ['Objectif', 'Goal'], P(T, `Résoudre un problème inverse complet : ${p[0][0]}.`, `Solve a full inverse problem: ${p[0][1]}.`)) +
      box(T, ['Le problème', 'The problem'], P(T, ...p[1]) +
        P(T, 'Données synthétiques calculées avec le modèle vrai + bruit ; on part d\'un modèle simple et on minimise le misfit. Les courbes montrent J au fil des itérations.', 'Synthetic data computed with the true model + noise; start from a simple model and minimise the misfit. The curves show J over the iterations.')) +
      box(T, ['À faire', 'To do'], OL(T, [
        ['Lancer avec les réglages par défaut ; décrire le modèle retrouvé et la décroissance de J.', 'Run with the default settings; describe the recovered model and the decrease of J.'],
        ['Changer le bruit (0 %, 5 %, 15 %) et le nombre d\'itérations : où s\'arrêter ?', 'Change the noise (0 %, 5 %, 15 %) and the number of iterations: where to stop?'],
        ['Ondes : les données sont toujours calculées avec la forme div (la vraie physique). Inverser avec la forme figée : c\'est une erreur de théorie, que le bruit ne peut pas expliquer.', 'Waves: the data are always computed with the div form (the true physics). Invert with the frozen form: this is a theory error, which noise cannot explain.'],
        ['Valider par le test en damier (tâche 5).', 'Validate with the checkerboard test (task 5).'],
        ['Acquisition : cliquez sur la carte avant de lancer pour ajouter des tirs ★, des récepteurs ▲ (ou une ligne de ▲, par exemple un forage), ou en retirer. Comparez une acquisition de surface seule et une acquisition qui entoure l\'anomalie : qu\'est-ce qui est mieux résolu, et combien cela coûte-t-il ?', 'Acquisition: click on the map before running to add shots ★, receivers ▲ (or a line of ▲, e.g. a borehole), or remove some. Compare a surface-only acquisition with one that surrounds the anomaly: what is better resolved, and what does it cost?'],
        ['« La carte modifie : le modèle vrai / le modèle de départ » : peignez au pinceau (taille 1, 2, 4 ou 8 mailles, palette de valeurs, gomme). Partez d\'un modèle de départ qui contient déjà une couche ou un gradient : l\'inversion converge-t-elle plus vite ? Un modèle de départ faux (trop lent de 15 %) peut-il piéger l\'inversion (saut de cycle) ?', '"The map edits: the true model / the starting model": paint with the brush (size 1, 2, 4 or 8 cells, value palette, eraser). Start from a model that already holds a layer or a gradient: does the inversion converge faster? Can a wrong starting model (15 % too slow) trap the inversion (cycle skipping)?'],
        ['« Modèle vrai : le mien » prend le modèle de la tâche 1 (peint, photo, mot, mystère) ; « acquisition : la mienne » prend vos ★ (tirs successifs) et ▲. Avec « cacher », retrouvez l\'image d\'un voisin avant de la révéler.', '"True model: mine" takes the task-1 model (painted, photo, word, mystery); "acquisition: mine" takes your ★ (successive shots) and ▲. With "hide", find a neighbour\'s picture before revealing it.'],
        ['« Itérations (JSON) » donne, pour chaque itération, le modèle, le gradient et les données calculées, avec les données observées : de quoi refaire les figures (Julia : JSON.parsefile, Python : json.load).', '"Iterations (JSON)" gives, for each iteration, the model, the gradient and the computed data, with the observed data: enough to redo the figures (Julia: JSON.parsefile, Python: json.load).'],
      ])) +
      box(T, ['Pour le compte rendu', 'For the report'], UL(T, [p[2],
        ['Écrivez le misfit, son gradient et l\'algorithme utilisé ; combien de simulations coûte une itération ?', 'Write the misfit, its gradient and the algorithm used; how many simulations does one iteration cost?'],
        ['Quel est le rôle du lissage du gradient (ou de la régularisation) ?', 'What is the role of gradient smoothing (or regularisation)?'],
      ]));
  }

  function html(task, c) {
    const body = task === 'sim' ? sim(c) : task === 'rec' ? rec(c) : task === 'ker' ? ker(c) : inv(c, task === 'val');
    const { T } = c;
    return body + `<p class="status">${T('Compte rendu : 5 pages au plus, figures comprises (PNG, CSV et films se téléchargent sous la carte). Pour les plus motivés : la même chose avec les vraies recettes OPT de flexOPT.jl dans le notebook Pluto.', 'Report: 5 pages at most, figures included (PNG, CSV and movies download under the map). For the keenest: the same with the real OPT recipes of flexOPT.jl in the Pluto notebook.')}</p>`;
  }
  return { html };
})();
