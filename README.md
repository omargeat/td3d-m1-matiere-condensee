# TD3D M1 · Matière condensée

Les figures 3D du poly de TD de cristallographie (UE3 Matière condensée 1, Master 1, Aix-Marseille Université),
à manipuler dans le navigateur d'un téléphone, d'une tablette ou d'un ordinateur, sans installation.
Sites jumeaux : `poly3d-cristallochimie` (cours de L2) et `td3d-cristallographie` (TD de L2).

Site : https://omargeat.github.io/td3d-m1-matiere-condensee/

## Mode exercice

Les pages ne donnent aucune réponse : ni indices de Miller pour les plans de l'exercice 1.3, ni coordonnées des points
de haute symétrie, ni position de l'échantillon sur la construction d'Ewald. Les éléments qui aident davantage
(nœuds du réseau réciproque, plans médiateurs, animation 3D d'Ewald) sont sur des boutons.

## Figures

- Exercice 1.3 : les six cubes aux plans grisés de la question 5, un à la fois ; « Autres plans de la famille » montre en pâle
  les plans parallèles dans un bloc de 2 × 2 × 2 mailles.
- Exercice 2.1 : graphite, la maille seule (repris du TD de L2), feuillets étendus sur un bouton.
- Exercice 3.4 : PZB du cfc (Γ, X, L, K, U, W) et PZB du cubique centré (Γ, H, N, P), calculées comme cellules de Wigner-Seitz
  du réseau réciproque ; sommets vérifiés sur les exports Jmol d'origine (fcc.obj, bcc.obj).
  « Nœuds du réseau réciproque » ajoute la maille conventionnelle du réseau réciproque (arête 2/a) en tracé léger.
- Exercice 4.3 : construction d'Ewald de l'annexe. Rayon du cercle relevé sur la figure du poly (3,29 |A*|), I sur le cercle.
  Une croix pâle marque la position du cristal (centre de la sphère). Le curseur fait tourner le réseau réciproque autour de c*
  passant par I ; un nœud s'allume quand il traverse la sphère, et un trait part du cristal dans la direction diffractée.
  Les plans l = ±1 sont dessinés avec c/a = 1,633 (valeur d'illustration, l'énoncé ne donne pas c).

## Organisation

- `figures.js` : la description des figures, produite par `tools/build_figures.py`. Ne pas modifier à la main.
- `td3d.js` : la visionneuse (dessin sur canvas 2D, vues, gestes, construction d'Ewald calculée en direct). Aucune bibliothèque externe.
- `td3d.css` : la mise en page. `index.html` : l'accueil. `<id>.html` : une page par figure.
- `qrcode.png`, `qrcode.svg` : le QR code du site, pour la première page du poly.

## Numéro de version des fichiers

Les pages appellent leurs fichiers avec un numéro (`td3d.js?v=2`). Il faut l'augmenter partout à chaque modification,
sinon un téléphone peut garder une ancienne version en mémoire.

## Licences

- **Code** (`.js`, `.html`, `.css`, `.py`) : licence MIT, voir `LICENSE`.
- **Contenu pédagogique** (figures dans `figures.js`) : licence CC BY 4.0, voir `LICENSE-CONTENU.md`.
  Réutilisation libre, à condition de citer « Olivier Margeat, Aix-Marseille Université ».

## PDF 3D du fascicule (`pdf/Enonces_TDs_3D.pdf`)

Reconstruit par `tools/pdf3d/build_m1.py <pdf source> <pdf sortie>` :
- figures 3D (graphite, PZB cfc et cc) générées depuis les modèles du site, vue de départ identique au dessin, rotation Toupie (axe z vertical) ;
- symboles 3D cliquables (hors des cadres) renvoyant vers la page du site ;
- figures floues redessinées en vectoriel à l'identique (`tools/pdf3d/figures_m1/m1figs.py`, sorties dans `tools/pdf3d/vecto/`). L'annexe d'Ewald garde exactement ses positions (mesures à la règle).
