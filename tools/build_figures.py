# Construit figures.js : la description des figures 3D du TD de M1 (UE3 Matière condensée 1).
# Repère : x vers l'observateur (légèrement à gauche), y à droite, z en haut, comme sur les autres sites.
# La construction d'Ewald (exercice 4.3) est calculée en direct par td3d.js (rotation du cristal) : seuls ses paramètres sont ici.
import json, itertools, math, os
ICI = os.path.dirname(os.path.abspath(__file__))
R4 = lambda v: [round(x, 4) for x in v]
LIBRE = [[0.8041, 0.4642, 0.3714], [0, 0, 1]]
F = []
TD1 = 'TD1 : Cohésion de la matière / Symétries et réseaux'
TD2 = 'TD2 : Structures cristallines'
TD3 = 'TD3 : Réseau réciproque'
TD4 = 'TD4 : Diffraction'

def trait(a, b, kind='maille', grp=None):
    t = R4(a) + R4(b) + [kind]
    return t + [grp] if grp else t

# --- Exercice 1.3, question 5 : les six cubes aux plans grisés (un cube affiché à la fois). Aucun indice n'est donné.
cube = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
aretes = [trait(p, q) for p, q in itertools.combinations(cube, 2) if sum(abs(x - y) for x, y in zip(p, q)) == 1]
plans = [  # (couleur, sommets) relevés sur la figure du poly ; origine au coin d'où partent a, b, c
    [('plan-bleu', [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)])],
    [('plan-vert', [(0, 0, 1), (1, 0, 1), (1, 1, 0), (0, 1, 0)])],
    [('plan-vert', [(0, 0, 0), (0, 1, 0), (1, 1, 1), (1, 0, 1)])],
    [('plan-vert', [(0, 0, 1), (1, 0, 0), (0, 1, 0)]), ('plan-jaune', [(1, 0, 1), (0, 1, 1), (1, 1, 0)])],
    [('plan-jaune', [(0, 0, 0), (1, 0, 1), (0, 1, 1)])],
    [('plan-rose', [(1 / 3, 0, 0), (0, 1 / 2, 0), (0, 0, 1)])],
]
faces = []
for i, pl in enumerate(plans):
    for coul, pts in pl:
        faces.append([[R4(p) for p in pts], coul, 0.5, 'c%d' % (i + 1)])
F.append({'id': 'ex1-3', 'titre': 'Exercice 1.3 · Plans grisés', 'chapitre': TD1,
          'especes': {}, 'atomes': [], 'traits': aretes, 'faces': faces,
          'fleches': [[0, 0, 0, 1, 0, 0, 'a'], [0, 0, 0, 0, 1, 0, 'b'], [0, 0, 0, 0, 0, 1, 'c']],
          'points': [], 'libre': LIBRE,
          'vues': [['a', '[100]', [1, 0, 0], [0, 0, 1]], ['b', '[010]', [0, 1, 0], [0, 0, 1]], ['c', '[001]', [0, 0, 1], [0, 1, 0]]],
          'choix': ['Cube', [[str(i + 1), 'c%d' % (i + 1)] for i in range(6)]],
          'aide': 'Un cube à la fois, dans l\'ordre de la figure du poly (de gauche à droite, puis la seconde ligne).'})

# --- Exercice 2.1 : graphite, repris du TD de L2 (maille seule ; feuillets étendus sur un bouton)
src = json.load(open(os.path.join(ICI, 'graphite_l2.json')))
g = {'id': 'ex2-1', 'titre': 'Exercice 2.1 · Graphite', 'chapitre': TD2, 'especes': src['especes'],
     'atomes': [a + ['!ext'] for a in src['atomes']] + [a + ['ext'] for a in src['variante']['atomes']],
     'traits': [t + ['!ext'] for t in src['traits']] + [t + ['ext'] for t in src['variante']['traits']],
     'axes': src['axes'], 'libre': src['libre'],
     'vues': [[v[0], '[' + v[0] + ']', v[1], v[2]] for v in src['vues']],
     'options': [['Feuillets étendus', 'ext']]}
F.append(g)

# --- Exercice 3.4 : premières zones de Brillouin. Longueurs en 1/a (a : arête de la maille cubique directe).
def polyedre(noeuds_proches):
    """Zone de Wigner-Seitz autour de l'origine : intersection des plans médiateurs des noeuds donnés."""
    plans = [(n, sum(x * x for x in n) / 2) for n in noeuds_proches]
    def dedans(p): return all(sum(a * b for a, b in zip(n, p)) <= d + 1e-9 for n, d in plans)
    som = set()
    for (n1, d1), (n2, d2), (n3, d3) in itertools.combinations(plans, 3):
        M = [list(n1), list(n2), list(n3)]
        det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
        if abs(det) < 1e-9: continue
        def rep(c, v):
            N = [r[:] for r in M]
            for i in range(3): N[i][c] = v[i]
            return (N[0][0] * (N[1][1] * N[2][2] - N[1][2] * N[2][1]) - N[0][1] * (N[1][0] * N[2][2] - N[1][2] * N[2][0]) + N[0][2] * (N[1][0] * N[2][1] - N[1][1] * N[2][0])) / det
        p = tuple(round(rep(c, [d1, d2, d3]), 6) + 0.0 for c in range(3))
        if dedans(p): som.add(p)
    som = sorted(som)
    fcs = []
    for n, d in plans:
        sur = [p for p in som if abs(sum(a * b for a, b in zip(n, p)) - d) < 1e-6]
        if len(sur) < 3: continue
        c = [sum(p[i] for p in sur) / len(sur) for i in range(3)]
        nn = [x / math.sqrt(sum(y * y for y in n)) for x in n]
        u = [sur[0][i] - c[i] for i in range(3)]; lu = math.sqrt(sum(x * x for x in u)); u = [x / lu for x in u]
        v = [nn[1] * u[2] - nn[2] * u[1], nn[2] * u[0] - nn[0] * u[2], nn[0] * u[1] - nn[1] * u[0]]
        sur.sort(key=lambda p: math.atan2(sum((p[i] - c[i]) * v[i] for i in range(3)), sum((p[i] - c[i]) * u[i] for i in range(3))))
        fcs.append((n, sur))
    ar = set()
    for n, sur in fcs:
        for i in range(len(sur)): ar.add(tuple(sorted([sur[i], sur[(i + 1) % len(sur)]])))
    return som, fcs, sorted(ar)

def pzb(id, titre, voisins, autres, pts, mediateurs, aide):
    som, fcs, ar = polyedre(voisins + autres)
    traits = [trait(a, b) for a, b in ar]
    ext = max(max(abs(x) for x in p) for p in som)
    # axes kx, ky, kz : en tirets à l'intérieur de la zone, en flèche au-dehors
    sortie = {}
    for i in range(3):
        e = [0, 0, 0]; e[i] = 1
        t = min(d / (n[i]) for n, d in [(n, sum(x * x for x in n) / 2) for n in voisins + autres] if n[i] > 1e-9)
        sortie[i] = t
        p = [0, 0, 0]; p[i] = t
        traits.append(trait([0, 0, 0], p, 'tiret'))
    fleches = []
    for i, nom in enumerate(['kx', 'ky', 'kz']):
        a = [0, 0, 0]; a[i] = sortie[i]; b = [0, 0, 0]; b[i] = sortie[i] + 0.45
        fleches.append(R4(a) + R4(b) + [nom])
    faces = [[[R4(p) for p in sur], 'pzb', 0.13] for n, sur in fcs]
    atomes = [['noeud'] + R4(n) + ['rr'] for n in voisins + autres] + [['noeud', 0, 0, 0, 'rr']]
    for n in mediateurs:   # segment origine-noeud et face portée par le plan médiateur, mis en couleur
        traits.append(trait([0, 0, 0], n, 'tiret2', 'med'))
        f = [sur for m, sur in fcs if tuple(m) == tuple(n)]
        if f: faces.append([[R4(p) for p in f[0]], 'mediateur', 0.45, 'med'])
    points = [R4(p) + [nom] for nom, p in pts]
    F.append({'id': id, 'titre': titre, 'chapitre': TD3,
              'especes': {'noeud': {'nom': 'Nœud du réseau réciproque', 'teinte': 'noeud', 'r': 0.07}},
              'atomes': atomes, 'traits': traits, 'faces': faces, 'fleches': fleches, 'points': points,
              'libre': LIBRE,
              'vues': [['x', 'kx', [1, 0, 0], [0, 0, 1]], ['y', 'ky', [0, 1, 0], [0, 0, 1]], ['z', 'kz', [0, 0, 1], [0, 1, 0]],
                       ['111', '[111]', [1, 1, 1], [0, 0, 1]], ['110', '[110]', [1, 1, 0], [0, 0, 1]]],
              'options': [['Nœuds du réseau réciproque', 'rr'], ['Plans médiateurs', 'med']], 'aide': aide,
              'controle': {'sommets': len(som), 'aretes': len(ar), 'faces': len(fcs)}})

perm = lambda v: sorted(set(itertools.permutations(v)))
signes = lambda v: sorted(set(tuple(s * x for s, x in zip(sg, p)) for p in perm(v) for sg in itertools.product((1, -1), repeat=3)))
# cfc direct : réseau réciproque cubique centré (maille 2/a) ; 8 premiers voisins (1,1,1)/a, 6 seconds (2,0,0)/a
pzb('ex3-4a', 'Exercice 3.4 · PZB du cfc', signes((1, 1, 1)), signes((2, 0, 0)),
    [('Γ', (0, 0, 0)), ('X', (0, 1, 0)), ('L', (.5, .5, .5)), ('K', (.75, .75, 0)), ('U', (.25, 1, .25)), ('W', (.5, 1, 0))],
    [(1, 1, 1), (0, 2, 0)],
    'Longueurs en 1/a, a étant l\'arête de la maille cfc directe. « Plans médiateurs » met en couleur une face « hexagonale » et une face « carrée ».')
# cubique centré direct : réseau réciproque cfc (maille 2/a) ; 12 premiers voisins (1,1,0)/a, 6 seconds (2,0,0)/a
pzb('ex3-4b', 'Exercice 3.4 · PZB du cubique centré', signes((1, 1, 0)), signes((2, 0, 0)),
    [('Γ', (0, 0, 0)), ('H', (0, 1, 0)), ('N', (.5, .5, 0)), ('P', (.5, .5, .5))],
    [(1, 1, 0), (2, 0, 0)],
    'Réseau direct cubique centré d\'arête a, dont le réseau réciproque est cfc. Longueurs en 1/a.')

# --- Exercice 4.3 : construction d'Ewald de l'annexe (réseau réciproque hexagonal, faisceau selon A*).
# Rayon du cercle et position de I relevés sur la figure du poly : R = 3,29 |A*|, I sur le cercle, centre sur l'axe du faisceau.
F.append({'id': 'ex4-3', 'titre': 'Exercice 4.3 · Construction d\'Ewald (annexe)', 'chapitre': TD4,
          'dyn': 'ewald', 'ewald': {'R': 3.29, 'cs': 0.53, 'tol': 0.03, 'rayon': 7.2, 'entoures': [[-3, 3], [0, -3]]},
          'especes': {'noeud': {'nom': 'Nœud', 'teinte': 'noeud', 'r': 0.11}, 'allume': {'nom': 'Nœud sur la sphère', 'teinte': 'allume', 'r': 0.17}, 'noeud2': {'nom': 'Nœud', 'teinte': 'noeud2', 'r': 0.07},
                      'origine': {'nom': 'I', 'teinte': 'carbone', 'r': 0.12}},
          'atomes': [], 'traits': [],
          'libre': [[0.18, -0.78, 0.6], [0, 0, 1]],
          'vues': [['poly', 'Comme le poly', [0, 0, 1], [0, 1, 0]]], 'vue0': 'poly',
          'options': [['Animation 3D', 'a3d']],
          'aide': 'La vue de départ reprend l\'annexe. « Animation 3D » montre la sphère et les plans de nœuds voisins ; le curseur fait tourner le cristal autour de l\'axe c* passant par I, et les nœuds qui touchent la sphère s\'allument.'})

for f in F:
    if 'controle' in f: print(f['id'], f.pop('controle'))
open(os.path.join(ICI, '..', 'figures.js'), 'w').write(
    '/* Fichier produit par tools/build_figures.py : ne pas modifier à la main. */\nwindow.TD3D_FIGURES=' + json.dumps(F, ensure_ascii=False, separators=(',', ':')) + ';\n')
print(len(F), 'figures')
