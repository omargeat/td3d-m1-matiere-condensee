"""Figures du poly de TD M1 redessinées au trait, à l'identique des originaux (ref_<id>.png : image d'origine rendue à 3x).
Usage : python3 m1figs.py [id ...] -> vec_<id>.pdf ; cmp_<id>.png : original | redessin | superposition (rouge : original seul)."""
import sys, os, json, subprocess, itertools, numpy as np
from matplotlib.font_manager import FontProperties as FP
from geo import Fig, TIRETS, POINTILLE, cercles, compare, recale_seg, ICI
SERIF = FP(family='Liberation Serif'); SERIF_I = FP(family='Liberation Serif', style='italic'); SANS = FP(family='Liberation Sans')
SITE = os.environ.get('SITE_M1', os.path.dirname(os.path.dirname(os.path.dirname(ICI))))
def site():
    js = ("const vm=require('vm'),fs=require('fs');const c={window:{}};vm.createContext(c);"
          "vm.runInContext(fs.readFileSync(process.argv[1],'utf8'),c);console.log(JSON.stringify(c.window.TD3D_FIGURES));")
    return {f['id']: f for f in json.loads(subprocess.run(['node', '-e', js, SITE + '/figures.js'], capture_output=True, text=True, check=True).stdout)}
FIGS = {}
def fig(f): FIGS[f.__name__] = f; return f

def affine(c):
    """Projection affine site -> image (px à 3x) ajustée sur des points repérés (px à 4x)."""
    P = np.array([np.r_[p, 1] for p, _ in c], float); S = np.array([s for _, s in c], float) * .75
    X, *_ = np.linalg.lstsq(P, S, rcond=None); M = X[:3].T; o = X[3]
    r1, r2 = M[0], -M[1]; n = np.cross(r1, r2); n /= np.linalg.norm(n)
    return (lambda p: M @ np.asarray(p, float) + o), n

def affine_traits(nom, corr, aretes_de):
    """Affine ajustée sur les points repérés, puis affinée pour que les arêtes vues tombent sur les traits de l'original."""
    import cv2
    from scipy.optimize import minimize
    from geo import ref
    g = cv2.GaussianBlur(ref(nom).astype(np.float32), (5, 5), 1.5); H, W = g.shape
    P = np.array([np.r_[p, 1] for p, _ in corr], float); S0 = np.array([s for _, s in corr], float) * .75
    X0, *_ = np.linalg.lstsq(P, S0, rcond=None)
    def projo(x):
        X = x.reshape(4, 2); M = X[:3].T; r1, r2 = M[0], -M[1]; n = np.cross(r1, r2); n /= np.linalg.norm(n); return X, n
    def cout(x):
        X, n = projo(x); s = 0; k = 0
        for a, b in aretes_de(n):
            A_ = np.r_[a, 1] @ X; B_ = np.r_[b, 1] @ X; t = np.linspace(.08, .92, 25)[:, None]; q = A_ + t * (B_ - A_)
            v = cv2.remap(g, np.clip(q[:, 0], 0, W - 1).astype(np.float32)[None], np.clip(q[:, 1], 0, H - 1).astype(np.float32)[None], cv2.INTER_LINEAR)[0]
            s += v.sum(); k += len(v)
        return s / k + .6 * np.abs(P @ x.reshape(4, 2) - S0).mean()
    r = minimize(cout, X0.ravel(), method='Powell', options={'maxiter': 6000, 'xtol': .01, 'ftol': .01})
    X, n = projo(r.x); return (lambda p: np.r_[np.asarray(p, float), 1] @ X), n

def pzb(nom, sid, corr, axes, etiq, lw=3.4):
    """PZB : arêtes vues (faces tournées vers l'observateur), axes en tirets dans la zone et en flèches au-dehors, points, étiquettes."""
    F = Fig(nom); S = site()[sid]
    faces = [np.array(f[0], float) for f in S['faces'] if f[1] == 'pzb']
    def aretes_vues(n, marge=0):
        ar = {}
        for f in faces:
            c = f.mean(0); v = c @ n > marge * np.linalg.norm(c)
            for i in range(len(f)):
                k = tuple(sorted([tuple(np.round(f[i], 4)), tuple(np.round(f[(i + 1) % len(f)], 4))])); ar[k] = ar.get(k, False) or v
        return [k for k, v in ar.items() if v]
    pr, n = affine_traits(nom, corr, aretes_vues)
    from geo import recale
    from geo import present
    E = aretes_vues(n, .15); P = {}                                   # arêtes sûrement vues
    for a, b in E: P[a] = pr(a); P[b] = pr(b)
    P = recale(nom, P, E, pas=(-4, -3, -2, -1, 0, 1, 2, 3, 4), tours=24)       # chaque sommet sur les traits de l'original (le dessin n'est pas une projection exacte)
    douteuses = [e for e in aretes_vues(n, -.3) if e not in E]       # faces presque de profil : on garde l'arête si elle est tracée sur l'original
    for a, b in douteuses:
        A_, B_ = P.get(a, pr(a)), P.get(b, pr(b)); A2, B2 = recale_seg(nom, A_, B_, 0, 0, amp=18)
        if present(nom, A2, B2) > .75: E.append((a, b)); P.setdefault(a, A2); P.setdefault(b, B2)
    P = recale(nom, P, E, pas=(-4, -3, -2, -1, 0, 1, 2, 3, 4), tours=24)
    for a, b in E: F.trait(P[a], P[b], lw)
    pr0 = pr
    C = {tuple(np.round(np.array(p, float), 4)): np.array(q, float) * .75 for p, q in corr}   # points repérés sur le dessin (Γ, N...)
    def pr(p, P=P, pr0=pr0):
        k = tuple(np.round(np.array(p, float), 4)); return P[k] if k in P else C[k] if k in C else pr0(p)
    for (p_in, q_tip, tiret_jusqua) in axes:          # axe : origine, pointe (px 3x), point de sortie de la zone (site)
        G = pr((0, 0, 0)); S_ = pr(tiret_jusqua); Tp = np.array(q_tip, float) * .75
        F.trait(G, S_, 4.6, (0, (3.4, 2.1)))
        u = (Tp - S_) / np.linalg.norm(Tp - S_); F.trait(S_, Tp - u * 14, 4.6, cap="butt")
        F.ax.add_patch(__import__('matplotlib').patches.Polygon([Tp, Tp - u * 22 + np.array([-u[1], u[0]]) * 7, Tp - u * 22 - np.array([-u[1], u[0]]) * 7], fc='black', ec='black', lw=.5, zorder=4))
    for p in [x[:3] for x in S['points']] + [a[2] for a in axes]:
        F.atome(pr(p), 4.2, 'blanc', 1.9, z=6)
    for (x, y), t, size, it in etiq:
        if it:   # k_x : k italique, indice droit
            F.ax.text(x * .75, y * .75, 'k', fontproperties=SERIF_I, fontsize=size, ha='left', va='baseline', zorder=9)
            F.ax.text(x * .75 + size * 1.55, y * .75 + size * .5, t, fontproperties=SERIF, fontsize=size * .7, ha='left', va='baseline', zorder=9)
        else: F.ax.text(x * .75, y * .75, t, fontproperties=SERIF, fontsize=size, ha='center', va='baseline', zorder=9)
    return F

@fig
def pzb_a():
    corr = [((0,0,0),(433,492)), ((0,1,0),(739,491)), ((.5,.5,.5),(519,361)), ((.75,.75,0),(558,543)), ((.25,1,.25),(708,442)),
            ((.5,1,0),(674,530)), ((0,0,1),(430,159)), ((1,0,0),(284,543))]
    axes = [((0,0,0), (906, 492), (0, 1, 0)), ((0,0,0), (433, 28), (0, 0, 1)), ((0,0,0), (208, 578), (1, 0, 0))]
    et = [((403, 485), 'Γ', 13, 0), ((519, 343), 'L', 13, 0), ((672, 450), 'U', 13, 0), ((742, 470), 'X', 13, 0), ((566, 612), 'K', 13, 0), ((648, 588), 'W', 13, 0),
          ((198, 536), 'x', 14, 1), ((468, 70), 'z', 14, 1), ((852, 456), 'y', 14, 1)]
    return pzb('pzb_a', 'ex3-4a', corr, axes, et)

@fig
def pzb_b():
    corr = [((0,0,0),(344,429)), ((0,1,0),(681,426)), ((0,0,1),(347,129)), ((1,0,0),(157,507)), ((.5,.5,.5),(408,274)), ((.5,.5,0),(419,467)),
            ((0,0,-1),(393,780)), ((.5,.5,-.5),(427,660)), ((-.5,.5,-.5),(667,560))]
    axes = [((0,0,0), (800, 429), (0, 1, 0)), ((0,0,0), (350, 18), (0, 0, 1)), ((0,0,0), (62, 548), (1, 0, 0))]
    et = [((320, 425), 'Γ', 13, 0), ((440, 285), 'P', 13, 0), ((420, 530), 'N', 13, 0), ((710, 490), 'H', 13, 0),
          ((40, 560), 'x', 14, 1), ((378, 60), 'z', 14, 1), ((745, 390), 'y', 14, 1)]
    return pzb('pzb_b', 'ex3-4b', corr, axes, et)

@fig
def graphite():
    """Graphite (ex. 2.1), même dessin que l'exercice 13 du TD de L2."""
    from geo import trace
    F = Fig('graphite'); dd = cercles('graphite', 9, 20, p2=14); ids = list(range(38)) + [39]; d = {i: dd[i, :2] for i in ids}
    vert, bleu, brun, violet = '#55b04a', '#3a8ee0', '#a04400', '#5e2198'
    for a, b in [(11, 34), (27, 10), (18, 9), (22, 24), (7, 20)]:
        F.trait(*recale_seg('graphite', d[a], d[b], 13, 13, amp=3), 3.4, (0, (4.4, 2.7)), c=vert, z=1)
    L = [(ids[i], ids[j]) for i, j in trace('graphite', [d[i] for i in ids], [13] * len(ids), 35, 100, .7, encre=215)]
    L = [e for e in L if set(e) != {12, 6}] + [(35, 6)]          # (12, 6) : c'est le tireté vertical ; (35, 6) : liaison pâle oubliée par le relevé
    for i, j in L: F.trait(*recale_seg('graphite', d[i], d[j], 13, 13, amp=3), 2.6, c=bleu, z=2)
    for i in ids: F.sphere(d[i], 13.8, '#000018', '#1c1cf0', ec='black', lw=1.3)
    F.fleche((433, 97), (433, 278), 3, ms=8, c=brun, deux=True); F.fleche((422, 324), (495, 318), 3, ms=8, c=brun, deux=True)
    gras = FP(family='DejaVu Sans', weight='bold')
    F.ax.text(513, 170, '335 pm', fontproperties=gras, fontsize=11.5, color=violet, ha='center', va='center', zorder=9)
    F.ax.text(522, 352, '142 pm', fontproperties=gras, fontsize=11.5, color=violet, ha='center', va='center', zorder=9)
    print(' liaisons', len(L))
    return F

@fig
def miller():
    """Ex. 1.3, 5° : les six cubes (plans grisés), d'après les faces du site, mêmes couleurs que l'original (opacité 1/2)."""
    import cv2
    from scipy.optimize import minimize
    from geo import ref
    from matplotlib.patches import Polygon
    F = Fig('miller'); S = site()['ex1-3']
    rgb = cv2.imread(os.path.join(ICI, 'ref_miller.png'))[:, :, ::-1].astype(int)
    noir = cv2.GaussianBlur(((rgb.max(2) < 110)).astype(np.float32) * 255, (5, 5), 1.2); H, W = noir.shape
    O0 = [(199, 222), (521, 217), (770, 218), (186, 460), (493, 455), (770, 458)]
    cube = [(tuple(t[0:3]), tuple(t[3:6])) for t in S['traits'] if t[6] == 'maille']
    sans_o = [e for e in cube if (0, 0, 0) not in e]                     # arêtes partant de O : les flèches a, b, c
    def proj(x, k): a, b, c = x[0:2], x[2:4], x[4:6]; o = x[6 + 2 * k: 8 + 2 * k]; return lambda p: o + p[0] * np.array(a) + p[1] * np.array(b) + p[2] * np.array(c)
    def cout(x):
        s_ = 0; n_ = 0
        for k in range(6):
            pr = proj(x, k)
            for p, q in sans_o:
                A_, B_ = pr(p), pr(q); t = np.linspace(.1, .9, 20)[:, None]; P = A_ + t * (B_ - A_)
                v = cv2.remap(noir, np.clip(P[:, 0], 0, W - 1).astype(np.float32)[None], np.clip(P[:, 1], 0, H - 1).astype(np.float32)[None], cv2.INTER_LINEAR)[0]
                s_ -= v.sum(); n_ += len(v)
        return s_ / n_
    x0 = np.r_[-52, 48, 114, 0, 0, -127, np.ravel(O0)].astype(float)
    x = minimize(cout, x0, method='Powell', options={'maxiter': 20000, 'xtol': .05, 'ftol': 1e-4}).x
    bleu = '#333399'; coul = {'plan-bleu': '#bbdfe3', 'plan-vert': '#00ff00', 'plan-jaune': '#ffff00', 'plan-rose': '#ff00ff'}
    for k in range(6):
        pr = proj(x, k); ck = 'c%d' % (k + 1)
        for f in S['fleches']:      # flèches a, b, c (chevron ouvert), sous les plans
            A_, B_ = pr(f[0:3]), pr(np.array(f[3:6]) * .93); u = (B_ - A_) / np.linalg.norm(B_ - A_); nn = np.array([-u[1], u[0]])
            F.trait(A_, B_ - u * 2, 7.5, c=bleu, z=2, cap='butt')
            F.poly([B_ - u * 18 + nn * 14, B_, B_ - u * 18 - nn * 14], 7.5, c=bleu, z=2)
        for f in S['faces']:
            if f[3] != ck: continue
            P = [pr(p) for p in f[0]]
            F.ax.add_patch(Polygon(P, closed=True, fc=coul[f[1]], ec='none', alpha=.5, zorder=3))
            F.ax.add_patch(Polygon(P, closed=True, fc='none', ec=tuple(.62 * np.array(__import__('matplotlib').colors.to_rgb(coul[f[1]]))), lw=F.L(2.2), alpha=.8, zorder=3.1))
        for p, q in sans_o:          # arêtes : face avant (a = 1) en trait épais, les autres en trait fin, comme l'original
            avant = p[0] == 1 and q[0] == 1
            F.trait(pr(p), pr(q), 2.7 if avant else 1.6, c='black' if avant else '#3c3c3c', z=4)
    from geo import BOOK
    g = BOOK
    for (px, py), t, (f0, f1) in [((180, 88), 'c', ((160, 42), (225, 42))), ((356, 262), 'b', ((333, 212), (398, 212))), ((110, 298), 'a', ((82, 258), (147, 258)))]:
        fp = g.copy(); fp.set_size(19); F.ax.text(px, py, t, fontproperties=fp, color=bleu, ha='center', va='baseline', zorder=9)
        F.trait(f0, f1, 4.2, c=bleu, z=9); u = np.subtract(f1, f0) / np.linalg.norm(np.subtract(f1, f0))
        F.poly([np.array(f1) - u * 13 + [0, -9], f1, np.array(f1) - u * 13 + [0, 9]], 4.2, c=bleu, z=9)
    return F

@fig
def bloch():
    """Encadré « Théorème de Bloch » (p. 7), retapé : texte en Arial, formules en Computer Modern, mêmes lignes et même cadre."""
    import matplotlib, re
    matplotlib.rcParams['mathtext.fontset'] = 'cm'
    F = Fig('bloch'); ax = F.ax; fig = F.fig
    ax.add_patch(matplotlib.patches.Rectangle((56, 30), 1317, 464, fc='none', ec='#aaaaaa', lw=F.L(2.2), zorder=1))
    sans, gras = FP(family='Liberation Sans', size=9.15), FP(family='Liberation Sans', weight='bold', size=9.15)
    r = fig.canvas.get_renderer()
    def mots(toks):
        out = []
        for t, k in toks:
            if k == 'm': out.append([t, k, False])
            else:
                for i, w in enumerate(re.split(r'( )', t)):
                    if w == ' ': out.append([None, 'esp', None])
                    elif w: out.append([w, k, False])
        return out
    def ligne(y, x0, toks, x1=None, msize=10.7):
        items = mots(toks); W_ = []
        for it in items:
            if it[1] == 'esp': W_.append(None); continue
            fp = (gras if it[1] == 'b' else sans).copy() if it[1] != 'm' else FP(size=msize)
            tx = ax.text(0, 0, it[0], fontproperties=fp); fig.canvas.draw(); bb = tx.get_window_extent(r); tx.remove()
            W_.append(bb.width * F.w / fig.bbox.width)
        esp = ax.text(0, 0, 'a b', fontproperties=sans); fig.canvas.draw(); w2 = esp.get_window_extent(r).width; esp.remove()
        esp = ax.text(0, 0, 'ab', fontproperties=sans); fig.canvas.draw(); w1 = esp.get_window_extent(r).width; esp.remove()
        e = (w2 - w1) * F.w / fig.bbox.width; n_esp = sum(1 for w in W_ if w is None)
        if x1 is not None and n_esp: e = (x1 - x0 - sum(w for w in W_ if w is not None)) / n_esp     # ligne justifiée
        x = x0
        for it, w in zip(items, W_):
            if w is None: x += e; continue
            fp = (gras if it[1] == 'b' else sans) if it[1] != 'm' else FP(size=msize)
            ax.text(x, y, it[0], fontproperties=fp, ha='left', va='baseline', zorder=9); x += w
    ligne(94, 86, [('Théorème de Bloch', 'b'), (' — Soit ', 's'), ('$V(x)$', 'm'), (' un potentiel de périodicité ', 's'), ('$x_0$', 'm'), (', c.-à-d. tel que', 's')], 1341)
    ligne(141, 93, [('$V(x+x_0)=V(x)$', 'm')])
    ligne(203, 86, [('Alors, il existe une base de solution de l\'équation de Schrödinger de la forme :', 's')])
    ligne(268, 579, [(r'$\psi(x)=e^{ikx}\cdot u_{\vec{k}}(x)$', 'm')], msize=11.5)
    ligne(338, 88, [('où ', 's'), (r'$u_{\vec{k}}(x)$', 'm'), (' est une fonction de période ', 's'), ('$x_0$', 'm'), (', c\'est-à-dire ', 's'), (r'$u_{\vec{k}}(x+x_0)=u_{\vec{k}}(x)$', 'm'),
                   (' et l\'indice ', 's'), (r'$\vec{k}$', 'm'), (' permet de', 's')], 1341)
    ligne(391, 88, [('différencier les différents états propres correspondants à une même énergie ', 's'), ('$E_k$', 'm')])
    ligne(452, 88, [('Ces fonctions d\'onde sont appelées les fonctions d\'ondes de Bloch.', 's')])
    return F

@fig
def ewald():
    """Annexe 1 (p. 10) : construction d'Ewald. Les mesures à la règle se font sur cette figure : chaque étoile, le cercle,
    les nœuds entourés et les flèches gardent exactement leur position d'origine (relevée sur l'image, à 1/3 de point près)."""
    import cv2, matplotlib
    from matplotlib.patches import Polygon, Circle
    F = Fig('ewald'); ax = F.ax
    g = cv2.imread(os.path.join(ICI, 'ref_ewald.png'))[:, :, ::-1].astype(int); H, W, _ = g.shape
    bleu_m = (g[:, :, 2] - g[:, :, 0] > 40) & (g[:, :, 2] > 120)
    n, lab, st, cen = cv2.connectedComponentsWithStats(bleu_m.astype(np.uint8), 8)
    E = np.array([cen[i] for i in range(1, n) if 150 < st[i][4] < 900 and 15 < st[i][2] < 40 and 15 < st[i][3] < 40])
    R_ = json.load(open(os.path.join(ICI, 'ewald_reseau.json'))); A, B, o = map(np.array, (R_['A'], R_['B'], R_['o']))
    # cercle d'Ewald : pixels bleus du gros morceau, hors étoiles
    k = max(range(1, n), key=lambda i: st[i][4]); ys, xs = np.nonzero(lab == k); P = np.c_[xs, ys].astype(float)
    grille = np.array([o + i * A + j * B for i, j in R_['pts']])
    loin = np.min(np.linalg.norm(P[:, None] - grille[None], axis=2), 1) > 15; P = P[loin]
    M_ = np.c_[2 * P, np.ones(len(P))]; sol, *_ = np.linalg.lstsq(M_, (P ** 2).sum(1), rcond=None); C = sol[:2]; R = np.sqrt(sol[2] + C @ C)
    d = np.abs(np.linalg.norm(P - C, axis=1) - R); C2 = P[d > 6]     # le reste : les deux petits cercles autour des nœuds entourés
    etoiles = []
    for p in grille:
        dd = np.linalg.norm(E - p, axis=1) if len(E) else np.array([99])
        if dd.min() < 7: etoiles.append(E[dd.argmin()]); continue
        x0, y0 = int(p[0]), int(p[1]); win = bleu_m[y0 - 12:y0 + 13, x0 - 12:x0 + 13].copy()
        yy, xx = np.mgrid[y0 - 12:y0 + 13, x0 - 12:x0 + 13]; hors = (np.abs(np.hypot(xx - C[0], yy - C[1]) - R) > 3.5) & (np.hypot(xx - p[0], yy - p[1]) < 12)
        m = win & hors; etoiles.append(np.array([xx[m].mean(), yy[m].mean()]) if m.sum() > 40 else p)
    bleu = '#4f81bd'
    def etoile(c, r=11.6, ri=4.7):
        pts = [c + (r if i % 2 == 0 else ri) * np.array([np.sin(np.pi * i / 5), -np.cos(np.pi * i / 5)]) for i in range(10)]
        ax.add_patch(Polygon(pts, closed=True, fc=bleu, ec=bleu, lw=F.L(.8), zorder=3))
    for c in etoiles: etoile(np.asarray(c, float) + [0, 1.2])        # centre du dessin de l'étoile (le centroïde est un peu au-dessus)
    ax.add_patch(Circle(C, R, fc='none', ec=bleu, lw=F.L(2.4), zorder=2))
    # petits cercles : un par nœud entouré (pixels restants groupés par nœud)
    for p in grille:
        q = C2[np.linalg.norm(C2 - p, axis=1) < 26]
        if len(q) > 40:
            r0 = np.median(np.linalg.norm(q - p, axis=1)); ax.add_patch(Circle(p + [0, 1.2], r0, fc='none', ec=bleu, lw=F.L(2), zorder=2))
    # faisceau incident (flèche bleue)
    F.trait((46, 372.5), (356, 372.5), 2.6, c=bleu, z=2, cap='butt'); ax.add_patch(Polygon([(368, 372.5), (350, 365.5), (350, 379.5)], closed=True, fc=bleu, ec=bleu, zorder=2))
    # A* et B* depuis I
    I = grille[np.argmin(np.linalg.norm(grille - (1140, 414), axis=1))] + [0, 1.2]
    F.fleche(I, I + A - [3, 0], 2.6, ms=7); Bh = I + (A - B) * np.array([1, 1]); Bh = I + np.array([B[0], -B[1]]) * .92 if False else I + (np.array([1177, 350]) - I)
    F.fleche(I, Bh, 2.6, ms=7)
    tm = FP(family='Liberation Serif'); ti = FP(family='Liberation Serif', style='italic')
    def t(p, s, size, fp=tm, **k): ax.text(p[0], p[1], s, fontproperties=fp, fontsize=size, ha=k.get('ha', 'left'), va='baseline', zorder=9)
    def tl(x0, x1, y, s_, fp=tm):
        """Texte calé sur la largeur relevée sur l'original (x0 -> x1)."""
        tx = ax.text(0, 0, s_, fontproperties=fp, fontsize=12); F.fig.canvas.draw(); w = tx.get_window_extent(F.fig.canvas.get_renderer()).width * F.w / F.fig.bbox.width; tx.remove()
        ax.text(x0, y, s_, fontproperties=fp, fontsize=12 * (x1 - x0) / w, ha='left', va='baseline', zorder=9)
    tl(65, 357, 287, 'Direction du faisceau'); tl(156, 253, 323, 'incident')
    t((1145, 456), 'I', 11); t((1229, 457), 'A', 10.5, ti); t((1252, 451), '*', 8); t((1195, 334), 'B', 10.5, ti); t((1221, 329), '*', 8)
    F.fleche((1229, 418), (1262, 418), 1.3, ms=4); F.fleche((1195, 296), (1228, 296), 1.3, ms=4)
    tl(139, 620, 1003, 'Echelle : 1cm représente 0,4 Å'); t((624, 993), '-1', 8.6)
    print(' étoiles', len(etoiles), 'cercle', C.round(1), round(R, 1))
    return F

if __name__ == '__main__':
    for fid in sys.argv[1:] or FIGS:
        F = FIGS[fid](); F.sauve(f'vec_{fid}.pdf'); compare(fid, f'vec_{fid}.pdf', f'cmp_{fid}.png'); print(fid)
