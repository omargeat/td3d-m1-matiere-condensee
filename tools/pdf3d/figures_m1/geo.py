"""Outils communs pour redessiner au trait les figures du fascicule de TD.
Coordonnées : pixels de l'image de référence ref_<id>.png (recadrage à 3x du cadre de la figure, y vers le bas).
Chaque figure devient une page PDF vectorielle de la taille exacte du cadre (1 point = 3 pixels)."""
import numpy as np, cv2, matplotlib, os, itertools
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, FancyArrowPatch, Wedge
from matplotlib.font_manager import FontProperties, fontManager
plt.rcParams.update({'pdf.fonttype': 42, 'mathtext.fontset': 'stix', 'hatch.linewidth': 1.0, 'lines.scale_dashes': False})
ICI = os.path.dirname(os.path.abspath(__file__))
for f in ('Demi', 'Light'): fontManager.addfont(os.path.join(ICI, f'fonts/URWBookmanTT-{f}.ttf'))
BOOK = FontProperties(fname=os.path.join(ICI, 'fonts/URWBookmanTT-Demi.ttf'))
TIRETS = (0, (4.5, 3)); POINTILLE = (0, (1, .67))
K = 3.0

def ref(fid): return cv2.imread(os.path.join(ICI, f'ref_{fid}.png'), cv2.IMREAD_GRAYSCALE)

def cercles(fid, rmin, rmax, p2=18, dmin=None):
    g = cv2.GaussianBlur(ref(fid), (5, 5), 1.2)
    c = cv2.HoughCircles(g, cv2.HOUGH_GRADIENT, 1, dmin or rmin * 1.5, param1=120, param2=p2, minRadius=rmin, maxRadius=rmax)
    return np.zeros((0, 3)) if c is None else c[0]

def ajuste(P3, M, o, det, tol=12, it=6):
    """Affine 3D -> image affinée sur les centres d'atomes détectés (plus proche voisin, moindres carrés)."""
    P3 = np.asarray(P3, float); det = np.asarray(det)[:, :2]
    for _ in range(it):
        p = P3 @ M.T + o; d = np.linalg.norm(p[:, None] - det[None], axis=2); j = d.argmin(1); ok = d[np.arange(len(p)), j] < tol
        if ok.sum() < 5: break
        A = np.c_[P3[ok], np.ones(ok.sum())]; X, *_ = np.linalg.lstsq(A, det[j[ok]], rcond=None); M, o = X[:3].T, X[3]
    p = P3 @ M.T + o; d = np.linalg.norm(p[:, None] - det[None], axis=2).min(1)
    return M, o, d

class Fig:
    def __init__(self, fid):
        self.fid = fid; self.h, self.w = ref(fid).shape
        self.fig = plt.figure(figsize=(self.w / K / 72, self.h / K / 72)); self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.set_xlim(-.5, self.w - .5); self.ax.set_ylim(self.h - .5, -.5); self.ax.axis('off')
    def L(self, px): return px / K                         # épaisseur en points pour une épaisseur mesurée en pixels
    def trait(self, a, b, lw, ls='-', c='black', z=2, cap='round'):
        self.ax.plot([a[0], b[0]], [a[1], b[1]], color=c, lw=self.L(lw), ls=ls, solid_capstyle=cap, dash_capstyle='butt', zorder=z)
    def poly(self, pts, lw, ls='-', c='black', z=2, ferme=False):
        pts = list(pts) + ([pts[0]] if ferme else []); x, y = zip(*pts)
        self.ax.plot(x, y, color=c, lw=self.L(lw), ls=ls, solid_capstyle='round', solid_joinstyle='round', dash_capstyle='butt', zorder=z)
    def atome(self, p, r, style, lw=3, z=5):
        self.__dict__.setdefault('atomes', []).append((np.asarray(p, float), r))
        ax = self.ax; e = self.L(lw)
        if style == 'noir': ax.add_patch(Circle(p, r, fc='black', ec='black', lw=e, zorder=z))
        elif style == 'blanc': ax.add_patch(Circle(p, r, fc='white', ec='black', lw=e, zorder=z))
        elif style == 'gris': ax.add_patch(Circle(p, r, fc='#8c8c8c', ec='black', lw=e, zorder=z))
        else:
            ax.add_patch(Circle(p, r, fc='white', ec='none', zorder=z))
            clip = Circle(p, r, transform=ax.transData)
            if style in ('points', 'points_fins'):          # cercle pointillé (petits points en quinconce)
                s = r * (.46 if style == 'points' else .3); pts = [(i * s + (j % 2) * s / 2, j * s * .87) for i in range(-4, 5) for j in range(-4, 5)]
                for dx, dy in pts:
                    if dx * dx + dy * dy < (r * .68) ** 2: ax.add_patch(Circle((p[0] + dx, p[1] + dy), r * .1, fc='black', ec='none', zorder=z + .1))
            elif style in ('bandes', 'hachures'):            # bandes obliques (Ti : larges et peu inclinées, Fe : fines à 45°)
                ang, per, f = (np.radians(40), r * .6, .5) if style == 'bandes' else (np.radians(45), r * .34, .35)
                u = np.array([np.cos(ang), np.sin(ang)]); v = np.array([-u[1], u[0]])
                for i in range(-6, 7):
                    c0 = np.array(p) + v * (i * per); a_, b_ = c0 - 2 * r * u, c0 + 2 * r * u
                    l, = ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color='black', lw=self.L(per * f), solid_capstyle='butt', zorder=z + .1); l.set_clip_path(clip)
            elif style == 'grille':                          # disque noir quadrillé de blanc (Cu)
                ax.add_patch(Circle(p, r, fc='black', ec='none', zorder=z + .05))
                for i in (-.5, 0, .5):
                    for dx, dy in (((i, -1), (i, 1)), ((-1, i), (1, i))):
                        pass
                for i in np.linspace(-.66, .66, 5)[1:-1]:
                    for a_, b_ in (((p[0] + i * r, p[1] - r), (p[0] + i * r, p[1] + r)), ((p[0] - r, p[1] + i * r), (p[0] + r, p[1] + i * r))):
                        l, = ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color='white', lw=self.L(r * .16), zorder=z + .1); l.set_clip_path(clip)
            elif style == 'croix':                           # cercle barré d'une croix (Nb)
                for a_, b_ in (((p[0], p[1] - r), (p[0], p[1] + r)), ((p[0] - r, p[1]), (p[0] + r, p[1]))):
                    ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color='black', lw=e, zorder=z + .1)
            elif style == 'ombre':                           # sphère blanche ombrée en bas à droite (S)
                ax.add_patch(Circle((p[0] + r * .32, p[1] + r * .32), r * .3, fc='#9a9a9a', ec='none', zorder=z + .1, alpha=.8))
            ax.add_patch(Circle(p, r, fc='none', ec='black', lw=e, zorder=z + .2))
    def ellipse(self, p, rx, ry, z=5):
        from matplotlib.patches import Ellipse
        self.ax.add_patch(Ellipse(p, 2 * rx, 2 * ry, fc='black', ec='none', zorder=z))
    def sphere(self, p, r, c0, c1, z=5, n=14, ec=None, lw=0):
        """Sphère ombrée vectorielle : disques concentriques décalés vers le reflet (haut gauche)."""
        c0, c1 = np.array(matplotlib.colors.to_rgb(c0)), np.array(matplotlib.colors.to_rgb(c1))
        for i in range(n):
            t = i / (n - 1); rr = r * (1 - .85 * t); off = r * .35 * t
            self.ax.add_patch(Circle((p[0] - off, p[1] - off), rr, fc=c0 * (1 - t) + c1 * t, ec='none', zorder=z + i * .001))
        if ec: self.ax.add_patch(Circle(p, r, fc='none', ec=ec, lw=self.L(lw), zorder=z + .02))
    def texte(self, p, t, size, font=None, c='black', ha='center', va='center', z=9, **k):
        self.ax.text(p[0], p[1], t, fontsize=size, fontproperties=font.copy() if font else None, color=c, ha=ha, va=va, zorder=z, **k) if font else \
            self.ax.text(p[0], p[1], t, fontsize=size, color=c, ha=ha, va=va, zorder=z, **k)
    def txt(self, p, t, size, font=BOOK, **k):
        fp = font.copy(); fp.set_size(size); self.ax.text(p[0], p[1], t, fontproperties=fp, ha=k.pop('ha', 'center'), va=k.pop('va', 'center_baseline'), zorder=9, **k)
    def fleche(self, a, b, lw, ms=10, style='-|>', c='black', z=4, deux=False):
        st = ('<|-|>' if deux else style)
        self.ax.add_patch(FancyArrowPatch(a, b, arrowstyle=st, mutation_scale=ms, lw=self.L(lw), color=c, shrinkA=0, shrinkB=0, zorder=z, joinstyle='miter'))
    def etiq(self, pref, t, size, font=BOOK):
        """Étiquette d'atome placée automatiquement à côté de l'atome le plus proche de pref, là où elle ne recouvre
        ni trait ni atome (placement fait à l'enregistrement)."""
        self.__dict__.setdefault('etiqs', []).append((np.asarray(pref, float), t, size, font))
    def _placer(self):
        import io
        E = self.__dict__.get('etiqs', [])
        if not E: return
        dpi = 72 * K; buf = io.BytesIO(); self.fig.savefig(buf, format='png', dpi=dpi, facecolor='white'); buf.seek(0)
        im = cv2.imdecode(np.frombuffer(buf.getvalue(), np.uint8), cv2.IMREAD_UNCHANGED)
        encre = im[:, :, :3].min(axis=2) < 200
        encre = cv2.resize(encre.astype(np.uint8), (self.w, self.h), interpolation=cv2.INTER_NEAREST) > 0
        encre = cv2.dilate(encre.astype(np.uint8), np.ones((5, 5), np.uint8)) > 0
        R = self.fig.canvas.get_renderer() if hasattr(self.fig.canvas, 'get_renderer') else None
        for pref, t, size, font in E:
            fp = font.copy(); fp.set_size(size)
            tx = self.ax.text(0, 0, t, fontproperties=fp); self.fig.canvas.draw(); bb = tx.get_window_extent(); tx.remove()
            sx = self.w / self.fig.bbox.width; hw, hh = bb.width * sx / 2 + 1, bb.height * sx / 2 + 1
            c, r = min(self.atomes, key=lambda a: np.linalg.norm(a[0] - pref))
            best = None
            for ang in np.radians(np.arange(0, 360, 10)):
                u = np.array([np.cos(ang), np.sin(ang)])
                for extra in (2, 5, 9, 14, 20):
                    q = c + u * (r + extra + abs(u[0]) * hw + abs(u[1]) * hh)
                    x0, x1, y0, y1 = int(q[0] - hw), int(q[0] + hw), int(q[1] - hh), int(q[1] + hh)
                    if x0 < 1 or y0 < 1 or x1 >= self.w - 1 or y1 >= self.h - 1: continue
                    s = encre[y0:y1, x0:x1].sum() * 10 + np.linalg.norm(q - pref) * .3 + extra * .5
                    if best is None or s < best[0]: best = (s, q, (x0, x1, y0, y1))
            s, q, (x0, x1, y0, y1) = best
            self.ax.text(q[0], q[1], t, fontproperties=fp, ha='center', va='center', zorder=9)
            encre[y0:y1, x0:x1] = True
    def sauve(self, chemin):
        self._placer()
        self.fig.savefig(chemin, transparent=True); plt.close(self.fig)

def compare(fid, pdf, out):
    """Superposition : original en rouge, redessin en bleu (noir = les deux)."""
    import pymupdf
    d = pymupdf.open(pdf); pm = d[0].get_pixmap(matrix=pymupdf.Matrix(K, K), alpha=False)
    m = np.frombuffer(pm.samples, np.uint8).reshape(pm.h, pm.w, 3)[:, :, 0]; r = ref(fid)
    m = cv2.resize(m, (r.shape[1], r.shape[0]))
    o = np.dstack([m, np.minimum(r, m) * 0 + r, r]); o = np.dstack([r, m, m])   # R=ref, G=B=moi : ref seul -> cyan, moi seul -> rouge
    o = np.dstack([m, r, r])
    cv2.imwrite(out, np.hstack([cv2.cvtColor(r, cv2.COLOR_GRAY2BGR), cv2.cvtColor(m, cv2.COLOR_GRAY2BGR), o[:, :, ::-1]]))

def recale(fid, P, aretes, rayons=None, pas=(-2, -1, 0, 1, 2), tours=4, fixes=()):
    """Affine chaque point (±3 px) pour que les segments passent au milieu des traits de l'original
    (minimise le gris moyen le long des segments, hors des disques d'atomes). P : dict nom -> (x, y)."""
    g = cv2.GaussianBlur(ref(fid).astype(np.float32), (3, 3), .8); H, W = g.shape
    P = {k: np.array(v, float) for k, v in P.items()}; rayons = rayons or {}
    def cout(k, q):
        s = n = 0
        for a, b in aretes:
            if k not in (a, b): continue
            A = q if a == k else P[a]; B = q if b == k else P[b]; L = np.linalg.norm(B - A)
            if L < 1: continue
            ra, rb = rayons.get(a, 0) + 3, rayons.get(b, 0) + 3
            t = np.linspace(ra / L, 1 - rb / L, max(4, int(L / 2)))
            if len(t) == 0 or t[0] >= t[-1]: continue
            xy = A[None] + t[:, None] * (B - A)[None]; x = np.clip(xy[:, 0], 0, W - 1.01); y = np.clip(xy[:, 1], 0, H - 1.01)
            v = cv2.remap(g, x.astype(np.float32)[None], y.astype(np.float32)[None], cv2.INTER_LINEAR)[0]; s += v.sum(); n += len(v)
        return s / max(n, 1)
    for _ in range(tours):
        for k in P:
            if k in fixes: continue
            best = (cout(k, P[k]), P[k])
            for dx in pas:
                for dy in pas:
                    q = P[k] + (dx * .5, dy * .5); c = cout(k, q)
                    if c < best[0] - 1e-6: best = (c, q)
            P[k] = best[1]
    return P

def recale_seg(fid, A, B, ra=0, rb=0, amp=5):
    """Décale indépendamment les deux bouts d'un segment perpendiculairement (±amp px) pour suivre le trait de l'original."""
    g = cv2.GaussianBlur(ref(fid).astype(np.float32), (3, 3), .8); H, W = g.shape
    A, B = np.asarray(A, float), np.asarray(B, float); L = np.linalg.norm(B - A)
    if L < 8: return A, B
    u = (B - A) / L; n = np.array([-u[1], u[0]])
    t = np.linspace((ra + 3) / L, 1 - (rb + 3) / L, max(4, int(L / 2)))
    if t[0] >= t[-1]: return A, B
    def c(da, db):
        a, b = A + da * n, B + db * n; xy = a[None] + t[:, None] * (b - a)[None]
        x = np.clip(xy[:, 0], 0, W - 1.01).astype(np.float32); y = np.clip(xy[:, 1], 0, H - 1.01).astype(np.float32)
        return cv2.remap(g, x[None], y[None], cv2.INTER_LINEAR)[0].mean() + .4 * (abs(da) + abs(db))
    best = min((c(da, db), da, db) for da in np.arange(-amp, amp + .1, .5) for db in np.arange(-amp, amp + .1, .5))
    return A + best[1] * n, B + best[2] * n

def present(fid, A, B, ra=0, rb=0, seuil=150):
    """Fraction du segment (hors atomes) qui est encre sur l'original (dilatation 1 px pour tolérer un léger décalage)."""
    g = cv2.erode(ref(fid), np.ones((3, 3), np.uint8)); H, W = g.shape
    A, B = np.asarray(A, float), np.asarray(B, float); L = np.linalg.norm(B - A)
    if L < 1: return 0
    t = np.linspace((ra + 4) / L, 1 - (rb + 4) / L, max(4, int(L / 2)))
    if len(t) == 0 or t[0] >= t[-1]: return 1
    xy = A[None] + t[:, None] * (B - A)[None]; x = np.clip(xy[:, 0].round().astype(int), 0, W - 1); y = np.clip(xy[:, 1].round().astype(int), 0, H - 1)
    return float((g[y, x] < seuil).mean())

def gris(fid, p, r):
    g = ref(fid); yy, xx = np.mgrid[:g.shape[0], :g.shape[1]]; m = (xx - p[0]) ** 2 + (yy - p[1]) ** 2 < (r * .6) ** 2
    return float(g[m].mean())

def trace(fid, pts, rs, dmin, dmax, seuil=.8, exclus=(), encre=150):
    """Liaisons visibles entre atomes détectés : segment encré sur l'original, sans autre atome sur son trajet."""
    pts = [np.asarray(p, float) for p in pts]; out = []
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            A, B = pts[i], pts[j]; L = np.linalg.norm(B - A)
            if not dmin <= L <= dmax or (i, j) in exclus: continue
            u = (B - A) / L; gene = False
            for k, C in enumerate(pts):
                if k in (i, j): continue
                t = (C - A) @ u
                if 0 < t < L and abs((C - A) @ np.array([-u[1], u[0]])) < rs[k] * .8: gene = True; break
            if gene: continue
            a2, b2 = recale_seg(fid, A, B, rs[i], rs[j], amp=6)
            if present(fid, a2, b2, rs[i], rs[j], encre) >= seuil: out.append((i, j))
    return out

def trace2(fid, pts, rs, dmin, dmax, solide=.85, tiret=(.3, .8), amp=5):
    """Comme trace, mais classe chaque segment trouvé en plein ou en tirets d'après la fraction encrée."""
    pts = [np.asarray(p, float) for p in pts]; out = []
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            A, B = pts[i], pts[j]; L = np.linalg.norm(B - A)
            if not dmin <= L <= dmax: continue
            u = (B - A) / L; n = np.array([-u[1], u[0]])
            if any(0 < (C - A) @ u < L and abs((C - A) @ n) < max(rs[k], 4) * .8 for k, C in enumerate(pts) if k not in (i, j)): continue
            a2, b2 = recale_seg(fid, A, B, rs[i], rs[j], amp=amp); f = present(fid, a2, b2, rs[i], rs[j])
            if f >= solide: out.append((i, j, '-', a2, b2))
            elif tiret[0] <= f < tiret[1]: out.append((i, j, '--', a2, b2))
    return out

def profil(fid, A, B, ra=0, rb=0, masque=None):
    g = ref(fid); H, W = g.shape; enc = g < 150
    A, B = np.asarray(A, float), np.asarray(B, float); L = np.linalg.norm(B - A); u = (B - A) / L; n = np.array([-u[1], u[0]])
    ts = np.arange(ra + 3, L - rb - 3, 1.0)
    if len(ts) < 4: return None, None
    xy = A + ts[:, None] * u; ink = np.zeros(len(ts), bool)
    for o in (-1, 0, 1):
        x = np.clip((xy[:, 0] + o * n[0]).round().astype(int), 0, W - 1); y = np.clip((xy[:, 1] + o * n[1]).round().astype(int), 0, H - 1); ink |= enc[y, x]
    m = np.zeros(len(ts), bool)
    if masque is not None:
        x = np.clip(xy[:, 0].round().astype(int), 0, W - 1); y = np.clip(xy[:, 1].round().astype(int), 0, H - 1); m = masque[y, x]
    return ink, m

def nature(fid, A, B, ra=0, rb=0, masque=None):
    """'-' trait plein, '--' tiretés, None absent (profil d'encre le long du segment, atomes masqués)."""
    ink, m = profil(fid, A, B, ra, rb, masque)
    if ink is None: return None
    v = ink[~m]
    if len(v) < 8: return None
    if v.mean() > .93: return '-'
    d = np.diff(np.r_[0, v.astype(int), 0]); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
    runs = en - st; gaps = st[1:] - en[:-1]
    if len(runs) >= 3 and .3 < v.mean() < .85 and runs.max() <= 26 and (gaps.max() if len(gaps) else 99) <= 14 and np.median(runs) >= 4: return '--'
    return None

def releve(fid, P, R, masque, amp=4, dmin=15):
    """Tous les segments entre nœuds (P: liste de points, R: rayons) présents sur l'original, du plus long au plus court ;
    un segment contenu dans un segment déjà retenu (même droite) est ignoré."""
    P = [np.asarray(p, float) for p in P]; C = []
    for i, j in itertools.combinations(range(len(P)), 2):
        L = np.linalg.norm(P[j] - P[i])
        if L >= dmin: C.append((L, i, j))
    C.sort(reverse=True); pris = []
    for L, i, j in C:
        A, B = P[i], P[j]; u = (B - A) / L; n = np.array([-u[1], u[0]])
        dedans = False
        for (a, b, s, i2, j2) in pris:
            L2 = np.linalg.norm(b - a); u2 = (b - a) / L2; n2 = np.array([-u2[1], u2[0]])
            if abs((A - a) @ n2) < 3 and abs((B - a) @ n2) < 3 and -3 <= (A - a) @ u2 <= L2 + 3 and -3 <= (B - a) @ u2 <= L2 + 3: dedans = True; break
        if dedans: continue
        a2, b2 = recale_seg(fid, A, B, R[i], R[j], amp=amp)
        s = nature(fid, a2, b2, R[i], R[j], masque)
        if s: pris.append((a2, b2, s, i, j))
    return pris

def glouton(fid, P, R, masque, dmin=15, amp=4, lw=1, gain_min=10, prec_plein=.75, verbose=False):
    """Choix glouton des traits : à chaque tour, le segment (plein ou tireté) entre deux nœuds qui explique le plus
    d'encre de l'original encore inexpliquée ; on s'arrête quand plus rien n'apporte assez."""
    g = ref(fid); H, W = g.shape; enc = (g < 150) & ~masque
    P = [np.asarray(p, float) for p in P]; cands = []
    for i, j in itertools.combinations(range(len(P)), 2):
        L = np.linalg.norm(P[j] - P[i])
        if L < dmin: continue
        a, b = recale_seg(fid, P[i], P[j], R[i], R[j], amp=amp)
        m = np.zeros((H, W), np.uint8); cv2.line(m, tuple(np.round(a * 8).astype(int)), tuple(np.round(b * 8).astype(int)), 1, lw, cv2.LINE_8, 3)
        m = (m > 0) & ~masque; idx = np.flatnonzero(m)
        if len(idx) < 10: continue
        s = nature(fid, a, b, R[i], R[j], masque)
        if s is None: continue
        cands.append(dict(i=i, j=j, a=a, b=b, s=s, idx=idx, L=L))
    expl = np.zeros(H * W, bool); encf = enc.ravel(); pris = []
    while True:
        best = None
        for c in cands:
            if c.get('pris'): continue
            e = encf[c['idx']]; nouv = (e & ~expl[c['idx']]).sum(); tot = len(c['idx'])
            prec = e.mean(); ok = prec >= (prec_plein if c["s"] == "-" else .3)
            # un tireté ne doit pas surtout recouvrir de l'encre déjà expliquée
            if not ok or nouv < gain_min or nouv < .5 * e.sum(): continue
            sc = nouv
            if best is None or sc > best[0]: best = (sc, c)
        if best is None: break
        c = best[1]; c['pris'] = True; expl[c['idx']] = True; pris.append((c['a'], c['b'], c['s'], c['i'], c['j']))
        if verbose: print(c['i'], c['j'], c['s'], best[0])
    return pris

def residu(fid, pdf, out, d=4):
    """Encre de l'original non couverte par le redessin (rouge) et encre du redessin absente de l'original (bleu)."""
    import pymupdf
    pm = pymupdf.open(pdf)[0].get_pixmap(matrix=pymupdf.Matrix(K, K), alpha=False)
    m = np.frombuffer(pm.samples, np.uint8).reshape(pm.h, pm.w, 3)[:, :, 0]; r = ref(fid)
    a, b = r < 140, m < 140; k = np.ones((2 * d + 1, 2 * d + 1), np.uint8)
    ra = a & ~cv2.dilate(b.astype(np.uint8), k).astype(bool); rb = b & ~cv2.dilate(a.astype(np.uint8), k).astype(bool)
    im = np.full(r.shape + (3,), 255, np.uint8); im[a] = (190, 190, 190); im[ra] = (0, 0, 255); im[rb] = (255, 0, 0)
    cv2.imwrite(out, im); return int(ra.sum()), int(rb.sum())
