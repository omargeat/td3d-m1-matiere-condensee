"""Figures 3D du poly de TD M1 refaites à partir des modèles du site (figures.js) : graphite (ex. 2.1) et les deux PZB (ex. 3.4).
Mêmes éléments que la vue par défaut du site (sans les éléments des boutons), vue de départ = orientation du dessin
(vues_dessin.json), z vertical (pas de saut avec la Toupie), outil Toupie par défaut. Les figures redessinées au trait
(vecto/vec_<id>.pdf) sont posées dans la page sous les zones 3D, qui sont transparentes avant le clic ; les symboles 3D
deviennent des liens vers les fiches du site. Les autres figures du poly (sans 3D) sont remplacées par leur redessin.
Usage : python3 build_m1.py <PDF source> <PDF sortie>"""
import sys, os, io, json, math, subprocess, numpy as np
ICI = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ICI)
import idtf
from swap import annotation, apparence_vide
from pypdf import PdfWriter, PdfReader
from pypdf.generic import ArrayObject, FloatObject, DictionaryObject, NameObject as Nm, NumberObject, TextStringObject
A = 100.0
SITE = os.path.dirname(os.path.dirname(ICI))
SITE_URL = 'https://omargeat.github.io/td3d-m1-matiere-condensee/'
COUL = {'carbone': '#4d5661', 'noeud': '#3f7fbf', 'maille': '#33414f', 'tiret': '#33414f', 'fleche': '#2e3a9e', 'pzb': '#6f8fb3', 'point': '#33414f',
        'liaison': '#9aa6b3', 'fin': '#7a8692'}

def figures():
    js = ("const vm=require('vm'),fs=require('fs');const c={window:{}};vm.createContext(c);"
          "vm.runInContext(fs.readFileSync(process.argv[1],'utf8'),c);console.log(JSON.stringify(c.window.TD3D_FIGURES));")
    return {f['id']: f for f in json.loads(subprocess.run(['node', '-e', js, SITE + '/figures.js'], capture_output=True, text=True, check=True).stdout)}

def rgb(hx): hx = hx.lstrip('#'); return [int(hx[i:i + 2], 16) / 255 for i in (0, 2, 4)]
def sphere(c, r, n=16):
    V, N, F = [], [], []
    for i in range(n + 1):
        t = math.pi * i / n
        for j in range(2 * n + 1):
            p = math.pi * j / n; d = [math.sin(t) * math.cos(p), math.cos(t), math.sin(t) * math.sin(p)]
            N.append(d); V.append([c[k] + r * d[k] for k in range(3)])
    w = 2 * n + 1
    for i in range(n):
        for j in range(2 * n): a, b = i * w + j, (i + 1) * w + j; F += [[a, a + 1, b], [a + 1, b + 1, b]]
    return np.array(V), np.array(N), np.array(F)
def _base(d):
    u = np.cross(d, [0, 1, 0] if abs(d[1]) < .9 else [1, 0, 0]); u /= np.linalg.norm(u); return u, np.cross(d, u)
def cylindre(P, Q, r, n=12, r2=None):
    P, Q = np.asarray(P, float), np.asarray(Q, float); d = Q - P; L = np.linalg.norm(d); d /= L; u, w = _base(d); r2 = r if r2 is None else r2
    V, N, F = [], [], []
    for j in range(n + 1):
        k = u * math.cos(2 * math.pi * j / n) + w * math.sin(2 * math.pi * j / n); nn = k * L + d * (r - r2); nn /= np.linalg.norm(nn)
        V += [P + r * k, Q + r2 * k]; N += [nn, nn]
    for j in range(n): a = 2 * j; F += [[a, a + 2, a + 1], [a + 1, a + 2, a + 3]]
    if r2 == 0 or r > 0:   # fond du cône / du cylindre côté P
        c0 = len(V); V.append(P); N.append(-d)
        for j in range(n + 1): V.append(P + r * (u * math.cos(2 * math.pi * j / n) + w * math.sin(2 * math.pi * j / n))); N.append(-d)
        F += [[c0, c0 + 1 + j + 1, c0 + 1 + j] for j in range(n)]
    return np.array(V), np.array(N), np.array(F)
def fusion(m):
    V, N, F, o = [], [], [], 0
    for v, n, f in m: V.append(v); N.append(n); F.append(f + o); o += len(v)
    return np.vstack(V), np.vstack(N), np.vstack(F)
def polygone(P):
    """Face plane (triangles en éventail), visible des deux côtés."""
    P = np.asarray(P, float); n = np.cross(P[1] - P[0], P[2] - P[0]); n /= np.linalg.norm(n)
    V = np.vstack([P, P]); N = np.vstack([np.tile(n, (len(P), 1)), np.tile(-n, (len(P), 1))]); k = len(P)
    F = [[0, i, i + 1] for i in range(1, k - 1)] + [[k, k + i + 1, k + i] for i in range(1, k - 1)]
    return V, N, np.array(F)

def visible(S, tag):
    """Éléments de la vue par défaut du site : sans étiquette, ou « !x » (montré quand le bouton x est éteint)."""
    return not tag or tag.startswith('!')

def objets(S, Q=np.eye(3)):
    T = lambda p: Q @ np.asarray(p, float)
    at = [(a[0], T(a[1:4])) for a in S['atomes'] if visible(S, a[4] if len(a) > 4 else None)]
    tr = [(T(t[0:3]), T(t[3:6]), t[6]) for t in S['traits'] if visible(S, t[7] if len(t) > 7 else None)]
    fa = [([T(p) for p in f[0]], f[1]) for f in S.get('faces', []) if visible(S, f[3] if len(f) > 3 else None)]
    fl = [(T(f[0:3]), T(f[3:6]), f[6]) for f in S.get('fleches', []) if visible(S, f[7] if len(f) > 7 else None)]
    pt = [(T(p[0:3]), p[3]) for p in S.get('points', []) if visible(S, p[4] if len(p) > 4 else None)]
    tous = [p for _, p in at] + [x for t in tr for x in t[:2]] + [x for f in fa for x in f[0]] + [x for f in fl for x in f[:2]]
    c = T(S['centre']) if S.get('centre') else (np.min(tous, 0) + np.max(tous, 0)) / 2
    P = lambda p: (np.asarray(p) - c) * A
    out = []
    for sp, e in S['especes'].items():
        m = [sphere(P(p), e['r'] * A, 20) for s, p in at if s == sp]
        if m: out.append(('Atomes ' + e['nom'], rgb(COUL[e['teinte']]), *fusion(m)))
    ep = {'maille': .007, 'liaison': .017, 'fin': .004, 'tiret': .007}
    for k in ('maille', 'liaison', 'fin'):
        m = [cylindre(P(a), P(b), ep[k] * A, 8 if k != 'liaison' else 16) for a, b, kk in tr if kk == k]
        if m: out.append(({'maille': 'Aretes', 'liaison': 'Liaisons', 'fin': 'Traits fins'}[k], rgb(COUL[k]), *fusion(m)))
    m = []
    for a, b, kk in tr:
        if kk != 'tiret': continue
        L = np.linalg.norm(b - a); d = (b - a) / L; t = 0
        while t < L - 1e-6: m.append(cylindre(P(a + d * t), P(a + d * min(t + .06, L)), ep['tiret'] * A, 8)); t += .11
    if m: out.append(('Axes (pointilles)', rgb(COUL['tiret']), *fusion(m)))
    if fa: out.append(('Faces de la PZB', [.5 + .5 * x for x in rgb(COUL['pzb'])], *fusion([polygone([P(p) for p in f]) for f, _ in fa]), .13))
    if fl:
        m = []
        for a, b, nom in fl:
            d = (b - a) / np.linalg.norm(b - a); h = b - d * .13
            m += [cylindre(P(a), P(h), .012 * A, 12), cylindre(P(h), P(b), .045 * A, 16, 0)]
        out.append(('Axes kx ky kz', rgb(COUL['fleche']), *fusion(m)))
    if pt: out.append(('Points de haute symetrie', rgb(COUL['point']), *fusion([sphere(P(p), .028 * A, 12) for p, _ in pt])))
    return out

PLAN = {(4, 204, 419): 'ex2-1', (8, 186, 401): 'ex3-4a', (8, 212, 69): 'ex3-4b'}       # (page, coin bas gauche du cadre 3D) -> figure du site
LIENS = [(4, (415, 388, 443, 415), 'ex2-1.html'), (8, (430, 405, 458, 433), 'ex3-4a.html'), (8, (429, 722, 457, 750), 'ex3-4b.html'),
         (3, (468, 722, 496, 749), 'ex1-3.html'), (10, (490, 715, 518, 742), 'ex4-3.html')]
ICONES = [(3, (468, 722, 496, 749)), (10, (490, 715, 518, 742))]   # nouveaux symboles 3D (même image que ceux d'origine)
ENTETE = 'UE Matériaux et Nanomatériaux (partie 1)'
SERIF = '/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf'   # symboles 3D (origine en haut à gauche)
# figures sans 3D (images d'origine) remplacées par leur redessin : (page, xref de l'image) -> vecto/vec_<nom>.pdf
REDESSINS = {(3, 41): 'miller', (7, 61): 'bloch', (10, 73): 'ewald'}
VUES = json.load(open(os.path.join(ICI, 'vues_dessin.json')))

def redresser(n):
    """Haut de la vue = z exactement (les dessins ont k_z ou c vertical) : direction de vue n projetée hors de z si besoin."""
    return np.eye(3), np.asarray(n, float)

if __name__ == '__main__':
    src, dst = sys.argv[1], sys.argv[2]
    F = figures(); os.makedirs(ICI + '/u3d', exist_ok=True)
    lib = os.environ.get('U3D_LIBDIR', '/home/claude/ext/u3d-inst/lib')
    env = dict(os.environ, LD_LIBRARY_PATH=lib, U3D_LIBDIR=lib, LC_ALL='en_US.UTF-8')
    modeles = {}
    for fid in sorted(set(PLAN.values())):
        n = VUES[fid]['n'] if fid in VUES else F[fid]['libre'][0]; Q, n = redresser(n)
        o = objets(F[fid], Q); base = f'{ICI}/u3d/{fid}'
        idtf.ecrire(o, base + '.idtf')
        r = subprocess.run([idtf.CONV, '-i', base + '.idtf', '-o', base + '.u3d'], capture_output=True, text=True, env=env)
        if not os.path.exists(base + '.u3d'): sys.exit(r.stdout[-500:] + r.stderr[-500:])
        R = float(max(np.linalg.norm(x[2], axis=1).max() for x in o))
        modeles[fid] = (base + '.u3d', R, tuple(n), (0, 0, 1)); print(fid, [x[0] for x in o], os.path.getsize(base + '.u3d') // 1024, 'ko')
    import pymupdf
    d = pymupdf.open(src)
    police = pymupdf.Font(fontfile=SERIF)
    for pg in d:
        for b in pg.get_text('dict')['blocks']:
            for l in b.get('lines', []):
                t = ''.join(sp['text'] for sp in l['spans'])
                if 'Matière condensée 1' in t and l['bbox'][1] < 80:
                    r = pymupdf.Rect(l['bbox']); base = l['spans'][0]['origin'][1]; cx = (r.x0 + r.x1) / 2
                    pg.add_redact_annot(r + (-1, -1, 1, 1)); pg.apply_redactions(images=0, graphics=0)
                    w_ = police.text_length(ENTETE, 12)
                    pg.insert_text((cx - w_ / 2, base), ENTETE, fontsize=12, fontname='LibSerif', fontfile=SERIF)
    s0 = pymupdf.open(src)   # symbole d'origine de la p. 4 recopié tel quel (avec sa transparence)
    for pn, r in ICONES: d[pn - 1].show_pdf_page(pymupdf.Rect(*r), s0, 3, clip=pymupdf.Rect(415, 388, 443, 415))
    for pn in range(len(d)):
        pg = d[pn]; H = pg.rect.height
        for a in pg.annots() or []:
            if a.type[1] != '3D': continue
            r = a.rect; k = (pn + 1, round(r.x0), round(H - r.y1))
            pg.show_pdf_page(r, pymupdf.open(os.path.join(ICI, 'vecto', f'vec_{PLAN[k]}.pdf')), 0)
        for im in pg.get_image_info(xrefs=True):
            k = (pn + 1, im['xref'])
            if k in REDESSINS:
                r = pymupdf.Rect(im['bbox']); pg.delete_image(im['xref'])
                pg.show_pdf_page(r, pymupdf.open(os.path.join(ICI, 'vecto', f'vec_{REDESSINS[k]}.pdf')), 0)
    tmp = dst + '.tmp.pdf'; d.save(tmp, garbage=3, deflate=True); d.close()
    w = PdfWriter(clone_from=tmp)
    for pi, page in enumerate(w.pages):
        annots = page['/Annots'].get_object() if '/Annots' in page else None
        if not annots: continue
        for idx in range(len(annots)):
            old = annots[idx].get_object()
            if old.get('/Subtype') != '/3D': continue
            rect = [float(x) for x in old['/Rect']]; k = (pi + 1, round(rect[0]), round(rect[1])); fid = PLAN[k]; f, R, n, up = modeles[fid]
            annots[idx] = annotation(w, page, old['/Rect'], f, R, n, up, fid, apparence_vide(w, rect)); print('remplacé', k, fid)
    for pg, (x0, y0, x1, y1), url in LIENS:
        page = w.pages[pg - 1]; H = float(page.mediabox.height)
        if '/Annots' not in page: page[Nm('/Annots')] = ArrayObject()
        lien = DictionaryObject({Nm('/Type'): Nm('/Annot'), Nm('/Subtype'): Nm('/Link'), Nm('/Rect'): ArrayObject(FloatObject(v) for v in (x0, H - y1, x1, H - y0)),
                                 Nm('/Border'): ArrayObject([NumberObject(0)] * 3), Nm('/H'): Nm('/I'),
                                 Nm('/A'): DictionaryObject({Nm('/S'): Nm('/URI'), Nm('/URI'): TextStringObject(SITE_URL + url)})})
        page['/Annots'].get_object().append(w._add_object(lien)); print('lien', pg, url)
    t = io.BytesIO(); w.write(t); t.seek(0); w2 = PdfWriter(); w2.append(PdfReader(t)); w2.write(dst + '.b.pdf')
    f2 = pymupdf.open(dst + '.b.pdf'); f2.subset_fonts(); f2.save(dst, garbage=3, deflate=True); f2.close(); os.remove(dst + '.b.pdf')
    os.remove(tmp); print(dst, os.path.getsize(dst) // 1024, 'ko')
