"""Relevé automatique des traits d'un dessin au trait : squelette -> segments de Hough -> fusion des segments colinéaires
(tirets compris) -> segments longs, classés plein / tiretés, avec leur épaisseur. Les disques d'atomes et les textes sont masqués."""
import numpy as np, cv2
from skimage.morphology import skeletonize
import geo

def masques(shape, atomes, rects, marge=2):
    m = np.zeros(shape, np.uint8)
    for x, y, r in atomes: cv2.circle(m, (int(round(x)), int(round(y))), int(r + marge), 255, -1)
    for x0, y0, x1, y1 in rects: m[int(y0):int(y1), int(x0):int(x1)] = 255
    return m > 0

def segments(fid, atomes, rects=(), seuil=150, lmin=6, ang_tol=2.5, d_tol=2.5, gap_plein=4, gap_tiret=12, cover_plein=.85, lmin_final=18):
    g = geo.ref(fid); enc = g < seuil; M = masques(g.shape, atomes, rects)
    enc2 = enc & ~M
    sk = skeletonize(enc2).astype(np.uint8) * 255
    L = cv2.HoughLinesP(sk, 1, np.pi / 360, 8, minLineLength=lmin, maxLineGap=2)
    if L is None: return []
    L = L.reshape(-1, 4).astype(float)
    # paramètres de droite (angle dans [0, pi), distance signée)
    segs = []
    for x0, y0, x1, y1 in L:
        th = np.arctan2(y1 - y0, x1 - x0) % np.pi; n = np.array([-np.sin(th), np.cos(th)]); d = n @ (x0, y0)
        segs.append([th, d, np.array([x0, y0]), np.array([x1, y1])])
    # regroupement : même angle, même distance
    groupes = []
    for s in sorted(segs, key=lambda s: -np.linalg.norm(s[3] - s[2])):
        for G in groupes:
            th0, d0 = G[0]
            dth = abs((s[0] - th0 + np.pi / 2) % np.pi - np.pi / 2)
            if dth < np.radians(ang_tol):
                n = np.array([-np.sin(th0), np.cos(th0)])
                if abs(n @ s[2] - d0) < d_tol and abs(n @ s[3] - d0) < d_tol: G[1].append(s); break
        else: groupes.append([(s[0], s[1]), [s]])
    H, W = g.shape; dt = cv2.distanceTransform(enc.astype(np.uint8), cv2.DIST_L2, 3)
    out = []
    for (th0, d0), S in groupes:
        P = np.vstack([np.r_[s[2], s[3]].reshape(2, 2) for s in S]); u = np.array([np.cos(th0), np.sin(th0)]); n = np.array([-u[1], u[0]])
        # droite moyenne ajustée par moindres carrés
        c = P.mean(0); U, Sv, Vt = np.linalg.svd(P - c); u = Vt[0]; n = np.array([-u[1], u[0]])
        t = (P - c) @ u; tmin, tmax = t.min() - 2, t.max() + 2
        ts = np.arange(tmin, tmax, 1.0); xy = c + ts[:, None] * u
        x = np.clip(xy[:, 0].round().astype(int), 0, W - 1); y = np.clip(xy[:, 1].round().astype(int), 0, H - 1)
        # encre au voisinage (±1.5 px)
        ink = np.zeros(len(ts), bool)
        for o in (-1.5, -.75, 0, .75, 1.5):
            xo = np.clip((xy[:, 0] + o * n[0]).round().astype(int), 0, W - 1); yo = np.clip((xy[:, 1] + o * n[1]).round().astype(int), 0, H - 1)
            ink |= enc[yo, xo]
        cach = M[y, x]
        out += decoupe(xy, ink, cach, dt, x, y, gap_plein, gap_tiret, lmin_final)
    return out

def accroche(segs, noeuds, tol=7):
    """Prolonge/raccourcit les bouts de segments jusqu'aux nœuds proches (centres d'atomes, coins)."""
    for s in segs:
        for k in ('A', 'B'):
            p = s[k]; best = None
            for q, r in noeuds:
                d = np.linalg.norm(q - p)
                # nœud sur la droite du segment et à moins de r + tol du bout
                u = (s['B'] - s['A']) / max(np.linalg.norm(s['B'] - s['A']), 1e-9)
                perp = abs((q - s['A']) @ np.array([-u[1], u[0]]))
                if perp < 4 and d < r + tol and (best is None or d < best[0]): best = (d, q)
            if best is not None: s[k] = best[1].copy()
    return segs

def runs(b):
    """Intervalles [a, b] des True consécutifs."""
    d = np.diff(np.r_[0, b.astype(int), 0]); return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1))

def decoupe(xy, ink, cach, dt, x, y, gap_plein, gap_tiret, lmin_final, long_min=15):
    s = ink | cach; out = []
    R = [(a, b) for a, b in runs(s) if ink[a:b + 1].any()]
    pleins = [(a, b) for a, b in R if (b - a + 1) >= long_min and ink[a:b + 1].sum() >= 8]
    tirets = [(a, b) for a, b in R if (b - a + 1) < long_min]
    def fusion(L, gap):
        L = sorted(L); M = []
        for a, b in L:
            if M and a - M[-1][1] - 1 <= gap: M[-1] = (M[-1][0], max(M[-1][1], b))
            else: M.append((a, b))
        return M
    for a, b in fusion(pleins, gap_plein):
        # rogner les bouts masqués
        v = np.flatnonzero(ink[a:b + 1]); a, b = a + v[0], a + v[-1]
        if b - a < lmin_final: continue
        k = ink[a:b + 1]; ep = 2 * np.median(dt[y[a:b + 1][k], x[a:b + 1][k]])
        out.append(dict(A=xy[a], B=xy[b], plein=True, ep=ep, n=1))
    # tirets : au moins 3 tirets, trous réguliers <= gap_tiret, hors des traits pleins
    occupe = np.zeros(len(ink), bool)
    for a, b in pleins: occupe[a:b + 1] = True
    tirets = [(a, b) for a, b in tirets if not occupe[a:b + 1].any() and ink[a:b + 1].sum() >= 2]
    grp = []
    for a, b in sorted(tirets):
        if grp and a - grp[-1][-1][1] - 1 <= gap_tiret: grp[-1].append((a, b))
        else: grp.append([(a, b)])
    for G in grp:
        if len(G) < 3: continue
        a, b = G[0][0], G[-1][1]
        if b - a < lmin_final: continue
        k = ink[a:b + 1]; ep = 2 * np.median(dt[y[a:b + 1][k], x[a:b + 1][k]])
        out.append(dict(A=xy[a], B=xy[b], plein=False, ep=ep, n=len(G)))
    return out
