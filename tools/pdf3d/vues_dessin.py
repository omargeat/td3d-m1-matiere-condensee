"""Vue de départ de chaque figure 3D = orientation du dessin du poly : ajustement affine site -> dessin sur des points repérés
(pixels de l'image d'origine rendue à 4x), puis direction de vue n = droite x haut. Écrit vues_dessin.json (repère du site)."""
import json, numpy as np
C = {   # (point du site, pixel du dessin)
 'ex3-4a': [((0,0,0),(433,492)), ((0,1,0),(739,491)), ((.5,.5,.5),(519,361)), ((.75,.75,0),(558,543)), ((.25,1,.25),(708,442)),
            ((.5,1,0),(674,530)), ((0,0,1),(430,159)), ((1,0,0),(284,543))],
 'ex3-4b': [((0,0,0),(344,429)), ((0,1,0),(681,426)), ((0,0,1),(347,129)), ((1,0,0),(157,507)), ((.5,.5,.5),(408,274)), ((.5,.5,0),(419,467))],
}
def ajuste(c):
    P = np.array([np.r_[p, 1] for p, _ in c], float); S = np.array([s for _, s in c], float)
    X, *_ = np.linalg.lstsq(P, S, rcond=None); M, o = X[:3].T, X[3]
    r1, r2 = M[0], -M[1]; n = np.cross(r1, r2); n /= np.linalg.norm(n); up = r2 - r2 @ n * n; up /= np.linalg.norm(up)
    res = np.linalg.norm(P @ X - S, axis=1)
    return M, o, n, up, res
if __name__ == '__main__':
    out = {}
    for k, c in C.items():
        M, o, n, up, res = ajuste(c); out[k] = {'n': n.round(4).tolist(), 'up': up.round(4).tolist()}
        print(k, out[k], 'écarts (px à 4x)', res.round(1))
    json.dump(out, open('vues_dessin.json', 'w'), indent=0)
