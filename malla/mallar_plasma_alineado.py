
import argparse
import json
from pathlib import Path

import numpy as np
import matplotlib.tri as mtri


def leer_zona(ruta):
    with open(ruta) as f:
        n, m = map(int, f.readline().split())
        v = np.loadtxt(f, max_rows=n)
        t = np.loadtxt(f, dtype=int)
    return v, t


def niveles(anillos_centro, s_borde, ds_borde):

    u = np.sqrt(s_borde) * np.arange(1, anillos_centro + 1) / anillos_centro
    n_borde = int(round((1.0 - s_borde) / ds_borde))
    return np.concatenate([u ** 2, s_borde + (1.0 - s_borde) * np.arange(1, n_borde + 1) / n_borde])


def corte_rayo_poligono(o, d, P):

    A, B = P, np.roll(P, -1, axis=0)
    e = B - A
    den = d[0] * e[:, 1] - d[1] * e[:, 0]
    w = A - o
    t = (w[:, 0] * e[:, 1] - w[:, 1] * e[:, 0]) / np.where(den == 0, np.nan, den)
    u = (w[:, 0] * d[1] - w[:, 1] * d[0]) / np.where(den == 0, np.nan, den)
    ok = (t > 1e-9) & (u >= -1e-12) & (u <= 1 + 1e-12)
    if not ok.any():
        raise ValueError('Un rayo no corta la LCFS')
    return np.nanmin(np.where(ok, t, np.nan))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--equilibrio', type=Path, default=Path('../equilibrio/resultados'))
    ap.add_argument('--rayos', type=int, default=320)
    ap.add_argument('--anillos-centro', type=int, default=45)
    ap.add_argument('--s-borde', type=float, default=0.81)
    ap.add_argument('--ds-borde', type=float, default=0.01)
    ap.add_argument('--salida', type=Path, default=Path('plasma_alineado.npz'))
    a = ap.parse_args()
    v, t = leer_zona(a.equilibrio / 'zona.dat')
    dg = json.loads((a.equilibrio / 'diagnostico.json').read_text())
    psi_a, psi_b = dg['psi_eje'], dg['psi_borde']
    eje = np.array([dg['R_eje'], dg['Z_eje']])
    x_pts = [dg[k] for k in dg if k.startswith('punto_X_')]
    lcfs = np.loadtxt(a.equilibrio / 'lcfs.csv', delimiter=',', skiprows=1)
    if np.hypot(*(lcfs[0] - lcfs[-1])) < 1e-12:
        lcfs = lcfs[:-1]
    interp = mtri.LinearTriInterpolator(mtri.Triangulation(v[:, 0], v[:, 1], t), v[:, 2])
    s_de = lambda P: (np.ma.filled(interp(P[..., 0], P[..., 1]), np.nan) - psi_a) / (psi_b - psi_a)


    N = a.rayos
    desfase = 0.0
    if dg['tipo_frontera'] == 'desviado' and x_pts:
        x = min(x_pts, key=lambda p: p[1])
        esquina = lcfs[np.argmin(np.hypot(*(lcfs - np.array(x[:2])).T))]
        desfase = np.arctan2(*(esquina - eje)[::-1])
    ang = desfase + 2 * np.pi * np.arange(N) / N
    d = np.column_stack([np.cos(ang), np.sin(ang)])
    t_lcfs = np.array([corte_rayo_poligono(eje, di, lcfs) for di in d])

    s_niv = niveles(a.anillos_centro, a.s_borde, a.ds_borde)
    M = len(s_niv)
    puntos = np.empty((M, N, 2))
    puntos[-1] = eje + t_lcfs[:, None] * d

    lo = np.zeros((M - 1, N))
    hi = np.tile(t_lcfs, (M - 1, 1))
    objetivo = s_niv[:-1, None]
    for _ in range(60):
        med = 0.5 * (lo + hi)
        sm = s_de(eje + med[..., None] * d[None])
        mayor = sm >= objetivo
        hi = np.where(mayor, med, hi)
        lo = np.where(mayor, lo, med)
    puntos[:-1] = eje + (0.5 * (lo + hi))[..., None] * d[None]

    radio = np.hypot(*(puntos - eje).transpose(2, 0, 1))
    if not np.all(np.diff(radio, axis=0) > 0):
        raise ValueError('Los anillos no son monótonos en algún rayo (superficies no estrelladas respecto del eje)')


    nodos = np.vstack([eje[None], puntos.reshape(-1, 2)])
    anillo = np.concatenate([[0], np.repeat(np.arange(1, M + 1), N)])
    rayo = np.concatenate([[-1], np.tile(np.arange(N), M)])
    idx = lambda k, j: 1 + (k - 1) * N + (j % N)
    tri, alineada = [], []  
    for j in range(N):
        tri.append([0, idx(1, j), idx(1, j + 1)])
        alineada.append(1)
    for k in range(1, M):
        for j in range(N):
            a0, a1, b0, b1 = idx(k, j), idx(k, j + 1), idx(k + 1, j), idx(k + 1, j + 1)
            if np.hypot(*(nodos[a0] - nodos[b1])) <= np.hypot(*(nodos[a1] - nodos[b0])):
                tri += [[a0, a1, b1], [a0, b1, b0]] 
                alineada += [0, 1]
            else:
                tri += [[a0, a1, b0], [a1, b1, b0]]
                alineada += [0, 1]
    tri = np.array(tri)
    P = nodos[tri]
    area = 0.5 * ((P[:, 1, 0] - P[:, 0, 0]) * (P[:, 2, 1] - P[:, 0, 1]) - (P[:, 2, 0] - P[:, 0, 0]) * (P[:, 1, 1] - P[:, 0, 1]))
    tri[area < 0] = tri[area < 0][:, ::-1]         
    area = np.abs(area)
    if np.any(area <= 1e-12):
        raise ValueError(f'{np.sum(area <= 1e-12)} triángulos degenerados')

    alineada = []
    for c in tri:
        al = [i for i in range(3) if anillo[c[i]] == anillo[c[(i + 1) % 3]] != 0]
        if len(al) != 1:
            raise ValueError('Triángulo sin una única arista sobre un anillo')
        alineada.append(al[0])
    P = nodos[tri]
    np.savez(a.salida, nodos=nodos, triangulos=tri, anillo=anillo, rayo=rayo, arista_alineada=np.array(alineada),
             s_anillo=np.concatenate([[0.0], s_niv]))
    ang_min = []
    for p in P:
        lados = [np.linalg.norm(p[(i + 1) % 3] - p[(i + 2) % 3]) for i in range(3)]
        A = np.degrees(np.arccos(np.clip((lados[1] ** 2 + lados[2] ** 2 - lados[0] ** 2) / (2 * lados[1] * lados[2]), -1, 1)))
        B = np.degrees(np.arccos(np.clip((lados[0] ** 2 + lados[2] ** 2 - lados[1] ** 2) / (2 * lados[0] * lados[2]), -1, 1)))
        ang_min.append(min(A, B, 180 - A - B))
    ang_min = np.array(ang_min)
    print(f'{M} anillos (s de {s_niv[0]:.4g} a 1), {N} rayos: {len(nodos)} nodos, {len(tri)} triángulos, '
          f'área {area.sum():.4f} m²; ángulo mínimo {ang_min.min():.1f}°, <15°: {(ang_min < 15).sum()}')
    print(f'Nodo de la LCFS en el rayo del X: ({puntos[-1, 0, 0]:.4f}, {puntos[-1, 0, 1]:.4f}) m')

if __name__ == '__main__':
    main()
