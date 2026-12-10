
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipk, ellipe
from leer_h5 import leer

BASE = Path(__file__).resolve().parent
MU0 = 1.25663706212e-6


def cuadratura(tri, orden=5):
    x, w = leggauss(orden)
    a, b, c = tri.transpose(1, 0, 2)
    det = np.abs(np.linalg.det(np.stack((b - a, c - a), axis=1)))
    pts, fr = [], []
    for u, wu in zip((1 + x) / 2, w / 2):
        for v, wv in zip((1 + x) / 2, w / 2):
            pts.append(a + u * (b - a) + (1 - u) * v * (c - a))
            fr.append(det * (1 - u) * wu * wv / (det.sum() / 2))
    return np.concatenate(pts).T, np.concatenate(fr)


def flujo(dest, fuentes, fr, corriente):
    rp, zp = fuentes
    out = []
    for i in range(0, len(dest), 32):
        r, z = dest[i:i + 32].T[:, :, None]
        m = 4 * r * rp / ((r + rp) ** 2 + (z - zp) ** 2)
        g = MU0 * np.sqrt(r * rp) / (2 * np.pi * np.sqrt(m)) * ((2 - m) * ellipk(m) - 2 * ellipe(m))
        out.extend(np.sum(g * corriente * fr, axis=1))
    return np.array(out)


def main():
    h, el, reg = leer(BASE.parent / 'datos_entrada/ITER_mesh.h5')
    t = h[el[reg == 1]]
    np.savetxt(BASE.parent / 'datos_entrada/region1_h5.csv', t.reshape(-1, 6), delimiter=',', fmt='%.17g',
               header='R1_m,Z1_m,R2_m,Z2_m,R3_m,Z3_m', comments='')
    borde = np.loadtxt(BASE.parent / 'datos_entrada/flujo_bobinas.csv', delimiter=',', skiprows=1)
    total = np.zeros(len(borde))
    for region, vueltas in ((19, +1.0), (20, -1.0)):        
        f, fr = cuadratura(h[el[reg == region]])
        total += flujo(borde[:, 1:3], f, fr, vueltas)
    np.savetxt(BASE.parent / 'datos_entrada/flujo_vs_unitario.csv', np.column_stack((borde[:, :3], total)), delimiter=',',
               fmt=['%d', '%.17g', '%.17g', '%.17g'], header='nodo_gmsh,R_m,Z_m,psi_Wb_rad_por_A', comments='')
    print(f'{len(t)} triángulos de la región 1; flujo VS en {len(borde)} nodos de borde '
          f'(rango {total.min():.3e} a {total.max():.3e} Wb/rad/A)')


if __name__ == '__main__':
    main()
