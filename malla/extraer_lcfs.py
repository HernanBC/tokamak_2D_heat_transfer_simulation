import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path as Ruta
import matplotlib.tri as mtri

BASE = Path(__file__).resolve().parent


def main(d):
    d = Path(d)
    dg = json.loads((d / 'diagnostico.json').read_text())
    with (d / 'zona.dat').open() as f:
        n, m = map(int, f.readline().split())
        v = np.loadtxt(f, max_rows=n)
        t = np.loadtxt(f, dtype=int)
    tri = mtri.Triangulation(v[:, 0], v[:, 1], t)
    pa, pb = dg['psi_eje'], dg['psi_borde']
    eje = np.array([dg['R_eje'], dg['Z_eje']])
    fig, ax = plt.subplots(figsize=(5.6, 8), layout='constrained')
    ax.tricontour(tri, v[:, 2], levels=np.linspace(pb, pa, 14)[1:-1], colors='0.6', linewidths=.7)

    xs = [dg[k] for k in dg if k.startswith('punto_X_')]
    z_x = min((x[1] for x in xs if x[1] < eje[1]), default=None) if dg['tipo_frontera'] == 'desviado' else None
    lazos, eps = [], 1e-6
    while eps <= 1e-2:
        cs = ax.tricontour(tri, v[:, 2], levels=[pb + eps * (pa - pb)], colors='none')
        lazos = [s for s in cs.allsegs[0] if len(s) > 3 and Ruta(s).contains_point(eje)]
        if lazos and (z_x is None or max(lazos, key=len)[:, 1].min() >= z_x - 1e-3):
            break
        eps *= 10
    if lazos:
        print(f'LCFS extraída con ε = {eps:.0e}')
        lcfs = max(lazos, key=len)
        ax.plot(lcfs[:, 0], lcfs[:, 1], color='#c0392b', lw=2, label='LCFS')
        np.savetxt(d / 'lcfs.csv', lcfs, delimiter=',', header='R_m,Z_m', comments='')
        print(f'LCFS: R {lcfs[:, 0].min():.4f}–{lcfs[:, 0].max():.4f} m, Z {lcfs[:, 1].min():.4f}–{lcfs[:, 1].max():.4f} m')
    for nombre, estilo in (('geometria_pared.csv', '-'), ('geometria_divertor.csv', '-')):
        g = np.loadtxt(BASE.parent / 'datos_entrada' / nombre, delimiter=',', skiprows=1)
        ax.plot(g[:, 0], g[:, 1], estilo, color='k', lw=1.1, label='pared y divertor del modelo' if 'pared' in nombre else None)
    ax.scatter(*eje, c='#1f4e9c', s=40, zorder=5, label='eje (detector P1)')
    ax.scatter(dg['R_eje_suavizado'], dg['Z_eje_suavizado'], marker='+', c='#1f4e9c', s=80, zorder=5,
               label='eje (ajuste suavizado)')
    xs = [dg[k] for k in dg if k.startswith('punto_X_')]
    for x in xs:
        ax.scatter(x[0], x[1], marker='x', c='#e67e22', s=70, zorder=5)
    ax.scatter([], [], marker='x', c='#e67e22', label='punto X')
    c = dg['contacto']
    ax.scatter(c[0], c[1], marker='s', c='k', s=20, zorder=5,
               label='contacto más alto (inactivo)' if dg['tipo_frontera'] == 'desviado' else 'contacto (activo)')
    ax.set(aspect='equal', xlabel='R (m)', ylabel='Z (m)',
           title=f"Ip = {dg['ip_A'] / 1e6:.2f} MA, ψb−ψa = {dg['dpsi']:.3f} Wb/rad, {dg['tipo_frontera']}")
    ax.legend(loc='upper right', fontsize=6.5)
    fig.savefig(d / 'equilibrio.png', dpi=170)
    plt.close(fig)

    h = np.genfromtxt(d / 'historial.csv', delimiter=',', names=True, dtype=None, encoding=None)
    x = np.arange(len(h))
    fig, axs = plt.subplots(3, 1, figsize=(7.5, 7), sharex=True, layout='constrained')
    axs[0].semilogy(x, np.maximum(h['cambio'], 1e-12))
    axs[0].axhline(dg['tol'], color='k', ls=':', lw=.8)
    axs[0].set_ylabel('cambio relativo de ψ')
    axs[1].plot(x, h['Z_eje'])
    axs[1].axhline(dg['z_objetivo'], color='k', ls=':', lw=.8)
    axs[1].set_ylabel('Z del eje (m)')
    axs[2].plot(x, h['I_VS'] / 1e3)
    axs[2].set_ylabel('I_VS (kA)')
    axs[2].set_xlabel('iteración')
    for a in axs:
        fin = np.flatnonzero(h['fase'] == 'fin')
        if len(fin):
            a.axvspan(fin[0] - .5, fin[-1] + .5, color='0.9', lw=0)
    fig.suptitle('Convergencia (gris: iteraciones finales sin desplazamiento)', fontsize=9)
    fig.savefig(d / 'convergencia.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'resultados')
