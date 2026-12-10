import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

SOLIDOS = {2, 3, 4, 5, 6, 7}
ID_CU, ID_W, ID_ACERO, ID_CUCRZR = 2, 5, 6, 7


def leer_msh(ruta):
    txt = Path(ruta).read_text().split('\n')
    if txt[1].split()[0] != '2.2':
        raise ValueError('Se espera Gmsh 2.2')
    i = txt.index('$PhysicalNames')
    nombres = txt[i + 1:i + 2 + int(txt[i + 1])]
    i = txt.index('$Nodes')
    n = int(txt[i + 1])
    nodos = {}
    for l in txt[i + 2:i + 2 + n]:
        k, x, y, z = l.split()
        nodos[int(k)] = (float(x), float(y), float(z))
    j = txt.index('$Elements')
    elems = [list(map(int, l.split())) for l in txt[j + 2:j + 2 + int(txt[j + 1])]]
    return nombres, nodos, elems


def aristas(t):
    return ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))


def componente_fw(tris):

    lados = defaultdict(list)
    for i, (m, t) in enumerate(tris):
        if m in SOLIDOS:
            for a, b in aristas(t):
                lados[tuple(sorted((a, b)))].append(i)
    comp = {}
    for i0, (m, _) in enumerate(tris):
        if m not in SOLIDOS or i0 in comp:
            continue
        pila, grupo = [i0], [i0]
        comp[i0] = i0
        while pila:
            i = pila.pop()
            for a, b in aristas(tris[i][1]):
                for o in lados[tuple(sorted((a, b)))]:
                    if o not in comp:
                        comp[o] = i0
                        pila.append(o)
                        grupo.append(o)
        if {tris[i][0] for i in grupo} == {2, 5, 6, 7}:
            return grupo
    raise ValueError('No se encontró la primera pared (materiales 2, 5, 6 y 7)')


def lazo_orientado(tris_region):

    cnt = Counter()
    for t in tris_region:
        for a, b in aristas(t):
            cnt[tuple(sorted((a, b)))] += 1
    sig = {}
    for t in tris_region:
        for a, b in aristas(t):
            if cnt[tuple(sorted((a, b)))] == 1:
                if a in sig:
                    raise ValueError('Borde no simple')
                sig[a] = b
    inicio = next(iter(sig))
    lazo, v = [inicio], sig[inicio]
    while v != inicio:
        lazo.append(v)
        v = sig[v]
    if len(lazo) != len(sig):
        raise ValueError('La región tiene más de un lazo de borde')
    return lazo


def dist_segmentos(p, A, B):

    d = B - A
    L2 = np.maximum((d * d).sum(1), 1e-300)
    out = np.empty(len(p))
    for i, q in enumerate(p):
        t = np.clip(((q - A) * d).sum(1) / L2, 0, 1)
        out[i] = np.sqrt((((A + t[:, None] * d) - q) ** 2).sum(1).min())
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--malla', default='tokamak_malla_alineada.msh')
    ap.add_argument('--salida', default='tokamak_malla_canales.msh')
    ap.add_argument('--celda', type=float, default=41.0, help='celda transversal de referencia (mm)')
    ap.add_argument('--lados-delantero', type=int, default=20)
    ap.add_argument('--lados-posterior', type=int, default=40)
    ap.add_argument('--holgura', type=float, default=1.0, help='ligamento mínimo con otros bordes (mm)')
    ap.add_argument('--tol-prof', type=float, default=0.5, help='tolerancia de profundidad del centro (mm)')
    ap.add_argument('--h-canal', type=float, default=1.6, help='tamaño junto a los canales (mm)')
    ap.add_argument('--h-max', type=float, default=6.0, help='tamaño lejos de los canales (mm)')
    ap.add_argument('--d-crecimiento', type=float, default=4.0, help='distancia en la que el tamaño pasa de h_canal a h_max (mm)')
    ap.add_argument('--algoritmo', type=int, default=6)
    a = ap.parse_args()
    import gmsh

    nombres, nodos, elems = leer_msh(a.malla)
    tri_idx = [k for k, e in enumerate(elems) if e[1] == 2]
    tris = [(elems[k][3], elems[k][-3:]) for k in tri_idx]
    fw = componente_fw(tris)
    fw_set = set(fw)
    XY = lambda k: np.array(nodos[k][:2])


    lados = defaultdict(list)
    for i, (m, t) in enumerate(tris):
        for x, y in aristas(t):
            lados[tuple(sorted((x, y)))].append(i)
    expuestas = []
    for i in fw:
        m, t = tris[i]
        for x, y in aristas(t):
            vec = [o for o in lados[tuple(sorted((x, y)))] if o != i]
            if vec and tris[vec[0]][0] not in SOLIDOS:
                expuestas.append((x, y))   
    sig = dict(expuestas)
    inicio = (set(sig) - set(sig.values())).pop()
    cadena = [inicio]
    while cadena[-1] in sig:
        cadena.append(sig[cadena[-1]])
    if len(cadena) != len(expuestas) + 1:
        raise ValueError('La cara expuesta de la FW no es una cadena simple')
    P = np.array([XY(k) for k in cadena])
    seg = np.diff(P, axis=0)
    largo = np.hypot(*seg.T)
    s_nodo = np.concatenate([[0], np.cumsum(largo)])
    L = s_nodo[-1]
    normal = np.stack([-seg[:, 1], seg[:, 0]], 1) / largo[:, None]  

    def punto(s, d):
        k = int(np.clip(np.searchsorted(s_nodo, s) - 1, 0, len(largo) - 1))
        return P[k] + (s - s_nodo[k]) / largo[k] * seg[k] + d * normal[k]

    N = int(round(L / a.celda))
    w = L / N
    canales = []   
    for c in range(N):
        sc = (c + 0.5) * w
        for x in (-8.0, 8.0):
            canales.append((punto(sc + x, 23.0), 5.0, ID_CUCRZR, 23.0, c, x))
        canales.append((punto(sc, 54.8), 11.0, ID_ACERO, 54.8, c, 0.0))


    reg = {m: [tris[i][1] for i in fw if tris[i][0] == m] for m in (ID_CUCRZR, ID_ACERO)}
    lazos = {m: lazo_orientado(reg[m]) for m in reg}
    segs = {m: (np.array([XY(k) for k in l]), np.array([XY(k) for k in np.roll(l, -1)])) for m, l in lazos.items()}

    centros = np.array([c[0] for c in canales])
    prof = dist_segmentos(centros, P[:-1], P[1:])
    ok = np.ones(len(canales), bool)
    motivo = [''] * len(canales)
    from matplotlib.path import Path as Ruta
    for m in reg:
        idx = [i for i, c in enumerate(canales) if c[2] == m]
        dentro = Ruta(segs[m][0]).contains_points(centros[idx])
        dist = dist_segmentos(centros[idx], *segs[m])
        for j, i in enumerate(idx):
            r = canales[i][1]
            if abs(prof[i] - canales[i][3]) > a.tol_prof:
                ok[i], motivo[i] = False, f'profundidad {prof[i]:.2f} mm'
            elif not dentro[j] or dist[j] < r + a.holgura:
                ok[i], motivo[i] = False, f'ligamento {dist[j] - r:.2f} mm con el borde del material'
    for i in range(len(canales)):         
        if not ok[i]:
            continue
        for j in range(i + 1, min(i + 9, len(canales))):
            if ok[j] and np.hypot(*(centros[i] - centros[j])) < canales[i][1] + canales[j][1] + a.holgura:
                ok[j], motivo[j] = False, 'se superpone con otro canal'
    omitidos = [(canales[i][4], canales[i][5], canales[i][2], motivo[i], centros[i].tolist())
                for i in range(len(canales)) if not ok[i]]
    print(f'FW: L = {L:.3f} mm, {N} celdas de {w:.3f} mm; canales: {ok.sum()} de {len(canales)} '
          f'({sum(1 for i in range(len(canales)) if ok[i] and canales[i][2] == ID_CUCRZR)} delanteros, '
          f'{sum(1 for i in range(len(canales)) if ok[i] and canales[i][2] == ID_ACERO)} posteriores)')
    for o in omitidos:
        print(f'  omitido: celda {o[0]}, x = {o[1]:+.0f} mm, ID {o[2]}, ({o[4][0]:.1f}, {o[4][1]:.1f}) mm: {o[3]}')


    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('fw_canales')
    g = gmsh.model.geo
    punto_geo, linea_geo = {}, {}

    def pt(k):
        if k not in punto_geo:
            punto_geo[k] = g.addPoint(nodos[k][0], nodos[k][1], 0, a.h_max)
        return punto_geo[k]

    def ln(x, y):
        if (x, y) in linea_geo:
            return linea_geo[(x, y)]
        if (y, x) in linea_geo:
            return -linea_geo[(y, x)]
        linea_geo[(x, y)] = g.addLine(pt(x), pt(y))
        return linea_geo[(x, y)]

    bucle = {m: g.addCurveLoop([ln(l[i], l[(i + 1) % len(l)]) for i in range(len(l))]) for m, l in lazos.items()}
    huecos = {m: [] for m in reg}
    lineas_canal = []
    for i, (cen, r, m, _, _, _) in enumerate(canales):
        if not ok[i]:
            continue
        n = a.lados_delantero if m == ID_CUCRZR else a.lados_posterior
        th = 2 * np.pi * np.arange(n) / n
        rp = r * (np.pi / n) / np.sin(np.pi / n) 
        p = [g.addPoint(cen[0] + rp * np.cos(t), cen[1] + rp * np.sin(t), 0, a.h_canal) for t in th]
        ls = [g.addLine(p[k], p[(k + 1) % n]) for k in range(n)]
        lineas_canal += ls
        huecos[m].append(g.addCurveLoop(ls))
    sup = {m: g.addPlaneSurface([bucle[m]] + huecos[m]) for m in reg}
    g.synchronize()
    for l in list(linea_geo.values()) + lineas_canal:
        gmsh.model.mesh.setTransfiniteCurve(l, 2)   
    f = gmsh.model.mesh.field
    f.add('Distance', 1)
    f.setNumbers(1, 'CurvesList', lineas_canal)
    f.add('Threshold', 2)
    f.setNumber(2, 'InField', 1)
    f.setNumber(2, 'SizeMin', a.h_canal)
    f.setNumber(2, 'SizeMax', a.h_max)
    f.setNumber(2, 'DistMin', 0.0)
    f.setNumber(2, 'DistMax', a.d_crecimiento)
    f.setAsBackgroundMesh(2)
    gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 1)
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)
    gmsh.option.setNumber('Mesh.Algorithm', a.algoritmo)
    gmsh.model.mesh.generate(2)

    mapa = {}
    for k, p in punto_geo.items():
        t, c, _ = gmsh.model.mesh.getNodes(0, p)
        if len(t) != 1 or np.hypot(c[0] - nodos[k][0], c[1] - nodos[k][1]) > 1e-9:
            raise ValueError(f'El nodo original {k} no se conservó')
        mapa[int(t[0])] = k
    etiquetas, coords, _ = gmsh.model.mesh.getNodes()
    xy = coords.reshape(-1, 3)[:, :2]
    siguiente = max(nodos) + 1
    nuevos = []
    for t, (x, y) in zip(etiquetas, xy):
        if int(t) not in mapa:
            mapa[int(t)] = siguiente
            nuevos.append((siguiente, x, y))
            siguiente += 1
    nuevos_tri = {}
    for m, s in sup.items():
        _, _, conect = gmsh.model.mesh.getElements(2, s)
        nuevos_tri[m] = [[mapa[int(v)] for v in t] for t in np.asarray(conect[0]).reshape(-1, 3)]
    gmsh.finalize()

    viejos = {tri_idx[i] for i in fw if tris[i][0] in reg}
    usados_viejos = {v for k in viejos for v in elems[k][-3:]}
    fijos = set(lazos[ID_CUCRZR]) | set(lazos[ID_ACERO])
    otros_usados = {v for k, e in enumerate(elems) if k not in viejos for v in e[5:]}
    borrar = usados_viejos - fijos - otros_usados
    nodos_out = {k: v for k, v in nodos.items() if k not in borrar}
    for k, x, y in nuevos:
        nodos_out[k] = (x, y, 0.0)
    elem_max = max(e[4] for e in elems)
    out, nid = [], 0
    for k, e in enumerate(elems):
        if k in viejos:
            continue
        nid += 1
        out.append(' '.join(map(str, [nid] + e[1:])))
    for m, elemental in ((ID_CUCRZR, elem_max + 1), (ID_ACERO, elem_max + 2)):
        for t in nuevos_tri[m]:
            x0, x1, x2 = (np.array(nodos_out[v][:2]) for v in t)
            if (x1[0] - x0[0]) * (x2[1] - x0[1]) - (x2[0] - x0[0]) * (x1[1] - x0[1]) < 0:
                t = [t[0], t[2], t[1]]
            nid += 1
            out.append(f'{nid} 2 2 {m} {elemental} {t[0]} {t[1]} {t[2]}')
    with open(a.salida, 'w') as fo:
        fo.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n')
        fo.write('\n'.join(nombres) + '\n$EndPhysicalNames\n')
        fo.write(f'$Nodes\n{len(nodos_out)}\n')
        for k in sorted(nodos_out):
            x, y, z = nodos_out[k]
            fo.write(f'{k} {x:.17g} {y:.17g} {z:.17g}\n')
        fo.write(f'$EndNodes\n$Elements\n{len(out)}\n' + '\n'.join(out) + '\n$EndElements\n')


    todos = {**nodos, **nodos_out}
    area = lambda ts: sum(abs((todos[b][0] - todos[a_][0]) * (todos[c][1] - todos[a_][1]) -
                              (todos[c][0] - todos[a_][0]) * (todos[b][1] - todos[a_][1])) / 2
                          for a_, b, c in ts)
    resumen = {'longitud_cara_expuesta_mm': L, 'celdas': N, 'ancho_celda_mm': w,
               'canales_delanteros': int(sum(1 for i in range(len(canales)) if ok[i] and canales[i][2] == ID_CUCRZR)),
               'canales_posteriores': int(sum(1 for i in range(len(canales)) if ok[i] and canales[i][2] == ID_ACERO)),
               'omitidos': [{'celda': o[0], 'x_mm': o[1], 'material': o[2], 'motivo': o[3], 'centro_mm': o[4]}
                            for o in omitidos]}
    for m in reg:
        a0 = area(reg[m])
        a1 = area(nuevos_tri[m])
        n_h = len(huecos[m])
        r = 5.0 if m == ID_CUCRZR else 11.0
        lados_ = a.lados_delantero if m == ID_CUCRZR else a.lados_posterior
        rp = r * (np.pi / lados_) / np.sin(np.pi / lados_)
        a_hueco = n_h * 0.5 * lados_ * rp * rp * np.sin(2 * np.pi / lados_)
        resumen[f'ID{m}'] = {'triangulos_antes': len(reg[m]), 'triangulos_despues': len(nuevos_tri[m]),
                             'area_antes_mm2': a0, 'area_despues_mm2': a1, 'area_huecos_mm2': a_hueco,
                             'error_relativo_area': (a0 - a1 - a_hueco) / a0}
        print(f'ID {m}: {len(reg[m])} → {len(nuevos_tri[m])} triángulos; área {a0:.1f} → {a1:.1f} mm² '
              f'(+ huecos {a_hueco:.1f}; diferencia {(a0 - a1 - a_hueco) / a0:.2e})')
    Path(a.salida).with_suffix('.json').write_text(json.dumps(resumen, indent=1, ensure_ascii=False))
    with open(Path(a.salida).with_name('canales_fw.csv'), 'w') as fo:
        fo.write('celda,x_mm,material,R_m,Z_m,radio_m,profundidad_real_mm,incluido\n')
        for i, (cen, r, m, _, c, x) in enumerate(canales):
            fo.write(f'{c},{x:g},{m},{cen[0] / 1000:.9f},{cen[1] / 1000:.9f},{r / 1000:g},{prof[i]:.4f},{int(ok[i])}\n')
    print(f'Escrito {a.salida}: {len(nodos_out)} nodos, {len(out)} elementos')


if __name__ == '__main__':
    main()
