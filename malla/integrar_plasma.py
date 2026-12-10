import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ID_PLASMA = 8


def leer_msh(ruta):
    txt = Path(ruta).read_text().split('\n')
    if txt[1].split()[0] != '2.2':
        raise ValueError('Se espera Gmsh 2.2')
    i = txt.index('$PhysicalNames')
    nombres = txt[i + 2:i + 2 + int(txt[i + 1])]
    i = txt.index('$Nodes')
    n = int(txt[i + 1])
    nodos = {}
    for l in txt[i + 2:i + 2 + n]:
        k, x, y, z = l.split()
        nodos[int(k)] = (float(x), float(y), float(z))
    j = txt.index('$Elements')
    elems = [list(map(int, l.split())) for l in txt[j + 2:j + 2 + int(txt[j + 1])]]
    return nombres, nodos, elems


def lazo_borde(triangulos):

    cnt = Counter()
    for v in triangulos:
        for a, b in ((v[0], v[1]), (v[1], v[2]), (v[2], v[0])):
            cnt[tuple(sorted((a, b)))] += 1
    ady = defaultdict(list)
    for (a, b), c in cnt.items():
        if c == 1:
            ady[a].append(b)
            ady[b].append(a)
    if any(len(v) != 2 for v in ady.values()):
        raise ValueError('El borde del vacío no es una curva simple')
    inicio = next(iter(ady))
    lazo, previo, actual = [inicio], None, inicio
    while True:
        siguiente = ady[actual][0] if ady[actual][0] != previo else ady[actual][1]
        if siguiente == inicio:
            break
        lazo.append(siguiente)
        previo, actual = actual, siguiente
    if len(lazo) != len(ady):
        raise ValueError('El borde del vacío tiene más de un lazo; este script supone uno solo')
    return lazo


def limpiar_lcfs(lazo, h):
    if np.hypot(*(lazo[0] - lazo[-1])) < 1e-9:
        lazo = lazo[:-1]
    out = [lazo[0]]
    for p in lazo[1:]:
        if np.hypot(*(p - out[-1])) >= 0.5 * h:
            out.append(p)
    if np.hypot(*(out[-1] - out[0])) < 0.5 * h:
        out.pop()
    return np.array(out)


def area_poligono(P):
    return 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--malla', default='tokamak_malla_gruesa_corregida.msh')
    ap.add_argument('--lcfs', default='lcfs.csv')
    ap.add_argument('--salida', default='tokamak_malla_con_plasma.msh')
    ap.add_argument('--plasma', help='malla alineada del plasma (plasma_alineado.npz de mallar_plasma_alineado.py); '
                    'si se da, el plasma no se malla con Gmsh y --lcfs se ignora')
    ap.add_argument('--anillos', default='anillos_plasma.csv', help='salida: anillo y rayo de cada nodo del plasma')
    ap.add_argument('--h-borde', type=float, default=20.0, help='tamaño junto a la LCFS (mm)')
    ap.add_argument('--h-interior', type=float, default=60.0, help='tamaño en el interior del plasma (mm)')
    ap.add_argument('--algoritmo', type=int, default=6, help='algoritmo 2D de Gmsh (6 Frontal-Delaunay, 5 Delaunay, 1 MeshAdapt)')
    ap.add_argument('--suavizado', type=int, default=10, help='pasadas de suavizado de Gmsh')
    ap.add_argument('--d-crecimiento', type=float, default=400.0, help='distancia a la pared en la que el vacío pasa de 4 mm a h_vacio_max (mm)')
    ap.add_argument('--h-vacio-max', type=float, default=80.0, help='tamaño máximo en el vacío fuera del plasma (mm)')
    a = ap.parse_args()
    import gmsh

    nombres, nodos, elems = leer_msh(a.malla)
    vac = [e for e in elems if e[1] == 2 and e[3] == 1]
    otros = [e for e in elems if not (e[1] == 2 and e[3] == 1)]
    if any(e[3] == ID_PLASMA for e in elems if e[1] == 2):
        raise ValueError(f'La malla ya tiene celdas con ID {ID_PLASMA}')
    lazo = lazo_borde([e[-3:] for e in vac])
    P = np.array([nodos[k][:2] for k in lazo])
    if area_poligono(P) < 0:
        lazo, P = lazo[::-1], P[::-1]
    alineado = np.load(a.plasma) if a.plasma else None
    if alineado is not None:
        an = alineado['anillo']
        borde = np.flatnonzero(an == an.max())
        borde = borde[np.argsort(alineado['rayo'][borde])]          
        lcfs = alineado['nodos'][borde] * 1000.0
    else:
        lcfs = limpiar_lcfs(np.loadtxt(a.lcfs, delimiter=',', skiprows=1) * 1000.0, a.h_borde)
    if area_poligono(lcfs) < 0:
        lcfs = lcfs[::-1]
        if alineado is not None:
            borde = borde[::-1]
    from matplotlib.path import Path as Ruta
    if not Ruta(P).contains_points(lcfs).all():
        raise ValueError('La LCFS no está dentro de la región de vacío')

    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.model.add('vacio_y_plasma')
    g = gmsh.model.geo
    largo = np.hypot(*(np.roll(P, -1, axis=0) - P).T)
    lc_nodo = 0.5 * (largo + np.roll(largo, 1))
    pts = [g.addPoint(x, y, 0, float(h)) for (x, y), h in zip(P, lc_nodo)]
    lineas = [g.addLine(pts[k], pts[(k + 1) % len(pts)]) for k in range(len(pts))]
    pl = [g.addPoint(x, y, 0, a.h_borde) for x, y in lcfs]
    ll = [g.addLine(pl[k], pl[(k + 1) % len(pl)]) for k in range(len(pl))]
    c_vac, c_lcfs = g.addCurveLoop(lineas), g.addCurveLoop(ll)
    s_vac = g.addPlaneSurface([c_vac, c_lcfs])
    s_pla = None if alineado is not None else g.addPlaneSurface([c_lcfs])
    g.synchronize()
    for l in lineas + (ll if alineado is not None else []):
        gmsh.model.mesh.setTransfiniteCurve(l, 2)  

    f = gmsh.model.mesh.field
    f.add('Distance', 1)
    f.setNumbers(1, 'CurvesList', ll)
    f.add('Threshold', 2)
    f.setNumber(2, 'InField', 1)
    f.setNumber(2, 'SizeMin', a.h_borde)
    f.setNumber(2, 'SizeMax', a.h_interior)
    f.setNumber(2, 'DistMin', 50.0)
    f.setNumber(2, 'DistMax', 600.0)
    f.add('Distance', 3)
    f.setNumbers(3, 'CurvesList', lineas)
    f.add('Threshold', 4)
    f.setNumber(4, 'InField', 3)
    f.setNumber(4, 'SizeMin', float(np.median(largo)))
    f.setNumber(4, 'SizeMax', a.h_vacio_max)
    f.setNumber(4, 'DistMin', 0.0)
    f.setNumber(4, 'DistMax', a.d_crecimiento)
    f.add('Min', 5)
    f.setNumbers(5, 'FieldsList', [2, 4])
    f.setAsBackgroundMesh(5)
    gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromPoints', 0)
    gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 0)
    gmsh.option.setNumber('Mesh.Algorithm', a.algoritmo)
    gmsh.option.setNumber('Mesh.Smoothing', a.suavizado)
    gmsh.model.mesh.generate(2)


    mapa = {}
    for p, k in zip(pts, lazo):
        t, c, _ = gmsh.model.mesh.getNodes(0, p)
        if len(t) != 1 or np.hypot(c[0] - nodos[k][0], c[1] - nodos[k][1]) > 1e-9:
            raise ValueError(f'El nodo original {k} no se conservó')
        mapa[int(t[0])] = k
    mapa_lcfs = {}
    if alineado is not None:
        for p, k in zip(pl, borde):
            t_, _, _ = gmsh.model.mesh.getNodes(0, p)
            mapa_lcfs[int(t_[0])] = int(k)     
    etiquetas, coords, _ = gmsh.model.mesh.getNodes()
    xy = coords.reshape(-1, 3)[:, :2]
    siguiente = max(nodos) + 1
    nuevos = []
    id_alineado = {}
    if alineado is not None:  
        for k, (x, y) in enumerate(alineado['nodos'] * 1000.0):
            id_alineado[k] = siguiente
            nuevos.append((siguiente, x, y))
            siguiente += 1
    for t, (x, y) in zip(etiquetas, xy):
        if int(t) in mapa_lcfs:
            mapa[int(t)] = id_alineado[mapa_lcfs[int(t)]]
        elif int(t) not in mapa:
            mapa[int(t)] = siguiente
            nuevos.append((siguiente, x, y))
            siguiente += 1
    if len(set(mapa.values()) & set(lazo)) != len(lazo):
        raise ValueError('No todos los nodos del borde del vacío se conservaron')
    tri = {}
    superficies = ((s_vac, 1),) if alineado is not None else ((s_vac, 1), (s_pla, ID_PLASMA))
    for sup, fisico in superficies:
        _, _, conect = gmsh.model.mesh.getElements(2, sup)
        tri[fisico] = [[mapa[int(v)] for v in t] for t in np.asarray(conect[0]).reshape(-1, 3)]
    gmsh.finalize()
    if alineado is not None:
        tri[ID_PLASMA] = [[id_alineado[int(v)] for v in t] for t in alineado['triangulos']]
        with open(a.anillos, 'w') as f:
            f.write('R_m,Z_m,anillo,rayo\n')
            for (x, y), k, j in zip(alineado['nodos'], alineado['anillo'], alineado['rayo']):
                f.write(f'{x:.17g},{y:.17g},{k},{j}\n')


    usados_vac_viejo = {v for e in vac for v in e[-3:]}
    interiores_viejos = usados_vac_viejo - set(lazo)
    nodos_out = {k: v for k, v in nodos.items() if k not in interiores_viejos}
    for k, x, y in nuevos:
        nodos_out[k] = (x, y, 0.0)
    elem_max = max(e[4] for e in elems)
    lineas_out = []
    nid = 0
    for e in otros:  
        nid += 1
        lineas_out.append(' '.join(map(str, [nid] + e[1:])))
    for fisico, elemental in ((1, elem_max + 1), (ID_PLASMA, elem_max + 2)):
        for t in tri[fisico]:
            nid += 1
            lineas_out.append(f'{nid} 2 2 {fisico} {elemental} {t[0]} {t[1]} {t[2]}')
    nombres_out = nombres + [f'2 {ID_PLASMA} "Plasma"']
    with open(a.salida, 'w') as out:
        out.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n')
        out.write(f'$PhysicalNames\n{len(nombres_out)}\n' + '\n'.join(nombres_out) + '\n$EndPhysicalNames\n')
        out.write(f'$Nodes\n{len(nodos_out)}\n')
        for k in sorted(nodos_out):
            x, y, z = nodos_out[k]
            out.write(f'{k} {x:.17g} {y:.17g} {z:.17g}\n')
        out.write(f'$EndNodes\n$Elements\n{len(lineas_out)}\n' + '\n'.join(lineas_out) + '\n$EndElements\n')
    print(f'Vacío original: {len(vac)} triángulos. Nuevo: vacío {len(tri[1])}, plasma {len(tri[ID_PLASMA])} '
          f'triángulos; {len(nuevos)} nodos nuevos, {len(interiores_viejos)} nodos interiores del vacío eliminados')
    print(f'LCFS: {len(lcfs)} vértices. Malla escrita en {a.salida}' + (f'; anillos en {a.anillos}' if alineado is not None else ''))


if __name__ == '__main__':
    main()
