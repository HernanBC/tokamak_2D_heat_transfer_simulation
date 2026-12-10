import argparse
import json
import os

import numpy as np
import pandas as pd

PIEZAS = ['FW', 'IVT', 'domo', 'OVT']
CONECTORES = ['conector_interior', 'conector_exterior']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--termico', required=True)
    ap.add_argument('--sol', required=True)
    ap.add_argument('--solidos', required=True)
    ap.add_argument('--salida', required=True)
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)

    pl = pd.read_csv(a.termico)
    se = pd.read_csv(a.sol)
    so = pd.read_csv(a.solidos)
    clave = lambda df: (df['t_s'] * 1e6).round().astype('int64')
    pl['k'], se['k'], so['k'] = clave(pl), clave(se), clave(so)
    d = so.merge(pl, on='k', suffixes=('', '_pl')).merge(se, on='k', suffixes=('', '_se'))
    if len(d) != len(so):
        raise SystemExit(f'Faltan instantes del historial de sólidos en la pieza 3 o 4 ({len(d)} de {len(so)})')
    t = d['t_s'].to_numpy()
    dt = np.diff(t)

    U_s = sum(d[f'U_{p}_J'] for p in PIEZAS).to_numpy()
    U_p = d['U_J'].to_numpy()
    U = U_p + U_s
    P_agua = sum(d[f'Pagua_{p}_W'] for p in PIEZAS).to_numpy() if 'Pagua_FW_W' in d else np.zeros(len(d))
    P_in_s = sum(d[f'Pb_{p}_W'] + d[f'Prad_{p}_W'] for p in PIEZAS).to_numpy()
    P_ext = (d['P_SOL_W'] + d['P_br_W']).to_numpy() - P_in_s
    fuente = (d['P_ohm_W'] + d['P_ECRH_W']).to_numpy()
    R = np.concatenate([[0], np.diff(U) - dt * (fuente - P_agua - P_ext)[1:]])


    dif_sol = np.abs(d['P_SOL_W'] - d['P_SOL_W_pl']).max()
    dif_br = np.abs(d['P_br_W'] - d['P_br_W_pl']).max()


    con = pd.DataFrame({'t_s': t})
    P_ext_serie = np.zeros(len(d))
    for c in CONECTORES:
        for m, col in (('magnetico', f'Pb_{c}_W'), ('radiativo', f'Prad_{c}_W')):
            P = d[col].to_numpy()
            con[f'P_{m}_{c}_W'] = P
            con[f'E_{m}_{c}_J'] = np.concatenate([[0], np.cumsum(dt * P[1:])])
            P_ext_serie += P
        con[f'E_total_{c}_J'] = con[f'E_magnetico_{c}_J'] + con[f'E_radiativo_{c}_J']
    sin_destino = d['Pb_sin_destino_W'].to_numpy() if 'Pb_sin_destino_W' in d else np.zeros(len(d))
    con['P_sin_destino_W'] = sin_destino
    P_ext_serie += sin_destino
    con['P_ext_W'] = P_ext
    con['E_ext_J'] = np.concatenate([[0], np.cumsum(dt * P_ext[1:])])
    con['P_ext_serie_pieza4_W'] = P_ext_serie
    con.to_csv(os.path.join(a.salida, 'conectores.csv'), index=False)

    integ = lambda P: np.concatenate([[0], np.cumsum(dt * P[1:])])
    b = pd.DataFrame({
        't_s': t, 'U_plasma_J': U_p, 'U_solidos_J': U_s, 'U_total_J': U,
        'P_ohm_W': d['P_ohm_W'], 'P_ECRH_W': d['P_ECRH_W'], 'P_agua_W': P_agua, 'P_ext_W': P_ext,
        'P_SOL_W': d['P_SOL_W'], 'P_br_W': d['P_br_W'],
        'E_fuentes_J': integ(fuente), 'E_agua_J': integ(P_agua), 'E_ext_J': integ(P_ext),
        'residuo_J': R, 'residuo_acumulado_J': np.cumsum(R),
        'residuo_plasma_J': d['residuo_balance_J'],
    })
    for p in PIEZAS:
        b[f'U_{p}_J'] = d[f'U_{p}_J']
        if f'Pagua_{p}_W' in d:
            b[f'Pagua_{p}_W'] = d[f'Pagua_{p}_W']
    b.to_csv(os.path.join(a.salida, 'balance_global.csv'), index=False)

    fin = len(t) - 1
    resumen = {
        't_inicio_s': float(t[0]), 't_final_s': float(t[-1]), 'pasos': int(len(t) - 1),
        'U_plasma_inicial_J': float(U_p[0]), 'U_plasma_final_J': float(U_p[fin]),
        'U_solidos_final_J': float(U_s[fin]),
        'E_fuentes_J': float(b['E_fuentes_J'].iloc[fin]), 'E_agua_J': float(b['E_agua_J'].iloc[fin]),
        'E_ext_J': float(b['E_ext_J'].iloc[fin]),
        'cierre_J': float(U[fin] - U[0] - (b['E_fuentes_J'] - b['E_agua_J'] - b['E_ext_J']).iloc[fin]),
        'peor_residuo_paso_J': float(np.abs(R).max()),
        'peor_residuo_relativo': float((np.abs(R[1:]) / np.maximum(dt * fuente[1:], 1)).max()),
        'diferencia_max_P_SOL_plasma_vs_pieza4_W': float(dif_sol),
        'diferencia_max_P_br_plasma_vs_pieza4_W': float(dif_br),
        'diferencia_max_P_ext_solidos_vs_pieza4_W': float(np.abs(P_ext - P_ext_serie).max()),
        'conectores': {c: {'E_magnetica_J': float(con[f'E_magnetico_{c}_J'].iloc[fin]),
                           'E_radiativa_J': float(con[f'E_radiativo_{c}_J'].iloc[fin]),
                           'E_total_J': float(con[f'E_total_{c}_J'].iloc[fin]),
                           'P_final_W': float(con[f'P_magnetico_{c}_W'].iloc[fin] + con[f'P_radiativo_{c}_W'].iloc[fin])}
                       for c in CONECTORES},
    }
    with open(os.path.join(a.salida, 'resumen_balance.json'), 'w') as f:
        json.dump(resumen, f, indent=1, ensure_ascii=False)
    print(json.dumps(resumen, indent=1, ensure_ascii=False))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    a0 = ax[0]
    a0.plot(t, U_p / 1e6, label='U plasma')
    a0.plot(t, U_s / 1e6, label='Σ U sólidos')
    a0.plot(t, U / 1e6, 'k', label='U total')
    a0.plot(t, U[0] / 1e6 + (b['E_fuentes_J'] - b['E_agua_J'] - b['E_ext_J']) / 1e6, 'r--', lw=1,
            label='U(t₀) + ∫(P_ohm + P_ECRH − P_agua − P_ext) dt')
    a0.set(xlabel='t (s)', ylabel='MJ', title='Energía del conjunto (§12.2)')
    a0.legend(fontsize=8)
    a1 = ax[1]
    for y, n in ((fuente, 'P_ohm + P_ECRH'), (P_agua, 'Σ P_agua'), (P_ext, 'P_ext (conectores)'),
                 (d['P_SOL_W'], 'P_SOL'), (d['P_br_W'], 'P_br')):
        a1.plot(t, np.asarray(y) / 1e6, label=n)
    a1.set(xlabel='t (s)', ylabel='MW', title='Potencias')
    a1.legend(fontsize=8)
    a2 = ax[2]
    a2.semilogy(t[1:], np.abs(R[1:]).clip(1e-12), 'k', lw=0.8, label='|R_m| del conjunto')
    a2.semilogy(t[1:], np.abs(d['residuo_balance_J'].to_numpy()[1:]).clip(1e-12), 'C1', lw=0.8, label='|residuo| del plasma (pieza 3)')
    a2.set(xlabel='t (s)', ylabel='J', title='Residuo por paso')
    a2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.salida, 'balance_global.png'), dpi=120)


if __name__ == '__main__':
    main()
