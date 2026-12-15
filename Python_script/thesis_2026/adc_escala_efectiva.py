# -*- coding: utf-8 -*-
"""
adc_escala_efectiva.py   -  factor de escala efectivo del eje ADC (s = K_nominal / K_real) con los .npy de C:\\nov_2026\\data_adc_1bin
Ajusta datos(a) ~ (1+eta) * sim(a/s) para pixeles entre A_LO y A_HI ADC, con eta en cuatro tratamientos:
   libre | prior de actividad 20 % | acotado a [-0.45, +0.20] | acotado a [-0.25, +0.15]
Con eta libre, s y eta son DEGENERADOS (el espectro por pixel es casi una ley de potencias): sale s ~ 3 con eta ~ -0.8, que no
es una solucion fisica. Lo informativo es el perfil de chi2(s) con eta acotado a lo razonable. Los intervalos son solo
estadisticos; la incertidumbre sistematica (difusion, Geant4, normalizacion) es mayor. No sustituye a la curva media-varianza.
Salida: <carpeta>\\plots_jurado\\ ajuste_escala_efectiva.txt y ajuste_escala_perfil.png
"""
import os, numpy as np
import matplotlib
if os.environ.get('MPLBACKEND') is None and not os.environ.get('DISPLAY') and os.name != 'nt':
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
import adc1bin_io as io
from ajuste_escala_adc import ajusta_escala, informe, K0

FUENTES = ['Sr90', 'Cs137']
VENTANAS = [(100, 600), (100, 900)]      # (A_LO, A_HI); A_HI<=900 evita el pico de saturacion; A_HI=600 admite s desde ~0.6
MODE_ERR = 'sem'                         # error de la simulacion: 'sem' o 'legacy'
PED_SAT = 11.6                           # pedestal para llevar la saturacion de la simulacion a 1023-PED (None = no corregir)
ESCENARIOS = [('eta libre', dict(activity_unc=None)),
              ('prior actividad 20%', dict(activity_unc=0.2)),
              ('eta en [-0.45,+0.20]', dict(activity_unc=None, eta_bounds=(-0.45, 0.20))),
              ('eta en [-0.25,+0.15]', dict(activity_unc=None, eta_bounds=(-0.25, 0.15)))]
font = 13

out = io.OUT; os.makedirs(out, exist_ok=True)
L = ['Estiramiento del eje ADC de la simulacion. K_nominal = %.2f e-/ADC. Error sim = %s. Saturacion de la sim llevada a 1023-%s.' % (K0, MODE_ERR, PED_SAT),
     'Solo error estadistico. K = 0.55 e-/ADC corresponde a s = %.2f.' % (K0 / 0.55), '']
plt.rcParams.update({'font.size': font})
fig, ax = plt.subplots(len(VENTANAS), len(FUENTES), figsize=(13, 4.6 * len(VENTANAS)), squeeze=False)
for j, f in enumerate(FUENTES):
    d = io.cargar_fuente(f)
    sim = io.sim_con_saturacion(d['sim_mean'], d['edges'], PED_SAT) if PED_SAT else d['sim_mean']
    var = io.err_sim(sim, d['sim_std_pop'], d['n_runs'], MODE_ERR) ** 2
    for i, (alo, ahi) in enumerate(VENTANAS):
        for nm, kw in ESCENARIOS:
            r = ajusta_escala(d['obs'], sim, None, d['n_runs'], edges_obs=d['edges'], edges_sim=d['edges'], a_lo=alo, a_hi=ahi, sim_var=var, **kw)
            L.append(informe(r, '%-6s ventana %d-%d  %-22s' % (f, alo, ahi, nm), s_ref=(1.0, K0 / 0.55)))
            ax[i, j].plot(r['s'], np.maximum(r['chi2'] - r['chi2_min'], 0.5), label=nm)
        L.append('')
        a = ax[i, j]; a.set_xscale('log'); a.set_yscale('log'); a.axvline(1, color='k', ls=':'); a.axvline(K0 / 0.55, color='C3', ls='--')
        a.set_title('%s  ADC %d-%d' % (f, alo, ahi)); a.set_xlabel('s = K nominal / K real'); a.set_ylabel(r'$\Delta\chi^2$')
        if i == 0 and j == 0: a.legend(fontsize=font - 3)
fig.tight_layout(); fig.savefig(os.path.join(out, 'ajuste_escala_perfil.png'), dpi=150)
txt = '\n'.join(L) + '\n'; print(txt)
open(os.path.join(out, 'ajuste_escala_efectiva.txt'), 'w', encoding='utf-8').write(txt)
