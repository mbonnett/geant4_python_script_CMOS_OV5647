# -*- coding: utf-8 -*-
"""
adc_pixeles_datos_vs_sim.py   (equivalente al grafico 'numero de pixeles vs ADC' de prom_comp_plot_sim_obs...)
Lee los .npy de C:\\nov_2026\\data_adc_1bin y dibuja, para Sr90 y Cs137: datos, simulacion (con banda de error de la media) y
fondo, en escala log; debajo, la razon datos/simulacion rebineada. Marca el corte de 100 ADC y las dos posiciones de saturacion:
la de la simulacion (1023) y la de los datos (1023 - pedestal), que NO coinciden.
Uso:  python adc_pixeles_datos_vs_sim.py          (o  set ADC1BIN_DIR=D:\\otra\\carpeta  antes)
Salida: <carpeta>\\plots_jurado\\ (o ADC1BIN_OUT) adc_pixeles_datos_vs_sim.png  y  adc_resumen_totales.txt
"""
import os, numpy as np
import matplotlib
if os.environ.get('MPLBACKEND') is None and not os.environ.get('DISPLAY') and os.name != 'nt':
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
import adc1bin_io as io

FUENTES = ['Sr90', 'Cs137']
ADC_CORTE = 100.0
REBIN_RATIO = 20          # bins consecutivos que se agrupan en la razon datos/sim
MODE_BANDA = 'sem'        # error de la banda de la simulacion: 'sem' o 'legacy'
PED = 11.6                # pedestal medio de fondo (ADC) de la tesis
font = 15

out = io.OUT; os.makedirs(out, exist_ok=True)
plt.rcParams.update({'font.size': font})
fig, ax = plt.subplots(2, 2, figsize=(16, 9.5), sharex='col', gridspec_kw=dict(height_ratios=[3, 1.2], hspace=0.05))
L = ['Resumen de totales por encima de %g ADC (cuentas de pixeles en 1000 frames)' % ADC_CORTE, '']
for j, f in enumerate(FUENTES):
    d = io.cargar_fuente(f)
    c, e = d['ctr'], d['edges']; w = np.diff(e)
    es = io.err_sim(d['sim_mean'], d['sim_std_pop'], d['n_runs'], MODE_BANDA)
    a = ax[0, j]
    a.step(c, d['obs'] / w, where='mid', color='k', lw=1.3, label='datos')
    a.step(c, d['sim_mean'] / w, where='mid', color='C0', lw=1.3, label='simulacion')
    a.fill_between(c, np.maximum((d['sim_mean'] - es) / w, 1e-1), (d['sim_mean'] + es) / w, step='mid', color='C0', alpha=0.25, lw=0)
    if d['bg'] is not None:
        bgc = d['bg']['counts'].astype(float); eb = np.asarray(d['bg']['bins'], float)
        a.step(io.centros(eb), bgc / np.diff(eb), where='mid', color='0.55', lw=1.0, label='fondo (sin fuente)')
    a.axvline(ADC_CORTE, color='C3', ls=':', lw=1.5, label='corte %g ADC' % ADC_CORTE)
    a.axvline(1023, color='C0', ls='--', lw=1.0, label='saturacion sim (1023)')
    pico = io.pico_saturacion(d['obs'], e)
    a.axvline(pico, color='k', ls='--', lw=1.0, label='saturacion datos (%.0f)' % pico)
    a.set_yscale('log'); a.set_ylim(0.3, 3 * (d['obs'][c > 1] / w[c > 1]).max()); a.set_xlim(0, 1030); a.set_title(f)   # el bin 0 (5e9 pixeles a cero) queda fuera de escala
    if j == 0: a.set_ylabel('numero de pixeles por ADC')
    a.legend(fontsize=font - 3, loc='upper right')
    # razon rebineada
    m = (c > ADC_CORTE)
    n = (m.sum() // REBIN_RATIO) * REBIN_RATIO
    idx = np.nonzero(m)[0][:n]
    O = d['obs'][idx].reshape(-1, REBIN_RATIO).sum(1); S = d['sim_mean'][idx].reshape(-1, REBIN_RATIO).sum(1)
    ES = np.sqrt((es[idx] ** 2).reshape(-1, REBIN_RATIO).sum(1)); C = c[idx].reshape(-1, REBIN_RATIO).mean(1)
    r = O / S; er = r * np.sqrt(1.0 / np.maximum(O, 1) + (ES / S) ** 2)
    b = ax[1, j]; b.errorbar(C, r, er, fmt='o', ms=3, color='k', lw=0.8)
    b.axhline(1, color='C0', lw=1); b.axvline(pico, color='k', ls='--', lw=0.8); b.axvline(1023, color='C0', ls='--', lw=0.8)
    b.set_ylim(0, 2); b.set_xlabel('ADC'); 
    if j == 0: b.set_ylabel('datos / sim')
    # totales
    mm = c > ADC_CORTE
    No, Ns = d['obs'][mm].sum(), d['sim_mean'][mm].sum()
    L.append('%-6s  N(>%g) datos = %.0f   sim = %.1f   datos/sim - 1 = %+.3f +/- %.3f   (picos de saturacion: datos %.1f, sim %.1f; diferencia %.1f ADC; pedestal tesis %.1f)'
             % (f, ADC_CORTE, No, Ns, No / Ns - 1, (No / Ns) * np.sqrt(1.0 / No + np.sum(es[mm] ** 2) / Ns ** 2),
                pico, io.pico_saturacion(d['sim_mean'], e), io.pico_saturacion(d['sim_mean'], e) - pico, PED))
    for lo, hi in [(100, 150), (150, 250), (250, 400), (400, 700), (700, 1000), (1000, 1024)]:
        k = (c >= lo) & (c < hi); L.append('        %4d-%4d  datos/sim = %.3f' % (lo, hi, d['obs'][k].sum() / max(d['sim_mean'][k].sum(), 1)))
fig.savefig(os.path.join(out, 'adc_pixeles_datos_vs_sim.png'), dpi=150, bbox_inches='tight')
txt = '\n'.join(L) + '\n'; print(txt)
open(os.path.join(out, 'adc_resumen_totales.txt'), 'w', encoding='utf-8').write(txt)
if matplotlib.get_backend().lower() != 'agg': plt.show()
