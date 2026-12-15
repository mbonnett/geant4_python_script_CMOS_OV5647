# -*- coding: utf-8 -*-
"""
adc_pulls_datos_vs_sim.py   (equivalente al grafico 'Counts vs (data - sim)/sigma' de prom_ADC_plot_obs_vs_sim...)
Lee los .npy de C:\\nov_2026\\data_adc_1bin y calcula, para Sr90 y Cs137,
   pull = (datos - (1+eta) * sim) / sqrt(datos + err_sim^2)      con eta ajustado (nuisance, prior de actividad 20 %)
para los dos errores de la simulacion (legacy = Eq. 5.6, sem = Eq. 5.6b) y dos rangos de ADC, y reporta media y sigma
SIN truncar, con corte simetrico |p|<=3 y con el filtro [FIT_XMIN, FIT_XMAX] que usaba antes.
IMPORTANTE: el histograma de pulls tiene su propio numero de bins (BINS_PULL). En la figura que me enviaron, con bin_hist=1
se dibujo UN SOLO bin (por eso el rectangulo plano de ~890 cuentas): bin_hist es para el eje ADC, no para los pulls.
Salida: <carpeta>\\plots_jurado\\ adc_pulls_{legacy|sem}.png y adc_pulls_resumen.txt
"""
import os, numpy as np
import matplotlib
if os.environ.get('MPLBACKEND') is None and not os.environ.get('DISPLAY') and os.name != 'nt':
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm
import adc1bin_io as io

FUENTES = ['Sr90', 'Cs137']; COLORES = {'Sr90': 'C0', 'Cs137': '0.45'}
RANGOS_ADC = [(100.0, 1024.0), (100.0, 1000.0)]    # (a_min, a_max); el segundo evita el pico de saturacion
FIT_XMIN, FIT_XMAX = -9.0, 2.0                     # filtro que usaba antes (recorta la cola positiva)
BINS_PULL = 50                                     # numero de bins del histograma de pulls
HIST_RANGE = (-6.0, 6.0)
ACTIVITY_UNC = 0.2
font = 16

out = io.OUT; os.makedirs(out, exist_ok=True)
datos = {f: io.cargar_fuente(f) for f in FUENTES}
L = ['pull = (datos - (1+eta) sim)/sigma ; eta con prior de actividad %.0f %%. media/err = std/sqrt(n) ingenuo (bins contiguos correlacionados).' % (100 * ACTIVITY_UNC),
     'sigma de pull = sqrt(datos + err_sim^2) ; err_sim: legacy = sqrt(std^2+media), sem = std/sqrt(N-1)', '']


def pulls(d, mode, a_lo, a_hi):
    es = io.err_sim(d['sim_mean'], d['sim_std_pop'], d['n_runs'], mode)
    sel = (d['ctr'] > a_lo) & (d['ctr'] <= a_hi)
    o, s, e = d['obs'][sel], d['sim_mean'][sel], es[sel]
    eta, eeta = io.eta_nuisance(o, s, np.sqrt(o), e, ACTIVITY_UNC)
    v = o + e ** 2; m = v > 0
    return eta, ((o[m] - (1 + eta) * s[m]) / np.sqrt(v[m]))


def stats(p):
    mu, sd = norm.fit(p); n = len(p)
    return n, mu, sd, mu / (sd / np.sqrt(n))


for mode in ('legacy', 'sem'):
    for (a_lo, a_hi) in RANGOS_ADC:
        fig = None
        L.append('--- error MC = %s ; ADC %g-%g ---' % (mode, a_lo, a_hi))
        if (a_lo, a_hi) == RANGOS_ADC[0]:
            plt.rcParams.update({'font.size': font}); fig, ax = plt.subplots(figsize=(11, 7))
        for f in FUENTES:
            eta, p = pulls(datos[f], mode, a_lo, a_hi)
            sets = {'todos (sin truncar)': p, 'simetrico |p|<=3': p[np.abs(p) <= 3],
                    'filtro [%g,%g]' % (FIT_XMIN, FIT_XMAX): p[(p >= FIT_XMIN) & (p <= FIT_XMAX)]}
            for k, v in sets.items():
                n, mu, sd, z = stats(v)
                L.append('%-6s eta=%+.3f  %-22s n=%4d  media=%+.3f  sigma=%.3f  media/err=%+.1f' % (f, eta, k, n, mu, sd, z))
            if fig is not None:
                h = ax.hist(p, bins=BINS_PULL, range=HIST_RANGE, histtype='step', lw=2.5, color=COLORES[f], alpha=0.8, label=f)
                sel = sets['simetrico |p|<=3']; n, mu, sd, z = stats(sel)
                xs = np.linspace(*HIST_RANGE, 400); bw = (HIST_RANGE[1] - HIST_RANGE[0]) / BINS_PULL
                ax.plot(xs, n * bw * norm.pdf(xs, mu, sd), '--', lw=2.5, color=COLORES[f],
                        label=r'$\mu$ = %.2f, $\sigma$ = %.2f  (|p|$\leq$3)' % (mu, sd))
        if fig is not None:
            ax.set_xlabel(r'$\frac{(data - sim)}{\sigma}$'); ax.set_ylabel('Counts'); ax.legend(fontsize=font - 2)
            ax.set_title('error MC = %s ; ADC %g-%g' % (mode, a_lo, a_hi), fontsize=font - 2)
            fig.savefig(os.path.join(out, 'adc_pulls_%s.png' % mode), dpi=150, bbox_inches='tight')
    L.append('')
txt = '\n'.join(L) + '\n'; print(txt)
open(os.path.join(out, 'adc_pulls_resumen.txt'), 'w', encoding='utf-8').write(txt)
