# -*- coding: utf-8 -*-
"""
figuras_y_datos_adicionales.py  (junto a metricas_espectros.py)
Solo genera lo que hay que AÑADIR a la tesis para señalar la comparacion:
  1) Figura por fuente: espectros superpuestos + diferencia relativa por bin con la banda +-delta*
        <OUT>/<fuente>_relative_difference.png / .pdf
  2) Datos que no dependen de la referencia: energia maxima simulada (extremo del espectro) y, en Cs137,
     posicion de las lineas de conversion del Ba-137m. Se imprimen en consola.
  3) Fila de la tabla (W, diferencia mediana, delta*) para comprobar que coincide con table_spectra_metrics.tex.
No re-simula nada: usa los CSV de energias ya simuladas y las curvas de referencia.
"""
import numpy as np
from scipy.interpolate import interp1d
from metricas_espectros import compara, resumen, figura_diferencia, datos_adicionales

RAIZ = 'C:/dat_2025'
FUENTES = {
    'Sr90':  dict(ev=1514000, ref=RAIZ + '/comp_spectr1/data122pp_Sr90.csv',  e_cut_keV=0.0,  log_y=False),
    'Cs137': dict(ev=3811000, ref=RAIZ + '/comp_spectr1/data112p1_Cs137.csv', e_cut_keV=50.0, log_y=True),
}
BIN_COMP = 50

for fuente, c in FUENTES.items():
    ev = c['ev']
    csv_sim = (RAIZ + '/gammas/data_%s_pixl_thickZ_2um_1level_0_100um_ev%d/data_%s_pixl_thickZ_2um_distSD_0mm_1level_csv_tar_bz/'
               'pixel0_SD0mm_%s_emit_electron.csv') % (fuente, ev, fuente, fuente)
    out = RAIZ + '/comp_spectr1/count_sim_%s_1f_0_ev%d' % (fuente, ev)
    e = np.atleast_1d(np.loadtxt(csv_sim, delimiter='\t', skiprows=1, usecols=[0]))
    ref = np.loadtxt(c['ref'], delimiter=',')
    ref = ref[np.argsort(ref[:, 0])]
    xnew = np.linspace(ref[:, 0].min(), ref[:, 0].max(), 2400, endpoint=True)
    ref_x, ref_y = xnew, interp1d(ref[:, 0], ref[:, 1])(xnew)

    r = compara(e, ref_x, ref_y, bin_comp=BIN_COMP, e_cut_keV=c['e_cut_keV'])
    print(resumen(r, fuente))
    fd = figura_diferencia(r, fuente, out + '/' + fuente + '_relative_difference', log_y=c['log_y'])
    m = r['metricas']
    print('FILA DE TABLA:  %s & %.1f & %.0f & %.0f \\\\' % (fuente, m['wasserstein_keV'], 100 * m['rel_med'], 100 * r['delta_star']))
    print('Figura:', out + '/' + fuente + '_relative_difference.png', fd)
    d = datos_adicionales(e, fuente)
    print('DATOS ADICIONALES %s: electrones = %d, energia maxima simulada = %.4f MeV' % (fuente, d['n_electrones'], d['emax_MeV']))
    if 'lineas_keV' in d:
        print('   lineas de conversion halladas (keV):', ', '.join('%.1f' % x for x in d['lineas_keV']), ' (esperadas: 624.2 K, 655.7 L)')
    print()
