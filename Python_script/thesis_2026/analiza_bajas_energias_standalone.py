# -*- coding: utf-8 -*-
"""
analiza_bajas_energias_standalone.py  (junto a metricas_espectros.py)
Analiza la componente de baja energia de Cs137 con las energias YA simuladas (no re-simula) y escribe el parrafo de [4-8].
El chi2 del espectro completo se CALCULA aqui (antes estaba fijo en 32.4/47/0.69/0.95, que ademas venia de una simulacion
escalada por ~1.37 por la normalizacion trapezoidal).
"""
import numpy as np
from scipy.interpolate import interp1d
from metricas_espectros import analiza_bajas_energias, compara, resumen

csv_sim = r'C:/dat_2025/gammas/data_Cs137_pixl_thickZ_2um_1level_0_100um_ev3811000/' \
          r'data_Cs137_pixl_thickZ_2um_distSD_0mm_1level_csv_tar_bz/pixel0_SD0mm_Cs137_emit_electron.csv'
# Cabecera del csv: si alguna columna indica el proceso creador / la particula madre, el origen de los electrones
# de baja energia se puede DEMOSTRAR en vez de decir "es consistente con". Copiar esta linea en la respuesta.
print('CABECERA csv:', open(csv_sim, encoding='utf-8', errors='replace').readline().strip())
e = np.atleast_1d(np.loadtxt(csv_sim, delimiter='\t', skiprows=1, usecols=[0]))

# Referencia: MISMO archivo que usa el script principal para Cs137
ref = np.loadtxt(r'C:/dat_2025/comp_spectr1/data112p1_Cs137.csv', delimiter=',')
ref_energy, ref_counts = ref[np.argsort(ref[:, 0]), 0], ref[np.argsort(ref[:, 0]), 1]
xnew = np.linspace(ref_energy.min(), ref_energy.max(), 2400, endpoint=True)
ref_x, ref_y = xnew, interp1d(ref_energy, ref_counts)(xnew)

OUT = r'C:/dat_2025/comp_spectr1/count_sim_Cs137_1f_0_ev3811000'
analiza_bajas_energias(e, ref_x=ref_x, ref_y=ref_y, bin_comp=50, e_cut_keV=50.0, outdir=OUT)   # chi2 completo: calculado
print(resumen(compara(e, ref_x, ref_y, bin_comp=50, e_cut_keV=50.0), 'Cs137 con corte 50 keV'))
