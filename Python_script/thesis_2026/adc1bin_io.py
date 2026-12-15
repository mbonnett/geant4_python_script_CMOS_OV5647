# -*- coding: utf-8 -*-
"""
adc1bin_io.py  -  lectura de los histogramas de ADC (.npy, diccionario {'bins','counts'}) de  C:\\nov_2026\\data_adc_1bin
Convenciones de nombre (las suyas):
   obs  : hist_adc_obs{Fuente}_tshld_5sig_bg.npy
   sim  : hist_adc_sim_{Fuente}_s{n}_Dg2_0_002k_1_75a_1_0zff_tshld_5sig_bg.npy     (n = 0..9, una corrida por archivo)
   fondo: hist_adc_bg_backgnd_tshld_5sig_bg.npy
OJO con los bordes de los bins: los archivos tienen 1016 bins (Sr90) y 1015 bins (Cs137) entre 0 y 1024, es decir
1.0079 y 1.0089 ADC por bin, no 1.000. Los scripts usan los bordes reales (no suponen indice = ADC).
La carpeta se puede cambiar con la variable de entorno ADC1BIN_DIR.
"""
import os, glob, re
import numpy as np

DIR = os.environ.get('ADC1BIN_DIR', r'C:\nov_2026\data_adc_1bin')
OUT = os.environ.get('ADC1BIN_OUT', os.path.join(DIR, 'plots_jurado'))   # carpeta de salida
SIM_TAG = os.environ.get('ADC1BIN_SIMTAG', 'Dg2_0_002k_1_75a_1_0zff')   # sufijo de la configuracion de difusion
N_RUNS_ASUMIDO = 10     # solo se usa si hay UN archivo de simulacion (ver cargar_fuente)


def _load(path):
    return np.load(path, allow_pickle=True).item()


def centros(edges):
    return 0.5 * (edges[1:] + edges[:-1])


def a_enteros(valores, edges, n_adc=1024, dividir_var=False):
    """Reconstruye un histograma por ADC ENTERO (0..n_adc-1) a partir de bins de 1.0079-1.0089 ADC.
    Cada bin contiene 1 o 2 enteros (los ~8 bins con 2 enteros salen con el doble de cuentas: picos artificiales de x2 cada
    ~113-127 bins, tanto en datos como en simulacion). Las cuentas del bin se reparten por igual entre sus enteros.
    Con dividir_var=True, 'valores' es una varianza y se reparte igual (var/n)."""
    out = np.zeros(n_adc)
    ent = np.arange(n_adc)
    for i in range(len(valores)):
        k = ent[(ent >= edges[i]) & (ent < edges[i + 1])]
        if len(k) == 0:
            continue
        out[k] += valores[i] / len(k)
    return out


ENTEROS = True      # True: devuelve histogramas por ADC entero (1024 bins exactos de 1 ADC, indice = ADC)


def cargar_fuente(fuente, directorio=None, enteros=None):
    """Devuelve dict: edges, ctr, obs, sim_mean, sim_std_pop, n_runs, sim_file_list, bg (o None).
    sim_std_pop usa divisor N (como sus scripts). Con un solo archivo de simulacion no hay dispersion entre corridas:
    se aproxima la corrida unica por Poisson (std^2 = media) y se ASUME N_RUNS_ASUMIDO corridas; se imprime un aviso."""
    d = directorio or DIR
    o = _load(os.path.join(d, 'hist_adc_obs%s_tshld_5sig_bg.npy' % fuente))
    fs = sorted(glob.glob(os.path.join(d, 'hist_adc_sim_%s_s[0-9]*_%s_tshld_5sig_bg.npy' % (fuente, SIM_TAG))),
                key=lambda p: int(re.search(r'_s(\d+)_', os.path.basename(p)).group(1)))
    if not fs:
        raise FileNotFoundError('no hay archivos de simulacion para %s en %s' % (fuente, d))
    runs = []
    for p in fs:
        s = _load(p)
        if not np.allclose(s['bins'], o['bins']):
            raise ValueError('bordes distintos entre datos y simulacion: ' + p)
        runs.append(s['counts'].astype(float))
    runs = np.array(runs)
    n = len(fs)
    if n == 1:
        print('AVISO %s: solo hay 1 archivo de simulacion (%s). Se aproxima la dispersion por Poisson y se asumen %d corridas.'
              % (fuente, os.path.basename(fs[0]), N_RUNS_ASUMIDO))
        mean = runs[0]; std = np.sqrt(mean); n_eff = N_RUNS_ASUMIDO
    else:
        mean = runs.mean(0); std = runs.std(0); n_eff = n
    e0 = np.asarray(o['bins'], float)
    use_int = ENTEROS if enteros is None else enteros
    if use_int:
        o_c = a_enteros(o['counts'].astype(float), e0)
        mean = a_enteros(mean, e0)
        std = np.sqrt(a_enteros(std ** 2, e0))      # la varianza de un bin doble se reparte (aprox.)
        e_int = np.arange(-0.5, 1024.5, 1.0)
        bgf0 = os.path.join(d, 'hist_adc_bg_backgnd_tshld_5sig_bg.npy')
        bg = _load(bgf0) if os.path.exists(bgf0) else None
        return dict(edges=e_int, ctr=centros(e_int), obs=o_c, sim_mean=mean, sim_std_pop=std, n_runs=n_eff, n_files=n, files=fs, bg=bg)
    bgf = os.path.join(d, 'hist_adc_bg_backgnd_tshld_5sig_bg.npy')
    bg = _load(bgf) if os.path.exists(bgf) else None
    e = np.asarray(o['bins'], float)
    return dict(edges=e, ctr=centros(e), obs=o['counts'].astype(float), sim_mean=mean, sim_std_pop=std,
                n_runs=n_eff, n_files=n, files=fs, bg=bg)


def err_sim(sim_mean, sim_std_pop, n_runs, mode):
    """'legacy' = sqrt(std^2 + media)  (Eq. 5.6);  'sem' = std/sqrt(N-1)  (Eq. 5.6b, error de la media)"""
    if mode == 'legacy':
        return np.sqrt(sim_std_pop ** 2 + sim_mean)
    if mode == 'sem':
        return sim_std_pop / np.sqrt(max(n_runs - 1, 1))
    raise ValueError(mode)


def eta_nuisance(obs, sim, e_obs, e_sim, activity_unc=0.2):
    v = e_obs ** 2 + e_sim ** 2
    m = v > 0
    x, y, w = sim[m], obs[m], v[m]
    den = np.sum(x ** 2 / w) + 1.0 / activity_unc ** 2
    eta = np.sum(x * (y - x) / w) / den
    return float(eta), float(1 / np.sqrt(den))


def sim_con_saturacion(counts, edges, ped=11.6, adc_sat=1023.0):
    """Aproxima en el HISTOGRAMA de la simulacion la cadena de los datos: en los datos el pixel saturado (raw=1023) queda en
    1023 - pedestal tras restar el fondo medio. Toda la masa de la simulacion por encima de adc_sat - ped se lleva al bin que
    contiene adc_sat - ped (el bin que contiene el corte se reparte proporcionalmente)."""
    c = np.asarray(counts, float).copy(); cut = adc_sat - ped
    ib = int(np.clip(np.searchsorted(edges, cut, side='right') - 1, 0, len(c) - 1))
    lo, hi = edges[ib], edges[ib + 1]
    frac_above = (hi - cut) / (hi - lo)
    mover = c[ib] * frac_above + c[ib + 1:].sum()
    c[ib] = c[ib] * (1 - frac_above); c[ib + 1:] = 0.0
    c[ib] += mover          # el pico de saturacion queda en el bin del corte
    return c


def pico_saturacion(obs, edges, a_min=950.0):
    c = centros(edges); m = c > a_min
    i = np.argmax(obs[m]); return float(c[m][i])
