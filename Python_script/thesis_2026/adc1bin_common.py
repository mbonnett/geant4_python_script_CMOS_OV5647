# -*- coding: utf-8 -*-
"""
Funciones comunes para los histogramas de ADC (bins ~1 ADC) en .npy tipo diccionario
{'bins': bordes (n+1), 'counts': cuentas (n)}, de datos (obs), simulacion (sim) y fondo (bg).

Carpeta por defecto: C:\\nov_2026\\data_adc_1bin  (se puede cambiar con --dir en cada script)

Nombres esperados (como en sus archivos):
  hist_adc_obs{Sr90|Cs137}_tshld_5sig_bg.npy
  hist_adc_bg_backgnd_tshld_5sig_bg.npy
  hist_adc_sim_{Sr90|Cs137}_s{N}_Dg2_0_002k_1_75a_1_0zff_tshld_5sig_bg.npy   (N = 0, 1, ... una por corrida MC)

NOTA SOBRE LOS BINS: los bordes de estos archivos son linspace(0, 1024, n+1) con n = 1016 (Sr90, bg) o 1015
(Cs137), es decir bins de 1.0079 y 1.0089 ADC y no exactamente 1 ADC. Como los valores de ADC son enteros,
8 bins (indices 127, 254, ..., 889) contienen 2 enteros y salen con el doble de cuentas, igual en datos y
simulacion (comparten bordes). No sesga el pull, pero se ve como picos regulares; use --drop-alias para excluirlos.
"""
import glob
import os
import re

import numpy as np
from scipy import stats
from scipy.optimize import minimize

DATA_DIR = r"C:\nov_2026\data_adc_1bin"
OBS_TAG = "tshld_5sig_bg"
SIM_TAG = "Dg2_0_002k_1_75a_1_0zff_tshld_5sig_bg"
ACTIVITY_UNC = 0.20


# ----------------------------------------------------------------------------- carga
def _load(path):
    d = np.load(path, allow_pickle=True).item()
    return np.asarray(d["bins"], float), np.asarray(d["counts"], float)


def load_obs(src, data_dir=DATA_DIR):
    return _load(os.path.join(data_dir, f"hist_adc_obs{src}_{OBS_TAG}.npy"))


def load_bg(data_dir=DATA_DIR):
    return _load(os.path.join(data_dir, f"hist_adc_bg_backgnd_{OBS_TAG}.npy"))


def load_sim_runs(src, data_dir=DATA_DIR, tag=SIM_TAG, expect=10, verbose=True):
    """Todas las corridas _s0, _s1, ... de la fuente. Devuelve (bordes, matriz [n_corridas, n_bins]).
    Avisa si el numero de corridas no es `expect` (0 = no comprobar) o si faltan indices."""
    files = glob.glob(os.path.join(data_dir, f"hist_adc_sim_{src}_s*_{tag}.npy"))
    if not files:
        raise FileNotFoundError(f"No hay simulaciones de {src} en {data_dir} con la etiqueta {tag}")
    num = lambda f: int(re.search(r"_s(\d+)_", os.path.basename(f)).group(1))
    files.sort(key=num)
    ids = [num(f) for f in files]
    if verbose:
        print(f"[{src}] simulaciones encontradas: {len(files)}  (_s{ids[0]} ... _s{ids[-1]})")
        if expect and len(files) != expect:
            print(f"[{src}] AVISO: se esperaban {expect} corridas y hay {len(files)}.")
        miss = sorted(set(range(max(ids) + 1)) - set(ids))
        if miss:
            print(f"[{src}] AVISO: faltan las corridas con indice {miss}.")
    edges, runs = None, []
    for f in files:
        e, c = _load(f)
        if edges is None:
            edges = e
        elif not np.allclose(e, edges):
            raise ValueError(f"{f}: bordes distintos a los de la primera corrida")
        runs.append(c)
    return edges, np.vstack(runs)


def save_txt(path, header, names, cols, fmt="%.6g"):
    """Tabla de texto separada por tabuladores; las lineas de cabecera empiezan con #. Se lee con np.loadtxt."""
    with open(path, "w", encoding="utf-8") as f:
        for h in header:
            f.write("# " + h + "\n")
        f.write("# " + "\t".join(names) + "\n")
        for i in range(len(cols[0])):
            f.write("\t".join(fmt % c[i] if np.isfinite(c[i]) else "nan" for c in cols) + "\n")


# ----------------------------------------------------------------------------- bins
def centers(edges):
    return 0.5 * (edges[1:] + edges[:-1])


def alias_mask(edges):
    """True para los bins que contienen exactamente 1 entero de ADC (False para los que contienen 2)."""
    ints = np.arange(0, int(np.ceil(edges[-1])) + 1)
    n = np.array([((ints >= edges[j]) & (ints < edges[j + 1])).sum() for j in range(len(edges) - 1)])
    return n == 1


def rebin_counts(edges, counts, new_edges):
    """Reparte las cuentas en nuevos bordes suponiendo densidad uniforme dentro de cada bin original."""
    cum = np.concatenate([[0.0], np.cumsum(counts, axis=-1)]) if counts.ndim == 1 else \
        np.hstack([np.zeros((counts.shape[0], 1)), np.cumsum(counts, axis=1)])
    if counts.ndim == 1:
        return np.diff(np.interp(new_edges, edges, cum))
    return np.vstack([np.diff(np.interp(new_edges, edges, row)) for row in cum])


def select_range(edges, counts, lo, hi=None, drop_alias=False):
    """Bins crudos con centro > lo (y <= hi). Devuelve (centros, cuentas, mascara)."""
    c = centers(edges)
    m = c > lo
    if hi is not None:
        m &= c <= hi
    if drop_alias:
        m &= alias_mask(edges)
    return c[m], counts[..., m], m


def prepare(edges, obs, sim_runs, lo=100.0, hi=None, nbins=0, drop_alias=False):
    """Devuelve x (centros), obs, sim_runs en el rango y con el binning pedido.
    nbins = 0: bins crudos (>lo); nbins > 0: nbins bins iguales entre lo y el borde superior (como bin_hist = 40)."""
    top = edges[-1] if hi is None else hi
    if nbins and nbins > 0:
        new = np.linspace(lo, top, nbins + 1)
        return centers(new), rebin_counts(edges, obs, new), rebin_counts(edges, sim_runs, new), new
    x, o, m = select_range(edges, obs, lo, hi, drop_alias)
    return x, o, sim_runs[:, m], None


# ----------------------------------------------------------------------------- errores y estadistica
def sim_mean_err(runs, err_mode="thesis"):
    """Media de las corridas y su incertidumbre estadistica (SIN el 20 %).
    thesis  : sqrt(std_pob^2 + media)  (definicion usada hasta ahora en los scripts)
    mean    : sqrt(s^2/N), varianza de la media de N corridas (s con N-1); si s=0 usa media/N
    poisson : sqrt(media)  (unica opcion con una sola corrida)"""
    n = runs.shape[0]
    mean = runs.mean(axis=0)
    if n == 1 or err_mode == "poisson":
        return mean, np.sqrt(mean)
    if err_mode == "thesis":
        return mean, np.sqrt(runs.std(axis=0, ddof=0) ** 2 + mean)
    if err_mode == "mean":
        var = np.maximum(runs.var(axis=0, ddof=1) / n, mean / n)
        return mean, np.sqrt(var)
    raise ValueError(err_mode)


def eta_fit(obs, sim, err_obs, err_sim, activity_unc=ACTIVITY_UNC):
    """Normalizacion global eta (nuisance, prior = activity_unc). Misma formula que chi2_nuisance_test.
    Devuelve eta, eta_err, chi2_min, ndf, chi2_nu."""
    s2 = err_obs ** 2 + err_sim ** 2
    m = s2 > 0
    y, x, v = obs[m], sim[m], s2[m]
    den = np.sum(x ** 2 / v) + 1.0 / activity_unc ** 2
    eta = np.sum(x * (y - x) / v) / den
    chi2 = np.sum((y - (1 + eta) * x) ** 2 / v) + (eta / activity_unc) ** 2
    ndf = int(m.sum()) - 1
    return eta, 1.0 / np.sqrt(den), chi2, ndf, chi2 / ndf if ndf > 0 else np.nan


def pulls(obs, sim, err_obs, err_sim, eta=0.0, eta_err=0.0):
    """(obs - (1+eta)*sim)/sigma con sigma^2 = err_obs^2 + err_sim^2 (como comp_obs_sim)."""
    var = err_obs ** 2 + err_sim ** 2
    sig = np.sqrt(var)
    dif = obs - (1.0 + eta) * sim
    comp = np.divide(dif, sig, out=np.full(dif.shape, np.nan), where=sig > 0)
    extra = np.divide((sim * eta_err) ** 2, var, out=np.zeros(var.shape), where=var > 0)
    return comp, np.sqrt(1.0 + extra)


def fit_gauss_truncated(data, a, b):
    """MLE de una normal truncada a [a, b] (corrige el sesgo de media y sigma que produce filtrar y usar norm.fit)."""
    data = data[(data >= a) & (data <= b)]
    mu0, sd0 = data.mean(), data.std()

    def nll(p):
        mu, ls = p
        sd = np.exp(ls)
        z = stats.norm.cdf((b - mu) / sd) - stats.norm.cdf((a - mu) / sd)
        return -np.sum(stats.norm.logpdf(data, mu, sd)) + len(data) * np.log(max(z, 1e-300))

    r = minimize(nll, [mu0, np.log(sd0)], method="Nelder-Mead")
    return r.x[0], float(np.exp(r.x[1]))
