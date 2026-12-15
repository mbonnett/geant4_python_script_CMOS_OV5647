# -*- coding: utf-8 -*-
"""
ajuste_escala_adc.py  (v2)  -  Estimacion de un factor de escala efectivo del eje ADC a partir de los histogramas de ADC
de los datos y de la simulacion.   Prueba de consistencia para M1; NO sustituye a la curva media-varianza.

Modelo: datos(a) ~ (1+eta) * sim_estirada_s(a),   s = K_nominal / K_real.
Cada bin de la simulacion [Es_j, Es_j+1] se reparte uniformemente en [s*Es_j, s*Es_j+1] del eje de los datos (matriz M_s,
con los bordes REALES de los bins de sus archivos .npy, que miden 1.0079 ADC y no 1). La varianza se propaga con M_s**2.
Para cada s se ajusta eta analiticamente; eta puede estar libre, con prior gaussiano centrado en 0 (activity_unc) o
ACOTADO a un intervalo (eta_bounds). Acotar eta es lo importante: con eta libre, s y eta son degenerados.

Que mide y que NO mide:
  * K EFECTIVO: degenerado con difusion/reparto de carga, fisica de Geant4 y e_min.
  * Con eta libre (o prior estrecho frente a la estadistica) el ajuste puede elegir un s grande y una normalizacion
    absurda (eta ~ -0.8): como el espectro por pixel es casi una ley de potencias, estirar el eje solo reescala la
    normalizacion. Por eso se debe mirar el perfil de chi2(s) con eta acotado a lo fisicamente razonable.
  * Los intervalos son solo estadisticos; la incertidumbre sistematica es mayor.
"""
import numpy as np

K0 = (4300 - 5) / 1023.0       # e-/ADC de la escala nominal de la tesis (pendiente efectiva)


def _bordes_int(n=1024):
    return np.arange(n + 1) - 0.5


def _matriz(s, ed, es, saturacion=False):
    """M[a, j]: fraccion de la masa del bin j de la simulacion (bordes es) que cae en el bin a de los datos (bordes ed)."""
    lo_d = ed[:-1][:, None]; hi_d = ed[1:][:, None].copy()
    if saturacion:
        hi_d[-1, 0] = np.inf
    lo_s = (s * es[:-1])[None, :]; hi_s = (s * es[1:])[None, :]
    ov = np.clip(np.minimum(hi_d, hi_s) - np.maximum(lo_d, lo_s), 0, None)
    return ov / (hi_s - lo_s)


def _agrupar(obs, min_counts):
    g = np.zeros(len(obs), int); acc = 0; k = 0
    for i, v in enumerate(obs):
        g[i] = k; acc += v
        if acc >= min_counts:
            k += 1; acc = 0
    if acc > 0 and k > 0:
        g[g == k] = k - 1
    return g


def chi2_escala(obs, edges_obs, sim_mean, sim_var, edges_sim, s, a_lo=100, a_hi=1000, min_counts=10,
                activity_unc=0.2, eta_bounds=None, saturacion=False):
    """chi2 (con eta optimo) para un factor s. obs/sim: conteos por bin; edges_*: bordes de bin (len = n+1)."""
    c_obs = 0.5 * (edges_obs[1:] + edges_obs[:-1])
    sel = (c_obs >= a_lo) & (c_obs <= a_hi)
    ed = np.concatenate([edges_obs[:-1][sel], [edges_obs[1:][sel][-1]]])
    M = _matriz(s, ed, edges_sim, saturacion)
    pred = M @ sim_mean; vpred = (M ** 2) @ sim_var
    y = obs[sel].astype(float)
    g = _agrupar(y, min_counts); ng = g.max() + 1
    Y = np.bincount(g, y, ng); X = np.bincount(g, pred, ng); V = np.bincount(g, vpred, ng) + Y
    m = V > 0
    Y, X, V = Y[m], X[m], V[m]
    den = np.sum(X ** 2 / V) + (1.0 / activity_unc ** 2 if activity_unc else 0.0)
    eta = np.sum(X * (Y - X) / V) / den
    if eta_bounds is not None:
        eta = float(np.clip(eta, eta_bounds[0], eta_bounds[1]))
    chi2 = float(np.sum((Y - (1 + eta) * X) ** 2 / V) + ((eta / activity_unc) ** 2 if activity_unc else 0.0))
    return chi2, float(eta), int(m.sum())


def ajusta_escala(obs, sim_mean, sim_std_pop, n_runs, edges_obs=None, edges_sim=None, a_lo=100, a_hi=1000,
                  s_grid=None, mode='sem', activity_unc=0.2, eta_bounds=None, min_counts=10, saturacion=False,
                  sim_var=None):
    """obs, sim_mean: conteos por bin. edges_*: bordes (si None, bins de 1 ADC con indice = ADC).
    sim_std_pop: std entre corridas con divisor N (como sus scripts). mode 'sem' -> std^2/(N-1); 'legacy' -> std^2+media.
    sim_var: si se da, se usa directamente como varianza de la media de la simulacion (p.ej. cuando solo hay una corrida).
    Devuelve dict con la rejilla, el optimo y su intervalo (delta chi2 = 1, solo estadistico)."""
    obs = np.asarray(obs, float); sim_mean = np.asarray(sim_mean, float)
    if edges_obs is None: edges_obs = _bordes_int(len(obs))
    if edges_sim is None: edges_sim = _bordes_int(len(sim_mean))
    if sim_var is None:
        sd = np.asarray(sim_std_pop, float)
        sim_var = sd ** 2 / max(n_runs - 1, 1) if mode == 'sem' else sd ** 2 + sim_mean
    top = edges_sim[-1] - 2.0
    if s_grid is None:
        s_grid = np.geomspace(max(a_hi / top, 0.3), 12.0, 140)
    ok_s = lambda x: saturacion or a_hi <= top * x
    s_grid = np.asarray([x for x in s_grid if ok_s(x)])
    f = lambda x: chi2_escala(obs, edges_obs, sim_mean, sim_var, edges_sim, x, a_lo, a_hi, min_counts, activity_unc, eta_bounds, saturacion)
    R = np.array([f(x) for x in s_grid])
    i = int(np.argmin(R[:, 0]))
    fino = np.asarray([x for x in np.linspace(0.9 * s_grid[i], 1.1 * s_grid[i], 161) if ok_s(x)])
    Rf = np.array([f(x) for x in fino])
    sg = np.concatenate([s_grid, fino]); o = np.argsort(sg); sg = sg[o]; R = np.vstack([R, Rf])[o]
    chi2, eta, nb = R[:, 0], R[:, 1], R[:, 2]
    i = int(np.argmin(chi2)); ok = chi2 <= chi2[i] + 1.0
    return dict(s=sg, chi2=chi2, eta=eta, nbins=nb.astype(int), i=i, s_best=float(sg[i]), s_lo=float(sg[ok].min()), s_hi=float(sg[ok].max()),
                chi2_min=float(chi2[i]), eta_best=float(eta[i]), K_eff=K0 / float(sg[i]), K_eff_lo=K0 / float(sg[ok].max()), K_eff_hi=K0 / float(sg[ok].min()))


def informe(r, etiqueta='', s_ref=(1.0, K0 / 0.55)):
    L = ['%s  s_best = %.3f (%.3f-%.3f)  K_eff = %.2f e-/ADC  chi2/ndf = %.2f  eta = %+.3f'
         % (etiqueta, r['s_best'], r['s_lo'], r['s_hi'], r['K_eff'], r['chi2_min'] / max(r['nbins'][r['i']] - 2, 1), r['eta_best'])]
    for sr in s_ref:
        j = int(np.argmin(np.abs(r['s'] - sr)))
        if abs(r['s'][j] - sr) / sr < 0.1:
            L.append('    chi2(s=%.2f) - chi2_min = %.1f   (K=%.2f e-/ADC)   eta(s)=%+.3f' % (r['s'][j], r['chi2'][j] - r['chi2_min'], K0 / r['s'][j], r['eta'][j]))
        else:
            L.append('    s=%.2f fuera de la rejilla/ventana valida' % sr)
    return '\n'.join(L)


if __name__ == '__main__':
    rng = np.random.default_rng(2)
    a = np.arange(1024); base = 4e5 * (np.maximum(a, 20.0) / 100.0) ** -2.3 * np.exp(-a / 600.0)
    runs = np.array([rng.poisson(base) for _ in range(10)], float)
    ms, sd = runs.mean(0), runs.std(0)
    ed = _bordes_int(1024)
    for s_true in (1.0, 2.5):
        lam = _matriz(s_true, ed, ed) @ base * 0.97
        obs = rng.poisson(lam).astype(float)
        print('s verdadero', s_true)
        print(informe(ajusta_escala(obs, ms, sd, 10, a_hi=900, activity_unc=None), ' eta libre   :'))
        print(informe(ajusta_escala(obs, ms, sd, 10, a_hi=900, activity_unc=None, eta_bounds=(-0.45, 0.2)), ' eta acotado :'))
