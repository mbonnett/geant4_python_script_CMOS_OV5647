# -*- coding: utf-8 -*-
"""
metricas_espectros.py - metricas de acuerdo entre el espectro simulado y el de referencia (digitalizado) que NO dependen
de la escala arbitraria de la referencia.  Version corregida (nov 2026).

Funciones principales
  compara(e_MeV, ref_x, ref_y, bin_comp, e_cut_keV)  comparacion completa (histogramas, chi2, metricas, delta*) de una vez
  metricas(energy, ref, sim)                          D_max, Wasserstein (keV), diferencia relativa por bin
  chi2_vs_delta(...), delta_chi2_uno(...)             chi2 con incertidumbre explicita y delta* tal que chi2/ndf = 1
  analiza_bajas_energias(...)                         componente de baja energia de Cs137 + parrafo LaTeX de [4-8]
  guarda_metricas(...), escribe_tabla(...)            tabla LaTeX de Cap. 4 sin marcadores

Cambios respecto a la version anterior
  * picos_bajos: el umbral de prominencia dependia del maximo del histograma (el pico < 1 keV, ~50 % de los electrones),
    por lo que NO detectaba las lineas Auger K (25-31 keV). Ahora se calcula sobre el continuo.
  * analiza_bajas_energias ya no usa chi2_total fijo (32.4/47): lo calcula con compara(e_cut=0) y la frase "el test no
    rechaza" solo aparece si el p-valor calculado lo respalda.
  * compara(): misma definicion del chi2 que el script (sigma_i = sqrt(n_i)/N, referencia y simulacion en cuadratura) pero con
    ambos espectros normalizados a SUMA 1 (el script anterior normalizaba por area trapezoidal y escalaba la simulacion de
    Cs137 por ~1.37, porque el primer bin tenia el 57 % de los electrones).
  * delta_chi2_uno: incertidumbre relativa de la referencia que da chi2/ndf = 1 (la cifra que se puede citar en vez del p).
  * qq_energia: Q-Q en energia (cuantiles de las CDF); el Q-Q anterior ordenaba las alturas de los bins, que no es un Q-Q.
  * La tabla incluye delta* y se escribe con los numeros calculados.
"""
import os, json
import numpy as np
from scipy.stats import wasserstein_distance, chi2 as chi2dist
from scipy.signal import find_peaks, peak_widths
from scipy.optimize import brentq


# ---------------------------------------------------------------------------------------------------------------------
# Metricas basicas
# ---------------------------------------------------------------------------------------------------------------------
def metricas(energy, ref, sim, frac_min=0.01):
    """energy: centros de bin (MeV). ref, sim: espectros por bin (se normalizan a suma 1 aqui).
    Devuelve:
      D_max            maximo de |CDF_ref - CDF_sim| (distancia descriptiva; NO es un test, no hay p-valor)
      wasserstein_keV  desplazamiento medio del peso espectral
      rel_max, rel_rms, rel_med   |sim-ref|/ref en los bins con ref >= frac_min * max(ref)"""
    energy = np.asarray(energy, float)
    ref = np.asarray(ref, float); sim = np.asarray(sim, float)
    ref = ref / ref.sum(); sim = sim / sim.sum()
    d_max = float(np.max(np.abs(np.cumsum(ref) - np.cumsum(sim))))
    w = float(wasserstein_distance(energy, energy, u_weights=ref, v_weights=sim)) * 1000.0
    m = ref >= frac_min * ref.max()
    rel = (sim[m] - ref[m]) / ref[m]
    return dict(D_max=d_max, wasserstein_keV=w, rel_max=float(np.max(np.abs(rel))), rel_rms=float(np.sqrt(np.mean(rel ** 2))),
                rel_med=float(np.median(np.abs(rel))), n_bins=int(m.sum()), n_bins_tot=len(ref))


def _chi2_delta(ref, sim, s_sim, d, ddof=1):
    s2 = s_sim ** 2 + (d * ref) ** 2
    x2 = float(np.sum((ref - sim) ** 2 / s2)); nd = len(ref) - ddof
    return x2, nd


def chi2_vs_delta(ref, sim, sim_counts, total_sim_counts, deltas=(0.0, 0.02, 0.05, 0.10, 0.20), ddof=1):
    """chi2 con incertidumbre EXPLICITA: sigma_i^2 = (sqrt(n_sim_i)/N_sim)^2 + (delta * ref_i)^2, con delta la incertidumbre
    relativa de la referencia (digitalizacion + dato original). ref y sim normalizados a suma 1 en los mismos bins.
    delta = 0 da el chi2 con SOLO el error estadistico de la simulacion (cota inferior de la discrepancia).
    Devuelve lista (delta, chi2, ndf, chi2/ndf, p)."""
    ref = np.asarray(ref, float); sim = np.asarray(sim, float)
    s_sim = np.sqrt(np.asarray(sim_counts, float)) / total_sim_counts
    out = []
    for d in deltas:
        x2, nd = _chi2_delta(ref, sim, s_sim, d, ddof)
        out.append((d, x2, nd, x2 / nd, float(chi2dist.sf(x2, nd))))
    return out


def delta_chi2_uno(ref, sim, sim_counts, total_sim_counts, ddof=1, dmax=10.0):
    """delta* tal que chi2/ndf = 1 (el chi2 decrece al aumentar delta). 0.0 si ya es <= 1 con delta = 0; nan si no se alcanza."""
    ref = np.asarray(ref, float); sim = np.asarray(sim, float)
    s_sim = np.sqrt(np.asarray(sim_counts, float)) / total_sim_counts
    f = lambda d: _chi2_delta(ref, sim, s_sim, d, ddof)[0] / (len(ref) - ddof) - 1.0
    if f(0.0) <= 0: return 0.0
    if f(dmax) > 0: return float('nan')
    return float(brentq(f, 0.0, dmax))


def chi2_del_script(ref_counts, sim_counts):
    """Chi2 con la definicion del script: sigma_i^2 = n_ref_i/T_ref^2 + n_sim_i/T_sim^2 (n = contenido del bin,
    T = suma de contenidos). Muestra que chi2 depende de la escala T_ref de la referencia digitalizada."""
    ref_counts = np.asarray(ref_counts, float); sim_counts = np.asarray(sim_counts, float)
    Tr, Ts = ref_counts.sum(), sim_counts.sum()
    s2 = ref_counts / Tr ** 2 + sim_counts / Ts ** 2
    x2 = float(np.sum((ref_counts / Tr - sim_counts / Ts) ** 2 / s2)); nd = len(ref_counts) - 1
    return x2, nd, x2 / nd, float(chi2dist.sf(x2, nd))


def qq_energia(energy, ref, sim, nq=99):
    """Q-Q en energia: para cada probabilidad q, la energia a la que cada CDF (binned) alcanza q. Devuelve (q, E_ref, E_sim)."""
    energy = np.asarray(energy, float)
    cr = np.cumsum(np.asarray(ref, float)); cr /= cr[-1]
    cs = np.cumsum(np.asarray(sim, float)); cs /= cs[-1]
    q = np.linspace(0.01, 0.99, nq)
    return q, np.interp(q, cr, energy), np.interp(q, cs, energy)


# ---------------------------------------------------------------------------------------------------------------------
# Comparacion completa (reproduce el calculo del script, con normalizacion a suma 1)
# ---------------------------------------------------------------------------------------------------------------------
def compara(electron_energy_MeV, ref_x, ref_y, bin_comp=50, e_cut_keV=0.0, frac_min=0.01):
    """Histograma de la simulacion (electrons >= e_cut_keV) en bin_comp bins, histograma de la referencia en los MISMOS bins
    (weights = ordenadas de la curva), chi2 con sigma_i = sqrt(n_i)/N (ref y sim en cuadratura), metricas y delta*.
    Devuelve un dict con chi2, ndf, chi2_red, p, T_ref, T_sim, metricas, delta_star, tabla chi2_vs_delta y los arrays."""
    e = np.asarray(electron_energy_MeV, float)
    e = e[e >= e_cut_keV / 1000.0]
    sim_counts, bins = np.histogram(e, bins=bin_comp)
    ref_counts, _ = np.histogram(ref_x, weights=ref_y, bins=bins)
    cen = 0.5 * (bins[1:] + bins[:-1])
    Ts, Tr = float(sim_counts.sum()), float(ref_counts.sum())
    sim_n, ref_n = sim_counts / Ts, ref_counts / Tr
    valid = (sim_counts > 0) & (ref_counts > 0)
    s_ref = np.sqrt(ref_counts[valid]) / Tr
    s_sim = np.sqrt(sim_counts[valid]) / Ts
    sig = np.maximum(np.sqrt(s_ref ** 2 + s_sim ** 2), 1e-10)
    chi2 = float(np.sum((ref_n[valid] - sim_n[valid]) ** 2 / sig ** 2)); dof = int(valid.sum() - 1)
    p = float(chi2dist.sf(chi2, dof))
    m = metricas(cen[valid], ref_n[valid], sim_n[valid], frac_min)
    tabla = chi2_vs_delta(ref_n[valid], sim_n[valid], sim_counts[valid], Ts)
    dstar = delta_chi2_uno(ref_n[valid], sim_n[valid], sim_counts[valid], Ts)
    return dict(chi2=chi2, ndf=dof, chi2_red=chi2 / dof, p=p, T_ref=Tr, T_sim=Ts, metricas=m, delta_star=dstar, tabla=tabla,
                energy=cen, valid=valid, sim_n=sim_n, ref_n=ref_n, bins=bins, e_cut_keV=e_cut_keV, n_sim=int(len(e)))


def resumen(r, etiqueta=''):
    """Texto de consola con todo lo que hay que mandar para completar [4-7] a [4-10]."""
    m = r['metricas']
    s = ['--- %s (e >= %g keV, %d electrones) ---' % (etiqueta, r['e_cut_keV'], r['n_sim']),
         'chi2 = %.2f, ndf = %d, chi2/ndf = %.3f, p = %.3g   [sigma_i = sqrt(n_i)/N, ref y sim en cuadratura]' % (r['chi2'], r['ndf'], r['chi2_red'], r['p']),
         'T_ref = %.4g (suma de ordenadas en los bins), T_sim = %.0f' % (r['T_ref'], r['T_sim']),
         'D_max = %.4f   W = %.2f keV   dif. relativa |sim-ref|/ref: mediana %.1f %%, maxima %.1f %%, rms %.1f %% (%d de %d bins)' % (
             m['D_max'], m['wasserstein_keV'], 100 * m['rel_med'], 100 * m['rel_max'], 100 * m['rel_rms'], m['n_bins'], m['n_bins_tot']),
         'delta* (chi2/ndf = 1) = %.1f %%' % (100 * r['delta_star'])]
    for d, x2, nd, red, p in r['tabla']:
        s.append('   delta_ref = %3.0f %%   chi2/ndf = %8.2f   p = %.2g' % (100 * d, red, p))
    return '\n'.join(s)


# ---------------------------------------------------------------------------------------------------------------------
# Componente de baja energia de la simulacion de Cs137 (se ejecuta sobre las energias ya simuladas; no hace falta simular)
# ---------------------------------------------------------------------------------------------------------------------
# Energias aproximadas de Ba (keV): capas L ~ 5.0-6.0 keV, K = 37.4 keV.
# Auger L (LMM...) ~ 2-6 keV;  Auger K (KLL ~ 25-27, KLX ~ 31, KXY ~ 35) -> ventana 23-37 keV;  conversion Ba-137m: 624.2 (K), 655.7 keV (L).
VENTANAS_AUGER = {'L': (2.0, 6.5), 'K': (23.0, 37.0)}


def picos_bajos(electron_energy_MeV, emax_keV=80.0, paso_keV=0.5, e_min_keV=2.0, n_sigma=8.0):
    """Histograma fino de las energias por debajo de emax_keV y picos estrechos sobre el continuo.
    Se ignora lo que hay por debajo de e_min_keV (pico de electrones sub-keV, ~50 % del total) y el umbral se fija con el
    continuo (mediana de 7-emax keV), no con el maximo del histograma.
    Devuelve lista de dicts (energia_keV, ancho_keV, cuentas) y los arrays (centros, cuentas)."""
    e = np.asarray(electron_energy_MeV, float) * 1000.0
    edges = np.arange(0.0, emax_keV + paso_keV, paso_keV)
    h, _ = np.histogram(e, bins=edges)
    c = 0.5 * (edges[1:] + edges[:-1])
    zona = c >= e_min_keV
    cont = (c >= 7.0) & (c <= emax_keV)
    base = float(np.median(h[cont])) if np.any(h[cont] > 0) else 0.0
    prom = n_sigma * np.sqrt(base + 1.0)
    hz, cz = h[zona], c[zona]
    idx, _ = find_peaks(hz, prominence=prom, width=1)
    anch = peak_widths(hz, idx, rel_height=0.5)[0] * paso_keV if len(idx) else []
    picos = [dict(energia_keV=float(cz[i]), ancho_keV=float(a), cuentas=int(hz[i])) for i, a in zip(idx, anch)]
    return picos, c, h


def analiza_bajas_energias(electron_energy_MeV, ref_x=None, ref_y=None, bin_comp=50, e_cut_keV=50.0, outdir='.',
                           chi2_total=None, nombre='cs137_low_energy', ventana_mm=0.38):
    """Analiza la componente de baja energia del espectro simulado, escribe <nombre>.png/.pdf y <nombre>_paragraph.tex
    (parrafo COMPLETO para 4-8, con los numeros ya sustituidos) y devuelve un dict.
    chi2_total: (chi2, ndf, chi2/ndf, p) de la comparacion con TODO el espectro; si es None se calcula con compara(e_cut=0)
    (hace falta ref_x, ref_y)."""
    import matplotlib.pyplot as plt
    e = np.asarray(electron_energy_MeV, float)
    n = len(e)
    if chi2_total is None:
        if ref_x is None or ref_y is None:
            raise ValueError('Hace falta la curva de referencia (ref_x, ref_y) para calcular el chi2 del espectro completo.')
        r0 = compara(e, ref_x, ref_y, bin_comp=bin_comp, e_cut_keV=0.0)
        chi2_total = (r0['chi2'], r0['ndf'], r0['chi2_red'], r0['p'])
        print(resumen(r0, 'ESPECTRO COMPLETO (sin corte)'))
    counts, bins = np.histogram(e, bins=bin_comp)
    primer_bin_keV = float(bins[1] * 1000.0)
    fr_bin = 100.0 * counts[0] / counts.sum()
    fr_ref = None
    if ref_x is not None and ref_y is not None:
        rc, _ = np.histogram(ref_x, weights=ref_y, bins=bins)
        fr_ref = 100.0 * rc[0] / rc.sum()
    ek = e * 1000.0
    rangos = [(0, 1), (1, 5), (5, 10), (10, primer_bin_keV), (primer_bin_keV, e_cut_keV), (e_cut_keV, np.inf)]
    fr_rangos = [(a, b, 100.0 * np.mean((ek >= a) & (ek < b))) for a, b in rangos if b > a]
    fr_bajo_cut = 100.0 * np.mean(ek < e_cut_keV)
    fr_sub1 = 100.0 * np.mean(ek < 1.0)
    picos, c, h = picos_bajos(e)
    picos = sorted(picos, key=lambda p: p['energia_keV'])
    en_L = [p for p in picos if VENTANAS_AUGER['L'][0] <= p['energia_keV'] <= VENTANAS_AUGER['L'][1]]
    en_K = [p for p in picos if VENTANAS_AUGER['K'][0] <= p['energia_keV'] <= VENTANAS_AUGER['K'][1]]
    lista = ', '.join('%.1f' % p['energia_keV'] for p in picos)
    fin = ' These electrons are not part of the beta spectrum used as reference.'
    if en_L and en_K:
        origen = ('The simulated spectrum below %g~keV shows lines at %s~keV, which agree with the Auger electrons of barium (L series at about 3--5~keV and K series at about 25--35~keV) that follow the internal conversion of Ba-137m; '
                  'the radioactive decay module of Geant4 applies the atomic relaxation model by default.' + fin) % (e_cut_keV, lista)
    elif en_L or en_K:
        serie = 'L series at about 3--5~keV' if en_L else 'K series at about 25--35~keV'
        origen = ('The simulated spectrum below %g~keV shows lines at %s~keV; those in the range of the Auger electrons of barium (%s) are consistent with the atomic relaxation that follows the internal conversion of Ba-137m, '
                  'which the radioactive decay module of Geant4 applies by default, but the origin of the other lines was not determined.' + fin) % (e_cut_keV, lista, serie)
    elif picos:
        origen = ('The simulated spectrum below %g~keV shows lines at %s~keV, whose origin was not determined.' + fin) % (e_cut_keV, lista)
    else:
        origen = ('The simulated spectrum below %g~keV shows no resolved lines, and the origin of this component was not determined. It is not part of the beta spectrum used as reference.') % e_cut_keV
    ref_txt = (' and %.0f\\%% of the reference' % fr_ref) if fr_ref is not None else ''
    if chi2_total[3] > 0.05:
        veredicto = 'and the test still does not reject compatibility: with an uncertainty of the order of the bin contents it has no power. '
    else:
        veredicto = 'and the test rejects compatibility for the whole spectrum. '
    ptxt = ('$p=%.2f$' % chi2_total[3]) if chi2_total[3] >= 0.001 else '$p<0.001$'
    parr = ('For Cs137 the same test gave $\\chi^2=%.1f$ for %d degrees of freedom ($\\chi^2/\\nu=%.2f$, %s) when the whole simulated spectrum is compared. '
            'In that comparison the first energy bin (below %.0f~keV) contains %.0f\\%% of the simulated spectrum%s, %s'
            '%s About %.0f\\%% of all simulated electrons have energies below 1~keV. '
            'Electrons below %g~keV cannot leave the source encapsulation: its window is %.2f~mm thick, while the range of a 50~keV electron in a plastic of density 1.2~g\\,cm$^{-3}$ is of the order of 40~$\\mu$m (NIST ESTAR tables). '
            'We therefore compare the spectra above %g~keV, normalizing both in that range (Table~\\ref{table:spectra_metrics}); %.0f\\%% of the simulated electrons are emitted below that energy.'
            ) % (chi2_total[0], chi2_total[1], chi2_total[2], ptxt, primer_bin_keV, fr_bin, ref_txt, veredicto,
                 origen, fr_sub1, e_cut_keV, ventana_mm, e_cut_keV, fr_bajo_cut)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, nombre + '_paragraph.tex'), 'w', encoding='utf-8') as f:
        f.write(parr + '\n')
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.step(c, np.maximum(h, 0.5), where='mid', color='C9')
    for p in picos:
        ax.annotate('%.1f keV' % p['energia_keV'], (p['energia_keV'], p['cuentas']), textcoords='offset points', xytext=(3, 6), fontsize=10)
    ax.axvline(e_cut_keV, color='k', ls='--', lw=1)
    ax.set_yscale('log'); ax.set_xlabel('Energy (keV)'); ax.set_ylabel('Electrons per 0.5 keV')
    ax.set_title('Simulated electrons below 80 keV')
    fig.tight_layout(); fig.savefig(os.path.join(outdir, nombre + '.png'), dpi=150); fig.savefig(os.path.join(outdir, nombre + '.pdf')); plt.close(fig)
    informe = ['Electrones simulados: %d' % n, 'Primer bin del histograma de comparacion: 0-%.1f keV  -> %.1f %% de la simulacion' % (primer_bin_keV, fr_bin)]
    if fr_ref is not None: informe.append('   fraccion de la referencia en ese bin: %.1f %%' % fr_ref)
    informe += ['Fraccion de electrones por rango de energia (keV):'] + ['   %g - %g : %.2f %%' % (a, b, f) for a, b, f in fr_rangos]
    informe += ['Picos por debajo de 80 keV (keV, ancho a media altura, cuentas):'] + ['   %.1f  %.1f  %d' % (p['energia_keV'], p['ancho_keV'], p['cuentas']) for p in picos]
    informe += ['Coincide con Auger L (2-6.5 keV): %s ; con Auger K (23-37 keV): %s' % (bool(en_L), bool(en_K)),
                'Parrafo escrito en %s' % os.path.join(outdir, nombre + '_paragraph.tex')]
    print('\n'.join(informe))
    return dict(frac_primer_bin=fr_bin, frac_ref=fr_ref, frac_bajo_corte=fr_bajo_cut, frac_sub_keV=fr_sub1, picos=picos, paragraph=parr)


# ---------------------------------------------------------------------------------------------------------------------
# Tabla de metricas del Cap. 4 escrita automaticamente (sin marcadores)
# ---------------------------------------------------------------------------------------------------------------------
def guarda_metricas(fuente, chi2, ndf, m, ruta='metricas_espectros.json', extra=None):
    """Guarda (o actualiza) las metricas de una fuente. m = salida de metricas(); extra = dict con delta_star, e_cut_keV, T_ref..."""
    d = json.load(open(ruta, encoding='utf-8')) if os.path.exists(ruta) else {}
    reg = dict(chi2=float(chi2), ndf=int(ndf), **{k: (float(v) if isinstance(v, (float, np.floating)) else int(v)) for k, v in m.items()})
    if extra: reg.update({k: float(v) for k, v in extra.items()})
    d[fuente] = reg
    json.dump(d, open(ruta, 'w', encoding='utf-8'), indent=1)


def escribe_tabla(ruta='metricas_espectros.json', salida='table_spectra_metrics.tex', fuentes=('Sr90', 'Cs137'), e_cut_keV=50.0):
    """Tabla LaTeX compacta table:spectra_metrics: W, diferencia relativa mediana y delta* (una fila por fuente)."""
    d = json.load(open(ruta, encoding='utf-8'))
    filas = []
    for f in fuentes:
        if f not in d: continue
        r = d[f]
        ds = r.get('delta_star', float('nan'))
        filas.append('%s & %.1f & %.0f & %s \\\\' % (f, r['wasserstein_keV'], 100 * r['rel_med'], ('%.0f' % (100 * ds)) if ds == ds else '--'))
    tex = ('\\begin{table}[ht]\n\\centering\n'
           '\\caption{Agreement between the simulated and the reference electron spectra (Cs137 above %g~keV). '
           '$W$: Wasserstein distance, the mean shift of the spectral weight; $|\\Delta|$: median relative difference per bin, $|{\\rm sim}-{\\rm ref}|/{\\rm ref}$, for bins with at least 1\\%% of the maximum; '
           '$\\delta^*$: relative uncertainty of each reference bin for which $\\chi^2/\\nu=1$.}\n'
           '\\label{table:spectra_metrics}\n\\begin{tabular}{lccc}\n\\hline\n'
           'Source & $W$ (keV) & $|\\Delta|$ (\\%%) & $\\delta^*$ (\\%%) \\\\\n\\hline\n') % (e_cut_keV,)
    tex = tex + '\n'.join(filas) + '\n\\hline\n\\end{tabular}\n\\end{table}\n'
    open(salida, 'w', encoding='utf-8').write(tex)
    return tex


# ---------------------------------------------------------------------------------------------------------------------
# Figura: espectros superpuestos + diferencia relativa por bin con la banda +-delta*
# ---------------------------------------------------------------------------------------------------------------------
def figura_diferencia(r, fuente, salida, log_y=False, frac_min=0.01):
    """r: salida de compara(). Panel superior: espectros normalizados (ref y sim). Panel inferior: (sim-ref)/ref en % por bin,
    con la banda +-delta* (incertidumbre relativa de la referencia para la que chi2/ndf = 1; NO es una incertidumbre medida).
    Los bins con ref < frac_min * max(ref) se dibujan huecos y no entran en la mediana. Guarda <salida>.png y .pdf."""
    import matplotlib.pyplot as plt
    E, valid = r['energy'], r['valid']
    ref, sim = r['ref_n'], r['sim_n']
    rel = np.full_like(ref, np.nan)
    rel[valid] = 100.0 * (sim[valid] - ref[valid]) / ref[valid]
    fuerte = valid & (ref >= frac_min * ref[valid].max())
    dstar = 100.0 * r['delta_star']
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, gridspec_kw=dict(height_ratios=[2, 1.2], hspace=0.05))
    a1.step(E, ref, where='mid', color='C3', lw=2, label='%s reference (digitized)' % fuente)
    a1.step(E, sim, where='mid', color='C9', lw=2, label='%s simulation' % fuente)
    if log_y: a1.set_yscale('log')
    #a1.set_ylabel('Normalized counts'); a1.legend(); a1.grid(True, alpha=0.4)
    a1.set_ylabel('Normalized counts'); a1.legend()
    if np.isfinite(dstar):
        a2.axhspan(-dstar, dstar, color='0.85', label=r'$\pm\delta^*$ = %.0f %% ($\chi^2/\nu=1$)' % dstar)
    a2.axhline(0, color='k', lw=0.8)
    a2.plot(E[fuerte], rel[fuerte], 'o', color='C0', label='(sim - ref)/ref')
    debil = valid & ~fuerte
    if debil.any():
        a2.plot(E[debil], rel[debil], 'o', mfc='none', color='C0', alpha=0.6, label='bins < %g %% of max (not in median)' % (100 * frac_min))
    med = np.median(np.abs(rel[fuerte])) if fuerte.any() else float('nan')
    lim = 1.15 * max(np.nanmax(np.abs(rel[fuerte])) if fuerte.any() else 0, dstar if np.isfinite(dstar) else 0, 10)
    a2.set_ylim(-lim, lim)
    #a2.set_xlabel('Energy (MeV)'); a2.set_ylabel('Relative difference (%)'); a2.grid(True, alpha=0.4)
    a2.set_xlabel('Energy (MeV)'); a2.set_ylabel('Relative difference (%)')
    a2.legend(fontsize=9, loc='best', title='median |diff| = %.0f %%' % med)
    fig.savefig(salida + '.png', dpi=150, bbox_inches='tight'); fig.savefig(salida + '.pdf', bbox_inches='tight'); plt.close(fig)
    return dict(mediana_pct=float(med), delta_star_pct=float(dstar), n_fuertes=int(fuerte.sum()))


def datos_adicionales(electron_energy_MeV, fuente):
    """Datos para citar en el texto que NO dependen de la referencia: energia maxima simulada (aprox. del extremo del
    espectro) y, para Cs137, posicion de las lineas de conversion del Ba-137m (esperadas: 624.2 keV K y 655.7 keV L)."""
    e = np.asarray(electron_energy_MeV, float)
    out = dict(n_electrones=int(len(e)), emax_MeV=float(e.max()))
    if fuente == 'Cs137':
        edges = np.arange(550.0, 700.0 + 1.0, 1.0)
        h, _ = np.histogram(e * 1000.0, bins=edges)
        c = 0.5 * (edges[1:] + edges[:-1])
        base = float(np.median(h[(c < 600) | (c > 680)])) if np.any(h) else 0.0
        idx, _ = find_peaks(h, prominence=8 * np.sqrt(base + 1.0), width=0.5)
        out['lineas_keV'] = [float(c[i]) for i in idx]
        out['lineas_cuentas'] = [int(h[i]) for i in idx]
    return out


if __name__ == '__main__':
    # Autoprueba con espectros sinteticos: el chi2 del script depende de T_ref; las metricas no.
    rng = np.random.default_rng(1)
    E = np.linspace(0.02, 2.25, 50)
    f = np.exp(-E / 0.5) + 0.25 * np.exp(-((E - 1.0) / 0.6) ** 2)
    ref0 = f / f.sum()
    sim0 = ref0 * (1 + 0.10 * np.sin(2 * np.pi * E / 1.2)); sim0 /= sim0.sum()
    Nsim = 1.5e6
    sim_counts = rng.poisson(sim0 * Nsim).astype(float)
    print('Misma forma de referencia, distinta escala T_ref de la curva digitalizada (n_ref = lambda * ref):')
    for T in (3, 30, 300, 3000, 30000):
        x2, nd, red, p = chi2_del_script(ref0 * T, sim_counts)
        print('  T_ref = %6d   chi2 = %9.3f  ndf = %d  chi2/ndf = %8.4f  p = %.3g' % (T, x2, nd, red, p))
    m = metricas(E, ref0, sim_counts)
    print('metricas (independientes de T_ref):', {k: round(v, 4) if isinstance(v, float) else v for k, v in m.items()})
    sn = sim_counts / sim_counts.sum()
    for d, x2, nd, red, p in chi2_vs_delta(ref0, sn, sim_counts, sim_counts.sum()):
        print('  delta_ref = %4.0f %%  chi2/ndf = %8.2f  p = %.3g' % (100 * d, red, p))
    print('delta* = %.1f %%' % (100 * delta_chi2_uno(ref0, sn, sim_counts, sim_counts.sum())))
