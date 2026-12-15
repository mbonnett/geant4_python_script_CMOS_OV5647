# -*- coding: utf-8 -*-
"""
Histograma "counts vs (data - sim)/sigma" con ajuste gaussiano (como el ax_1.hist de
prom_ADC_plot_obs_vs_sim_10_abr_2025_rev.py), con 1 bin crudo de ADC por entrada (> lo).
Usa TODAS las corridas _s0, _s1, ... de la carpeta.

Ademas de la ventana de la tesis [FIT_XMIN, FIT_XMAX] = [-9, 2] con norm.fit, calcula:
  - la misma ventana pero con la normal TRUNCADA (maxima verosimilitud), que corrige el sesgo del filtrado;
  - una ventana simetrica;
  - sin filtro.
Filtrar los pulls a <= 2 elimina la cola positiva (datos > sim) y reduce la sigma ajustada: una sigma < 1 puede
ser en parte un artefacto de ese corte.

Guarda en la carpeta de salida:
  pulls_hist_<fuente>_<err-mode>.png/.pdf        grafica
  pulls_hist_<fuente>_<err-mode>.txt             ajustes y pull de cada bin (ADC, datos, sim, pull)
  resumen_pulls_<err-mode>.txt                   tabla de ajustes de todas las fuentes

Ejemplos:
  python plot_pulls_hist.py
  python plot_pulls_hist.py --err-mode mean --drop-alias --show
"""
import argparse
import os

import matplotlib
import numpy as np
from scipy.stats import norm

import adc1bin_common as C

FIT_XMIN, FIT_XMAX = -9.0, 2.0   # ventana usada hasta ahora


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=C.DATA_DIR)
    ap.add_argument("--src", nargs="+", default=["Sr90", "Cs137"])
    ap.add_argument("--sim-tag", default=C.SIM_TAG)
    ap.add_argument("--expect-runs", type=int, default=10, help="numero de corridas esperado (0 = no comprobar)")
    ap.add_argument("--lo", type=float, default=100.0)
    ap.add_argument("--hi", type=float, default=1000.0,
                    help="limite superior de ADC (por defecto 1000: excluye la saturacion, que en los datos esta en ~1010 y en la "
                         "simulacion en 1023, y produce pulls de decenas de sigmas sin significado)")
    ap.add_argument("--err-mode", default="thesis", choices=["thesis", "mean", "poisson"])
    ap.add_argument("--var-obs", default="obs", choices=["obs", "model"],
                    help="obs: sigma_datos = sqrt(cuentas) (como hasta ahora); model: sqrt(max(sim,1)) (Pearson). Con bins de pocas "
                         "cuentas, 'obs' sesga eta hacia abajo")
    ap.add_argument("--drop-alias", action="store_true")
    ap.add_argument("--hbins", type=int, default=50)
    ap.add_argument("--sym", type=float, default=4.0, help="semiancho de la ventana simetrica")
    ap.add_argument("--log", action="store_true")
    ap.add_argument("--fontsize", type=int, default=20)
    ap.add_argument("--out", default=None)
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args()

    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = a.out or os.path.join(a.dir, "plots_adc_1bin")
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update({"font.size": a.fontsize})
    summary = [f"# resumen de ajustes gaussianos de los pulls | lo = {a.lo:g} | hi = {a.hi:g} | modo_error = {a.err_mode} | var-obs = {a.var_obs} | drop-alias = {a.drop_alias}",
               "# fuente\tcorridas\tbins\teta\tchi2_nu\tfraccion_pull_mayor_2\tfraccion_pull_menor_-2\tajuste\tmu\tsigma\tN"]

    for src in a.src:
        e, obs = C.load_obs(src, a.dir)
        _, runs = C.load_sim_runs(src, a.dir, a.sim_tag, a.expect_runs)
        x, o, r, _ = C.prepare(e, obs, runs, a.lo, a.hi, 0, a.drop_alias)
        nrun = r.shape[0]
        mode = a.err_mode if nrun > 1 else "poisson"
        if nrun == 1:
            print(f"[{src}] AVISO: una sola corrida; el error de la simulacion es solo Poisson.")
        sim, err_sim = C.sim_mean_err(r, mode)
        err_o = np.sqrt(o) if a.var_obs == "obs" else np.sqrt(np.maximum(sim, 1.0))
        eta, eta_err, chi2, ndf, chi2nu = C.eta_fit(o, sim, err_o, err_sim)
        comp_all, _ = C.pulls(o, sim, err_o, err_sim, eta, eta_err)
        ok = np.isfinite(comp_all)
        comp = comp_all[ok]
        f_hi, f_lo = np.mean(comp > 2), np.mean(comp < -2)
        print(f"\n[{src}] corridas = {nrun}  bins con pull = {len(comp)}   eta = {eta:+.4f}   chi2/ndf = {chi2nu:.2f}")
        print(f"   pulls: min = {comp.min():.2f}  max = {comp.max():.2f}  fraccion > 2: {100*f_hi:.1f} %   fraccion < -2: {100*f_lo:.1f} %")

        win = comp[(comp >= FIT_XMIN) & (comp <= FIT_XMAX)]
        mu1, sd1 = norm.fit(win)
        mu2, sd2 = C.fit_gauss_truncated(comp, FIT_XMIN, FIT_XMAX)
        sym = comp[np.abs(comp) <= a.sym]
        mu3, sd3 = norm.fit(sym)
        mu4, sd4 = norm.fit(comp)
        fits = [("ventana_tesis_[-9,2]_norm.fit", mu1, sd1, len(win)),
                ("misma_ventana_normal_truncada_MLE", mu2, sd2, len(win)),
                (f"simetrica_[-{a.sym:g},{a.sym:g}]_norm.fit", mu3, sd3, len(sym)),
                ("sin_filtro_norm.fit", mu4, sd4, len(comp))]
        print(f"   {'ajuste':45s} {'mu':>7s} {'sigma':>7s}  N")
        for nm, m, s, n in fits:
            print(f"   {nm:45s} {m:7.3f} {s:7.3f}  {n}")
            summary.append(f"{src}\t{nrun}\t{len(comp)}\t{eta:+.5f}\t{chi2nu:.3f}\t{f_hi:.4f}\t{f_lo:.4f}\t{nm}\t{m:.4f}\t{s:.4f}\t{n}")

        hdr = [f"fuente = {src} | corridas = {nrun} | lo = {a.lo:g} | hi = {a.hi:g} | modo_error = {mode} | var-obs = {a.var_obs}",
               f"eta = {eta:+.5f} | chi2/ndf = {chi2nu:.3f} | bins con pull = {len(comp)} | fraccion >2 = {100*f_hi:.1f}% | fraccion <-2 = {100*f_lo:.1f}%"]
        hdr += [f"ajuste {nm}: mu = {m:.4f}, sigma = {s:.4f}, N = {n}" for nm, m, s, n in fits]
        base = os.path.join(out, f"pulls_hist_{src}_{a.err_mode}")
        C.save_txt(base + ".txt", hdr, ["ADC", "datos", "sim_mean", "err_sim", "pull"], [x, o, sim, err_sim, comp_all])

        fig, ax = plt.subplots(figsize=(15.5, 10))
        lim = min(max(abs(comp.min()), comp.max()), 9)
        edges = np.linspace(-lim, lim, a.hbins + 1)
        ax.hist(comp, bins=edges, histtype="step", color="C0", lw=3, label=f"{src} sim ({nrun} runs), N = {len(comp)}")
        w = edges[1] - edges[0]
        xs = np.linspace(edges[0], edges[-1], 1000)
        ax.plot(xs, norm.pdf(xs, mu1, sd1) * len(win) * w, "C1--", lw=3,
                label=f"Gauss ventana [-9, 2], $\\mu$={mu1:.2f}, $\\sigma$={sd1:.2f}")
        ax.plot(xs, norm.pdf(xs, mu4, sd4) * len(comp) * w, "C3:", lw=3,
                label=f"Gauss sin filtro, $\\mu$={mu4:.2f}, $\\sigma$={sd4:.2f}")
        ax.axvline(FIT_XMAX, color="0.5", ls="-.", lw=1.5)
        ax.set_xlabel(r"$\frac{(data - sim)}{\sigma}$")
        ax.set_ylabel("counts")
        if a.log:
            ax.set_yscale("log")
        ax.legend(fontsize=a.fontsize - 4)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(f"{base}.{ext}", dpi=150)
        print(f"   -> {base}.png / .pdf / .txt")
        if a.show:
            plt.show()
        plt.close(fig)

    sfile = os.path.join(out, f"resumen_pulls_{a.err_mode}.txt")
    with open(sfile, "w", encoding="utf-8") as f:
        f.write("\n".join(summary) + "\n")
    print(f"Resumen: {sfile}")


if __name__ == "__main__":
    main()
