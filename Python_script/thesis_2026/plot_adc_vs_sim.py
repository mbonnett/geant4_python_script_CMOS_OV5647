# -*- coding: utf-8 -*-
"""
Grafica "Pixels Number vs ADC": datos vs simulacion (y fondo) con el panel (data - sim)/sigma debajo.
Usa TODAS las corridas _s0, _s1, ... de la carpeta (media de las corridas y su dispersion).
Guarda ademas, en la carpeta de salida:
  adc_vs_sim_<fuente>_<binning>_<err-mode>.txt   tabla por bin (ADC, datos, sim, errores, pull, fondo)
  resumen_adc_vs_sim_<binning>.txt                eta y chi2 de cada fuente con los 3 modos de error

Ejemplos (desde una consola, en la carpeta de los scripts):
  python plot_adc_vs_sim.py --nbins 40                 # 40 bins entre 100 y 1024 ADC (como bin_hist = 40)
  python plot_adc_vs_sim.py                            # bins crudos (> 100 ADC)
  python plot_adc_vs_sim.py --hi 1000                  # sin la zona de saturacion (datos ~1010, simulacion 1023)
  python plot_adc_vs_sim.py --src Sr90 --err-mode mean --show
"""
import argparse
import os

import matplotlib
import numpy as np
from scipy import stats

import adc1bin_common as C


def stats_for(o, r, var_obs, mode):
    sim, err_sim = C.sim_mean_err(r, mode)
    err_o = np.sqrt(o) if var_obs == "obs" else np.sqrt(np.maximum(sim, 1.0))
    eta, eta_err, chi2, ndf, chi2nu = C.eta_fit(o, sim, err_o, err_sim)
    return sim, err_sim, err_o, eta, eta_err, chi2, ndf, chi2nu


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=C.DATA_DIR)
    ap.add_argument("--src", nargs="+", default=["Sr90", "Cs137"])
    ap.add_argument("--sim-tag", default=C.SIM_TAG)
    ap.add_argument("--expect-runs", type=int, default=10, help="numero de corridas esperado (avisa si no coincide; 0 = no comprobar)")
    ap.add_argument("--lo", type=float, default=100.0, help="corte inferior de ADC (se grafica y se usa en el chi2)")
    ap.add_argument("--hi", type=float, default=None,
                    help="limite superior de ADC. Los datos saturan en ~1010 (1023 menos el pedestal) y la simulacion recorta en 1023: "
                         "bin a bin esa zona no es comparable; use --hi 1000 para excluirla del chi2 y de los pulls")
    ap.add_argument("--nbins", type=int, default=0, help="0 = bins crudos; 40 = como la tesis")
    ap.add_argument("--err-mode", default="thesis", choices=["thesis", "mean", "poisson"],
                    help="error de la simulacion: thesis = sqrt(std^2 + media); mean = sqrt(s^2/N); poisson = sqrt(media)")
    ap.add_argument("--var-obs", default="obs", choices=["obs", "model"],
                    help="obs: sigma_datos = sqrt(cuentas) (como hasta ahora); model: sqrt(max(sim,1)) (Pearson). Con bins de pocas "
                         "cuentas, 'obs' sesga eta hacia abajo")
    ap.add_argument("--drop-alias", action="store_true", help="excluir los 8 bins con 2 enteros de ADC (solo con --nbins 0)")
    ap.add_argument("--no-bg", action="store_true")
    ap.add_argument("--ymin", type=float, default=0.5)
    ap.add_argument("--pull-ylim", type=float, default=6.0)
    ap.add_argument("--fontsize", type=int, default=18)
    ap.add_argument("--out", default=None, help="carpeta de salida (por defecto <dir>/plots_adc_1bin)")
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args()

    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = a.out or os.path.join(a.dir, "plots_adc_1bin")
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update({"font.size": a.fontsize})
    binning = "raw" if a.nbins == 0 else f"{a.nbins}bins"
    eb, bg = C.load_bg(a.dir)
    summary = [f"# resumen ADC datos vs simulacion | binning = {binning} | lo = {a.lo:g} | hi = {a.hi} | var-obs = {a.var_obs} | drop-alias = {a.drop_alias}",
               "# fuente\tcorridas\tmodo_error\tbins\tN_datos\tN_sim\teta\terr_eta\tchi2\tndf\tchi2_nu\tp_valor"]

    for src in a.src:
        e, obs = C.load_obs(src, a.dir)
        e_s, runs = C.load_sim_runs(src, a.dir, a.sim_tag, a.expect_runs)
        x, o, r, new = C.prepare(e, obs, runs, a.lo, a.hi, a.nbins, a.drop_alias)
        nrun = r.shape[0]
        if nrun == 1:
            print(f"[{src}] AVISO: una sola corrida de simulacion; el error de la simulacion es solo Poisson.")
        mode = a.err_mode if nrun > 1 else "poisson"
        if mode != a.err_mode:
            print(f"[{src}] AVISO: --err-mode {a.err_mode} necesita >= 2 corridas; se usa poisson.")
        sim, err_sim, err_o, eta, eta_err, chi2, ndf, chi2nu = stats_for(o, r, a.var_obs, mode)
        comp, err_comp = C.pulls(o, sim, err_o, err_sim, eta, eta_err)
        sim_std = r.std(axis=0, ddof=0)
        print(f"[{src}] bins={len(x)}  N_obs={o.sum():.0f}  N_sim(media)={sim.sum():.1f}  corridas={nrun}  modo={mode}  "
              f"eta={eta:+.4f}+-{eta_err:.4f}  chi2/ndf={chi2:.1f}/{ndf} = {chi2nu:.2f}  p={stats.chi2.sf(chi2, ndf):.3g}")

        for m in (["thesis", "mean", "poisson"] if nrun > 1 else ["poisson"]):
            _, _, _, et, ee, c2, nd, c2n = stats_for(o, r, a.var_obs, m)
            summary.append(f"{src}\t{nrun}\t{m}\t{len(x)}\t{o.sum():.0f}\t{sim.sum():.1f}\t{et:+.5f}\t{ee:.5f}\t{c2:.2f}\t{nd}\t{c2n:.3f}\t{stats.chi2.sf(c2, nd):.4g}")

        # ---- tabla por bin (fondo reproyectado a los mismos bordes)
        if a.nbins > 0:
            bgx = C.rebin_counts(eb, bg, new)
        else:
            _, _, msk = C.select_range(e, obs, a.lo, a.hi, a.drop_alias)
            bgx = C.rebin_counts(eb, bg, e)[msk]
        hdr = [f"fuente = {src} | binning = {binning} | lo = {a.lo:g} | hi = {a.hi} | corridas = {nrun} | modo_error = {mode} | var-obs = {a.var_obs}",
               f"eta = {eta:+.5f} +- {eta_err:.5f} | chi2/ndf = {chi2:.2f}/{ndf} = {chi2nu:.3f} | p = {stats.chi2.sf(chi2, ndf):.4g}",
               "sim_mean = media de las corridas; sim_std = desviacion estandar poblacional entre corridas; pull = (datos - (1+eta)*sim)/sigma"]
        fname = os.path.join(out, f"adc_vs_sim_{src}_{binning}_{a.err_mode}.txt")
        C.save_txt(fname, hdr, ["ADC", "datos", "err_datos", "sim_mean", "err_sim", "sim_std", "pull", "err_pull", "fondo"],
                   [x, o, err_o, sim, err_sim, sim_std, comp, err_comp, bgx])

        # ---- grafica
        fig, (ax0, ax1) = plt.subplots(2, 1, figsize=(15.5, 12), gridspec_kw={"height_ratios": [5, 1.4]}, sharex=True)
        if not a.no_bg:
            ax0.errorbar(x, bgx, yerr=np.sqrt(np.maximum(bgx, 0)), fmt="k.", ms=6, lw=1, label="Background data", alpha=0.7)
        ax0.errorbar(x, o, yerr=err_o, fmt="C3o", ms=5, lw=1.2, label=f"{src} data")
        ax0.errorbar(x, sim, yerr=err_sim, fmt="C2o", ms=5, lw=1.2,
                     label=f"{src} sim ({nrun} runs)  " + r"$\chi^2_\nu$ = " + f"{chi2nu:.2f}")
        ax0.set_yscale("log")
        ax0.set_ylim(a.ymin, None)
        ax0.set_ylabel("Pixels Number")
        ax0.legend()
        ax0.grid(alpha=0.3)
        ax1.errorbar(x, comp, yerr=err_comp, fmt="C2>", ms=5, lw=1)
        ax1.axhline(0, color="k", lw=1)
        ax1.set_ylim(-a.pull_ylim, a.pull_ylim)
        ax1.set_ylabel(r"$\frac{(data-sim)}{\sigma}$")
        ax1.set_xlabel("ADC")
        ax1.text(0.01, 0.9, rf"$\hat\eta$ = {eta:+.3f} $\pm$ {eta_err:.3f}", transform=ax1.transAxes, va="top")
        ax1.grid(alpha=0.3)
        fig.tight_layout()
        name = os.path.join(out, f"adc_vs_sim_{src}_{binning}_{a.err_mode}")
        for ext in ("png", "pdf"):
            fig.savefig(f"{name}.{ext}", dpi=150)
        print(f"  -> {name}.png / .pdf / .txt")
        if a.show:
            plt.show()
        plt.close(fig)

    sfile = os.path.join(out, f"resumen_adc_vs_sim_{binning}.txt")
    with open(sfile, "w", encoding="utf-8") as f:
        f.write("\n".join(summary) + "\n")
    print(f"Resumen: {sfile}")


if __name__ == "__main__":
    main()
