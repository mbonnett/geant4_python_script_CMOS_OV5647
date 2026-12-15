# -*- coding: utf-8 -*-
"""
Escala efectiva ADC/energia a partir de los histogramas de ADC (.npy) de datos y simulacion.
Usa TODAS las corridas _s0, _s1, ... (media de las corridas; la dispersion entre corridas da la incertidumbre
estadistica de la simulacion). No requiere volver a correr Geant4 ni medir nada nuevo. NO es una medicion de K.

Tres pruebas con la carpeta data_adc_1bin:
 1. Saturacion en los DATOS: pico cerca de 1023 - pedestal (~1010 ADC tras restar el fondo) y su fraccion de
    pixeles > corte. Si el ADC llega a fondo de escala con senal real, K * ~1010 <= FWC (cota superior de K).
 2. Saturacion predicha por la simulacion estirada por s (s = K_nominal / K_efectivo) frente a la observada
    (media +- desviacion entre corridas).
 3. Forma del espectro: s que mejor reproduce los datos (deviance de Poisson, normalizacion libre), con varias
    ventanas y, para cada ventana, con cada corrida por separado. Si s_mejor cambia mucho con la ventana, la
    forma NO identifica s (diferencias de forma estructuradas dominan) y no debe interpretarse.

Guarda en la carpeta de salida:
  escala_efectiva_<fuente>.png/.pdf   graficas
  escala_efectiva_<fuente>.txt        resultados impresos + tablas (perfil de deviance, saturacion predicha)
  escala_efectiva_resumen.txt         todas las fuentes juntas

Ejemplos:
  python escala_efectiva_npy.py
  python escala_efectiva_npy.py --src Sr90 --fwc 4300 4500 --show
"""
import argparse
import os

import matplotlib
import numpy as np

import adc1bin_common as C


def dev_poisson(n, m):
    m = np.maximum(m, 1e-12)
    nn = np.where(n > 0, n, 1.0)
    return 2.0 * np.sum(m - n + np.where(n > 0, n * np.log(nn / m), 0.0))


def groups(edges, counts, lo, hi, g):
    c = C.centers(edges)
    idx = np.where((c > lo) & (c < hi))[0]
    idx = idx[: (len(idx) // g) * g].reshape(-1, g)
    return edges[idx[:, 0]], edges[idx[:, -1] + 1], counts[idx].sum(axis=1)


def find_saturation(edges, counts, lo_search=950.0):
    c = C.centers(edges)
    sel = np.where(c > lo_search)[0]
    j = sel[np.argmax(counts[sel])]
    w = (c > c[j] - 10) & (c < c[j] + 8)
    return float(np.sum(c[w] * counts[w]) / counts[w].sum()), w


def deviance_profile(n, el, eh, e, cum, s_grid):
    """Deviance de Poisson (normalizacion libre) del espectro estirado por cada s de la rejilla."""
    d = np.empty(len(s_grid))
    for k, s in enumerate(s_grid):
        m = np.interp(eh / s, e, cum) - np.interp(el / s, e, cum)
        d[k] = dev_poisson(n, n.sum() / m.sum() * m)
    d[s_grid < eh.max() / 1022.5] = np.nan   # s < ~0.93: la simulacion recortada en 1023 no cubre la ventana
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=C.DATA_DIR)
    ap.add_argument("--src", nargs="+", default=["Sr90", "Cs137"])
    ap.add_argument("--sim-tag", default=C.SIM_TAG)
    ap.add_argument("--expect-runs", type=int, default=10, help="numero de corridas esperado (0 = no comprobar)")
    ap.add_argument("--k-nominal", type=float, default=4.2, help="e-/ADC usado en la simulacion")
    ap.add_argument("--cut", type=float, default=100.0, help="corte inferior de ADC de los datos")
    ap.add_argument("--hi", type=float, default=950.0, help="limite superior de la ventana de forma (excluye el pico de saturacion)")
    ap.add_argument("--group", type=int, default=8, help="bins crudos por grupo en la prueba de forma")
    ap.add_argument("--lo-list", type=float, nargs="+", default=[100, 150, 200, 300], help="limites inferiores de ventana para la robustez")
    ap.add_argument("--smin", type=float, default=0.6)
    ap.add_argument("--smax", type=float, default=8.0)
    ap.add_argument("--sat-level", type=float, default=None, help="nivel de saturacion de los datos (ADC, tras restar fondo); por defecto, se detecta")
    ap.add_argument("--fwc", type=float, nargs="+", default=[4300, 4500], help="capacidad de pozo (e-) para la cota K <= FWC/nivel")
    ap.add_argument("--out", default=None)
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args()

    if not a.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = a.out or os.path.join(a.dir, "plots_adc_1bin")
    os.makedirs(out, exist_ok=True)
    eb, bg = C.load_bg(a.dir)
    all_lines = []

    for src in a.src:
        lines = []

        def P(msg=""):
            print(msg)
            lines.append(msg)

        e, obs = C.load_obs(src, a.dir)
        _, runs = C.load_sim_runs(src, a.dir, a.sim_tag, a.expect_runs)
        nrun = runs.shape[0]
        sim = runs.mean(axis=0)
        cum = np.concatenate([[0.0], np.cumsum(sim)])
        cum_runs = np.hstack([np.zeros((nrun, 1)), np.cumsum(runs, axis=1)])
        Cs = lambda x: np.interp(x, e, cum)
        Ctot = cum[-1]
        c = C.centers(e)
        P(f"\n================ {src} ================  (corridas de simulacion: {nrun}; K nominal = {a.k_nominal})")

        # ---------------- 1. saturacion en los datos
        Sd, w = find_saturation(e, obs) if a.sat_level is None else (a.sat_level, (c > a.sat_level - 10) & (c < a.sat_level + 8))
        n_pile, n_cut = obs[w].sum(), obs[c > a.cut].sum()
        n_bg = bg[(C.centers(eb) > Sd - 10) & (C.centers(eb) < Sd + 8)].sum()
        f_d, ef_d = n_pile / n_cut, np.sqrt(n_pile) / n_cut
        P("1) Saturacion en los DATOS")
        P(f"   pico de saturacion en ADC = {Sd:.1f}  (1023 - pedestal ~ {1023 - Sd:.0f})")
        P(f"   pixeles en el pico = {n_pile:.0f} de N(>{a.cut:.0f}) = {n_cut:.0f}  ->  {100*f_d:.2f} +- {100*ef_d:.2f} %   (fondo en esa zona: {n_bg:.0f})")
        for f in a.fwc:
            P(f"   si FWC = {f:.0f} e-: K <= FWC/{Sd:.0f} = {f / Sd:.2f} e-/ADC   (el nominal {a.k_nominal} esta {'dentro' if a.k_nominal <= f / Sd * 1.02 else 'por encima'} de la cota)")
        P("   (la cota supone que el pico es senal real que llena el ADC antes que el pozo; el fondo no tiene cuentas ahi)")

        # ---------------- 2. saturacion predicha vs s (media +- dispersion entre corridas)
        P(f"\n2) Saturacion predicha por la simulacion estirada por s  (observada: {100*f_d:.2f} +- {100*ef_d:.2f} %)")
        P(f"   {'s':>5s} {'K_ef':>6s} {'pred %':>9s} {'+- corridas':>12s} {'pred/obs':>9s}")
        s_list = [1.0, 1.25, 1.5, 2.0, 3.0, 4.2, 6.0, 7.6]
        sat_rows = []
        for s in s_list:
            per_run = np.array([(cr[-1] - np.interp(Sd / s, e, cr)) / (cr[-1] - np.interp(a.cut / s, e, cr)) for cr in cum_runs])
            fs, es = per_run.mean(), (per_run.std(ddof=1) if nrun > 1 else np.nan)
            sat_rows.append((s, a.k_nominal / s, 100 * fs, 100 * es, fs / f_d))
            P(f"   {s:5.2f} {a.k_nominal / s:6.2f} {100*fs:9.2f} {100*es:12.3f} {fs / f_d:9.2f}")
        P("   Para s < 1 no es evaluable: la simulacion recorta en 1023 y se pierde la informacion por encima.")

        # ---------------- 3. forma, con varias ventanas y por corrida
        P("\n3) Forma del espectro: s_mejor segun la ventana inferior (deviance de Poisson, normalizacion libre)")
        P(f"   {'ventana':>12s} {'grupos':>7s} {'s_mejor':>8s} {'K_ef':>6s} {'dev/ndf mejor':>14s} {'dev/ndf s=1':>12s} {'s_mejor por corrida (media +- std)':>36s}")
        s_grid = np.geomspace(a.smin, a.smax, 400)
        profiles, bests = {}, []
        for lo in a.lo_list:
            el, eh, n = groups(e, obs, lo, a.hi, a.group)
            d = deviance_profile(n, el, eh, e, cum, s_grid)
            i = int(np.nanargmin(d))
            ndf = len(n) - 2
            d1 = d[np.argmin(np.abs(s_grid - 1.0))]
            per = np.array([s_grid[int(np.nanargmin(deviance_profile(n, el, eh, e, cr, s_grid)))] for cr in cum_runs])
            profiles[lo] = d / ndf
            bests.append(s_grid[i])
            sd = f"{per.mean():.2f} +- {per.std(ddof=1):.2f}" if nrun > 1 else "-"
            P(f"   {f'{lo:g}-{a.hi:g}':>12s} {len(n):7d} {s_grid[i]:8.2f} {a.k_nominal / s_grid[i]:6.2f} {d[i] / ndf:14.2f} {d1 / ndf:12.2f} {sd:>36s}")
        spread = max(bests) / min(bests)
        if spread > 1.25:
            P(f"   AVISO: s_mejor varia por un factor {spread:.2f} segun la ventana: la FORMA NO IDENTIFICA s. "
              "No interprete s_mejor como K efectivo; las diferencias de forma estructuradas dominan.")
        else:
            P(f"   s_mejor estable (factor {spread:.2f}) entre ventanas; aun asi es una escala efectiva, no K.")
        P("   (la dispersion entre corridas es solo estadistica de la simulacion; no incluye el error de forma del modelo)")

        # ---------------- txt
        hdr = lines + ["", "---- tabla A: saturacion predicha (s, K_efectivo, pred_%, std_corridas_%, pred/obs)"]
        base = os.path.join(out, f"escala_efectiva_{src}")
        with open(base + ".txt", "w", encoding="utf-8") as f:
            f.write("\n".join("# " + x for l in hdr for x in l.split("\n")) + "\n")
            for r_ in sat_rows:
                f.write("# " + "\t".join(f"{v:.5g}" for v in r_) + "\n")
            f.write("\n# ---- tabla B: perfil de deviance/ndf frente a s, una columna por ventana inferior\n")
            f.write("# s\t" + "\t".join(f"dev_ndf_ventana_{lo:g}-{a.hi:g}" for lo in a.lo_list) + "\n")
            for k, s in enumerate(s_grid):
                f.write(f"{s:.5g}\t" + "\t".join("nan" if not np.isfinite(profiles[lo][k]) else f"{profiles[lo][k]:.5g}" for lo in a.lo_list) + "\n")
        all_lines += lines

        # ---------------- graficas
        fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
        for lo, p in profiles.items():
            ax[0].plot(s_grid, p, label=f"ventana {lo:g}-{a.hi:g}")
        ax[0].set_xscale("log"); ax[0].set_yscale("log")
        ax[0].axvline(1.0, color="0.5", ls="--")
        ax[0].set_xlabel("s = K_nominal / K_efectivo"); ax[0].set_ylabel("deviance / ndf"); ax[0].legend(fontsize=9)
        ax[0].set_title(f"{src}: forma")
        sg = np.geomspace(1.0, a.smax, 80)
        ax[1].plot(sg, [100 * (Ctot - Cs(Sd / s)) / (Ctot - Cs(a.cut / s)) for s in sg], "C2-", label="simulacion estirada")
        ax[1].axhspan(100 * (f_d - ef_d), 100 * (f_d + ef_d), color="C3", alpha=0.3, label="datos")
        ax[1].set_xlabel("s"); ax[1].set_ylabel("% de pixeles en saturacion"); ax[1].legend(); ax[1].set_title(f"{src}: saturacion")
        el, eh, n = groups(e, obs, a.cut, a.hi, 20)
        m = Cs(eh) - Cs(el)
        k = n.sum() / m.sum()
        ax[2].errorbar(0.5 * (el + eh), n / (k * m), yerr=np.sqrt(n) / (k * m), fmt="C3o")
        ax[2].axhline(1, color="k"); ax[2].set_ylim(0.5, 1.6)
        ax[2].set_xlabel("ADC"); ax[2].set_ylabel("datos / simulacion (s = 1, normalizada)")
        ax[2].set_title(f"{src}: residuo de forma a s = 1")
        fig.tight_layout()
        fig.savefig(base + ".png", dpi=150); fig.savefig(base + ".pdf", dpi=150)
        P(f"\n   -> {base}.png / .pdf / .txt")
        if a.show:
            plt.show()
        plt.close(fig)

    rfile = os.path.join(out, "escala_efectiva_resumen.txt")
    with open(rfile, "w", encoding="utf-8") as f:
        f.write("\n".join(all_lines) + "\n")
    print(f"Resumen: {rfile}")


if __name__ == "__main__":
    main()
