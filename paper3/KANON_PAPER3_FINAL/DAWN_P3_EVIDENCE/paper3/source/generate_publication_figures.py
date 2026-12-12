#!/usr/bin/env python3
"""
Gate MCMC-10: Publication-Grade Cosmological Figures for KANON Paper III REV4.

Generates 7 vector PDF (+ 300 dpi PNG) publication figures in `figures/`:
  1. fig1_posterior_corner_key_params.{pdf,png}
  2. fig2_H0_Omegam_S8_contours.{pdf,png}
  3. fig3_omegaDM_H0_S8_correlations.{pdf,png}
  4. fig4_desi_dr2_residuals.{pdf,png}
  5. fig5_cmb_tt_te_ee_lensing_residuals.{pdf,png}
  6. fig6_matter_pk_and_fsigma8.{pdf,png}
  7. fig7_branch_comparison_and_chi2_breakdown.{pdf,png}
"""

from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_kanon")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from classy import Class
from scipy.ndimage import gaussian_filter

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(BASE / "source/class_v3_2_3_patched/python"))
sys.path.insert(0, str(BASE / "source"))
from convergence_diagnostics import load_cobaya_chain_files

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.9,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def load_post_samples(rid: str, manifest: dict) -> tuple[dict[str, int], np.ndarray] | None:
    if rid not in manifest["runs"]:
        return None
    meta = manifest["runs"][rid]
    cfg = yaml.safe_load(Path(meta["config_path"]).read_text())
    loaded = load_cobaya_chain_files(Path(meta["chain_prefix"]))
    if not loaded:
        return None
    n_adapt = int(cfg["mcmc_options"].get("n_adapt_per_chain", 100))
    cols = loaded[0][0]
    cidx = {c: i for i, c in enumerate(cols)}
    parts = [arr[n_adapt:] for _, arr in loaded if arr.shape[0] > n_adapt + 10]
    if not parts:
        return None
    return cidx, np.vstack(parts)


def plot_2d_contours(ax, x, y, color, label, ls="-", fill=True, alpha_fill=0.18, bins=36):
    # Compute 68% and 95% highest posterior density contours on smoothed 2D histogram
    xr = (np.percentile(x, 0.2), np.percentile(x, 99.8))
    yr = (np.percentile(y, 0.2), np.percentile(y, 99.8))
    dx = max(xr[1] - xr[0], 1e-6)
    dy = max(yr[1] - yr[0], 1e-6)
    H, xe, ye = np.histogram2d(x, y, bins=bins, range=[[xr[0] - 0.1 * dx, xr[1] + 0.1 * dx], [yr[0] - 0.1 * dy, yr[1] + 0.1 * dy]])
    H = gaussian_filter(H.T, sigma=1.1)
    flat = np.sort(H.ravel())[::-1]
    cdf = np.cumsum(flat) / max(np.sum(flat), 1e-30)
    lev68 = flat[np.searchsorted(cdf, 0.6827)]
    lev95 = flat[np.searchsorted(cdf, 0.9545)]
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = 0.5 * (ye[:-1] + ye[1:])
    if fill:
        ax.contourf(xc, yc, H, levels=[lev95, lev68, H.max() * 1.01], colors=[color, color], alpha=[alpha_fill * 0.55, alpha_fill])
    ax.contour(xc, yc, H, levels=[lev95, lev68], colors=[color, color], linestyles=[ls, ls], linewidths=[1.0, 1.7])
    ax.plot([], [], color=color, ls=ls, lw=1.8, label=label)


def save_fig(fig, stem: str):
    fig.savefig(FIG_DIR / f"{stem}.pdf")
    fig.savefig(FIG_DIR / f"{stem}.png")
    plt.close(fig)
    print(f"  Saved figures/{stem}.pdf & .png", flush=True)


def fig1_corner(samples_map: dict):
    params = ["H0", "Omega_m", "S8", "rs_drag", "tau_reio"]
    labels = [r"$H_0\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$", r"$\Omega_m$", r"$S_8$", r"$r_d\;[\mathrm{Mpc}]$", r"$\tau_{\mathrm{reio}}$"]
    models = [
        ("P3-A01_LCDM_6p", r"$\Lambda$CDM (6p)", "#1f77b4", "-"),
        ("P3-A02_KANON_80_20_matched_0p118985", r"KANON 80/20 ($\omega_{\mathrm{DM}}=0.11899$)", "#2ca02c", "-"),
        ("P3-A03_KANON_80_20_calibrated_0p120000", r"KANON 80/20 ($\omega_{\mathrm{DM}}=0.12000$)", "#d62728", "-"),
        ("P3-A04_KANON_80_20_free_omegaDM", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$)", "#9467bd", "--"),
    ]
    n = len(params)
    fig, axes = plt.subplots(n, n, figsize=(10.5, 10.0))
    plt.subplots_adjust(wspace=0.08, hspace=0.08)

    for i in range(n):
        for j in range(n):
            ax = axes[i, j]
            if j > i:
                ax.axis("off")
                continue
            for rid, lbl, col, ls in models:
                if rid not in samples_map:
                    continue
                cidx, arr = samples_map[rid]
                if i == j:
                    v = arr[:, cidx[params[i]]]
                    hist, edges = np.histogram(v, bins=40, density=True)
                    xc = 0.5 * (edges[:-1] + edges[1:])
                    hist = gaussian_filter(hist, sigma=1.0)
                    ax.plot(xc, hist / max(hist.max(), 1e-12), color=col, ls=ls, lw=1.7, label=lbl if i == 0 else None)
                    ax.set_yticks([])
                else:
                    vx = arr[:, cidx[params[j]]]
                    vy = arr[:, cidx[params[i]]]
                    plot_2d_contours(ax, vx, vy, col, lbl if (i == 1 and j == 0) else None, ls=ls, fill=(ls == "-"))
            if i == n - 1:
                ax.set_xlabel(labels[j])
            else:
                ax.set_xticklabels([])
            if j == 0 and i > 0:
                ax.set_ylabel(labels[i])
            elif j > 0:
                ax.set_yticklabels([])
            ax.grid(alpha=0.2, lw=0.5)

    handles, leg_labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, leg_labels, loc="upper right", bbox_to_anchor=(0.95, 0.94), frameon=True, fontsize=9.5)
    fig.suptitle("Marginalized Cosmological Posteriors (Planck18 + BK18 + DESI DR2 + Pantheon+)", y=0.98, fontsize=12)
    save_fig(fig, "fig1_posterior_corner_key_params")


def fig2_h0_om_s8(samples_map: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    models = [
        ("P3-A01_LCDM_6p", r"$\Lambda$CDM (6p)", "#1f77b4", "-", True),
        ("P3-A06_LCDM_fixed_0p120000", r"$\Lambda$CDM ($\omega_c=0.12000$)", "#7f7f7f", ":", False),
        ("P3-A02_KANON_80_20_matched_0p118985", r"KANON 80/20 ($0.11899$)", "#2ca02c", "-", True),
        ("P3-A03_KANON_80_20_calibrated_0p120000", r"KANON 80/20 ($0.12000$)", "#d62728", "-", True),
        ("P3-A04_KANON_80_20_free_omegaDM", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$)", "#9467bd", "--", False),
        ("P3-D02_LCDM_6p_noDESI", r"$\Lambda$CDM (no DESI)", "#ff7f0e", "-.", False),
    ]
    for rid, lbl, col, ls, fl in models:
        if rid not in samples_map:
            continue
        cidx, arr = samples_map[rid]
        plot_2d_contours(ax1, arr[:, cidx["H0"]], arr[:, cidx["Omega_m"]], col, lbl, ls=ls, fill=fl)
        plot_2d_contours(ax2, arr[:, cidx["H0"]], arr[:, cidx["S8"]], col, lbl, ls=ls, fill=fl)

    ax1.set_xlabel(r"$H_0\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax1.set_ylabel(r"$\Omega_m$")
    ax1.set_title(r"$H_0$–$\Omega_m$ Marginalized 68% & 95% Contours")
    ax1.grid(alpha=0.25)
    ax1.legend(loc="upper right", frameon=True, fontsize=8)

    ax2.set_xlabel(r"$H_0\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax2.set_ylabel(r"$S_8 \equiv \sigma_8\sqrt{\Omega_m/0.3}$")
    ax2.set_title(r"$H_0$–$S_8$ Marginalized 68% & 95% Contours")
    ax2.grid(alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, fontsize=8)

    fig.tight_layout()
    save_fig(fig, "fig2_H0_Omegam_S8_contours")


def fig3_omegaDM_corr(samples_map: dict):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    pairs = [
        ("P3-A01_LCDM_6p", "omega_cdm", r"$\Lambda$CDM (6p, 7-dataset)", "#1f77b4", "-", True),
        ("P3-A04_KANON_80_20_free_omegaDM", "omega_DM_tot", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$, 7-dataset)", "#9467bd", "-", True),
        ("P3-D02_LCDM_6p_noDESI", "omega_cdm", r"$\Lambda$CDM (6p, no DESI)", "#ff7f0e", "--", False),
        ("P3-D04_KANON_80_20_free_omegaDM_noDESI", "omega_DM_tot", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$, no DESI)", "#2ca02c", "-.", False),
    ]
    for rid, col_odm, lbl, col, ls, fl in pairs:
        if rid not in samples_map:
            continue
        cidx, arr = samples_map[rid]
        if col_odm not in cidx:
            continue
        plot_2d_contours(ax1, arr[:, cidx[col_odm]], arr[:, cidx["H0"]], col, lbl, ls=ls, fill=fl)
        plot_2d_contours(ax2, arr[:, cidx[col_odm]], arr[:, cidx["S8"]], col, lbl, ls=ls, fill=fl)

    for ax in (ax1, ax2):
        ax.axvline(0.1189853, color="#2ca02c", ls=":", lw=1.6, label=r"Paper II lock ($0.11899$)")
        ax.axvline(0.120000, color="#d62728", ls="--", lw=1.6, label=r"CB6B target ($0.12000$)")
        ax.set_xlabel(r"$\omega_{\mathrm{DM}} \equiv \Omega_{\mathrm{DM}} h^2$")
        ax.grid(alpha=0.25)

    ax1.set_ylabel(r"$H_0\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$")
    ax1.set_title(r"Geometric $\omega_{\mathrm{DM}}$–$H_0$ Degeneracy Driving DESI Sensitivity")
    ax1.legend(loc="upper right", frameon=True, fontsize=7.5)

    ax2.set_ylabel(r"$S_8$")
    ax2.set_title(r"$\omega_{\mathrm{DM}}$–$S_8$ Correlation")
    ax2.legend(loc="lower right", frameon=True, fontsize=7.5)

    fig.tight_layout()
    save_fig(fig, "fig3_omegaDM_H0_S8_correlations")


def fig4_desi_residuals():
    desi_path = BASE / "likelihood_breakdown/DESI_DR2_DECOMPOSITION.json"
    if not desi_path.exists():
        return
    d = json.loads(desi_path.read_text())
    pts = d["desi_dr2_points"]
    models = [
        ("P3-A01_LCDM_6p", r"$\Lambda$CDM (6p)", "#1f77b4", "o", "-"),
        ("P3-A02_KANON_80_20_matched_0p118985", r"KANON 80/20 ($0.11899$)", "#2ca02c", "s", "-"),
        ("P3-A03_KANON_80_20_calibrated_0p120000", r"KANON 80/20 ($0.12000$)", "#d62728", "^", "-"),
        ("P3-A04_KANON_80_20_free_omegaDM", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$)", "#9467bd", "D", "--"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.0), sharey=True)
    qtys = [("DM_over_rs", r"$D_M(z)/r_d$"), ("DH_over_rs", r"$D_H(z)/r_d$"), ("DV_over_rs", r"$D_V(z)/r_d$")]

    for ax, (qkey, qtitle) in zip(axes, qtys):
        idxs = [i for i, p in enumerate(pts) if p["qty"] == qkey]
        zs = np.array([pts[i]["z"] for i in idxs])
        means = np.array([pts[i]["mean"] for i in idxs])
        sigs = np.array([pts[i]["sigma"] for i in idxs])

        ax.axhline(0.0, color="black", lw=1.0, ls="-")
        ax.axhspan(-1.0, 1.0, color="#dddddd", alpha=0.5)
        ax.axhspan(-2.0, 2.0, color="#eeeeee", alpha=0.4)

        for rid, lbl, col, mk, ls in models:
            if rid not in d["models"] or "best_fit_posterior_desi" not in d["models"][rid]:
                continue
            pp = d["models"][rid]["best_fit_posterior_desi"]["per_point"]
            pulls = np.array([pp[i]["pull_diag_sigma"] for i in idxs])
            c2 = d["models"][rid]["best_fit_posterior_desi"]["chi2_desi_dr2_exact"]
            ax.plot(zs, pulls, color=col, marker=mk, ls=ls, lw=1.5, ms=5.5, label=f"{lbl} ($\\chi^2={c2:.1f}$)")
            if "posterior_predictive_desi" in d["models"][rid]:
                pr = d["models"][rid]["posterior_predictive_desi"]
                lo = (np.array([pr["pred_q16"][i] for i in idxs]) - means) / sigs
                hi = (np.array([pr["pred_q84"][i] for i in idxs]) - means) / sigs
                ax.fill_between(zs, lo, hi, color=col, alpha=0.14)

        ax.set_xlabel(r"Effective Redshift $z_{\mathrm{eff}}$")
        ax.set_title(qtitle)
        ax.grid(alpha=0.25)

    axes[0].set_ylabel(r"$(\mathrm{Theory} - \mathrm{DESI\ DR2}) / \sigma_{\mathrm{diag}}$")
    axes[0].legend(loc="best", frameon=True, fontsize=7.5)
    fig.suptitle("DESI DR2 BAO Residuals and 68% Posterior Predictive Bands Across All 13 Data Points", y=1.01, fontsize=11.5)
    fig.tight_layout()
    save_fig(fig, "fig4_desi_dr2_residuals")


def compute_full_spectra(cfg: dict, params: dict) -> dict:
    """Compute scalar+tensor lensed CMB spectra + linear P(k) + f*sigma8(z) for a best-fit point."""
    tcfg = list(cfg["cobaya_model"]["theory"].values())[0]
    p_def = cfg["cobaya_model"]["params"]
    def gp(name, default=None):
        if name in params:
            return float(params[name])
        v = p_def.get(name, default)
        return float(v) if isinstance(v, (int, float)) else default

    H0 = gp("H0"); ob = gp("omega_b"); tau = gp("tau_reio"); ns = gp("n_s"); rval = gp("r", 0.0)
    As = gp("A_s") if ("A_s" in params or isinstance(p_def.get("A_s"), (int, float))) else 1e-10 * math.exp(gp("logA"))
    odm = gp("omega_DM_tot", gp("omega_cdm"))
    use_eth = bool(tcfg.get("use_ethos", False))
    fsidm = float(tcfg.get("f_sidm", 0.0))

    args = {
        "output": "tCl,pCl,lCl,mPk", "lensing": "yes", "modes": "s", "l_max_scalars": 2508,
        "Omega_k": 0.0, "k_pivot": 0.05, "H0": H0, "omega_b": ob, "A_s": As, "n_s": ns, "tau_reio": tau,
        "P_k_max_1/Mpc": 120.0, "non linear": "hmcode", "nonlinear_min_k_max": 5.0,
        "N_ncdm": int(tcfg.get("N_ncdm", 1)), "m_ncdm": str(tcfg.get("m_ncdm", 0.06)),
        "T_ncdm": str(tcfg.get("T_ncdm", 0.71611)),
    }
    if use_eth and fsidm > 0.0:
        omega_idm = fsidm * odm
        omega_cdm = max(0.0, (1.0 - fsidm) * odm)
        if omega_cdm < 1e-12:
            omega_cdm = 0.0
        args.update({
            "omega_cdm": omega_cdm, "omega_idm": omega_idm,
            "m_idm": float(tcfg["m_idm_eV"]), "xi_idr": float(tcfg["xi_idr"]),
            "stat_f_idr": float(tcfg["stat_f_idr"]), "idr_nature": str(tcfg["idr_nature"]),
            "a_idm_dr": float(tcfg["a_idm_dr"]), "nindex_idm_dr": int(tcfg["nindex_idm_dr"]),
            "N_ur": float(tcfg["N_ur_base"]) + float(tcfg["dNeff_nu"]),
        })
    else:
        args.update({"omega_cdm": odm, "N_ur": float(tcfg.get("N_ur_base", 2.0328))})

    c = Class(); c.set(args); c.compute()
    cl = c.lensed_cl(2508)
    ell = cl["ell"].astype(float)
    T_uk2 = (2.7255e6) ** 2
    fac = ell * (ell + 1.0) / (2.0 * math.pi)
    dl = {
        "ell": ell,
        "tt": cl["tt"] * T_uk2 * fac,
        "ee": cl["ee"] * T_uk2 * fac,
        "te": cl["te"] * T_uk2 * fac,
        "pp": cl["pp"] * (ell * (ell + 1.0)) ** 2 / (2.0 * math.pi),
    }
    h = H0 / 100.0
    k_h = np.logspace(-3, 2.0, 220)
    pk = np.array([c.pk_lin(float(kh * h), 0.0) * (h ** 3) for kh in k_h])
    z_fs = np.linspace(0.0, 2.0, 41)
    fs8 = np.array([float(c.scale_independent_growth_factor_f(float(z)) * c.sigma(8.0 / h, float(z))) for z in z_fs])
    c.struct_cleanup()
    return {"dl": dl, "k_h": k_h, "pk": pk, "z_fs": z_fs, "fs8": fs8}


def fig5_and_fig6_spectra(manifest: dict, bf_all: dict):
    target_ids = [
        ("P3-A01_LCDM_6p", r"$\Lambda$CDM (6p)", "#1f77b4", "-"),
        ("P3-A02_KANON_80_20_matched_0p118985", r"KANON 80/20 ($0.11899$)", "#2ca02c", "-"),
        ("P3-A03_KANON_80_20_calibrated_0p120000", r"KANON 80/20 ($0.12000$)", "#d62728", "-"),
        ("P3-A04_KANON_80_20_free_omegaDM", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$)", "#9467bd", "--"),
        ("P3-B02_Pure_SIDM_100_0_0p120000", r"Pure SIDM 100/0 ($0.12000$)", "#ff7f0e", ":"),
        ("P3-B03_Mixed_75_25_0p120000", r"Mixed 75/25 ($0.12000$)", "#17becf", "-."),
        ("P3-B04_Mixed_90_10_0p120000", r"Mixed 90/10 ($0.12000$)", "#8c564b", ":"),
    ]
    spec = {}
    for rid, _, _, _ in target_ids:
        if rid not in bf_all or rid not in manifest["runs"]:
            continue
        cfg = yaml.safe_load(Path(manifest["runs"][rid]["config_path"]).read_text())
        spec[rid] = compute_full_spectra(cfg, bf_all[rid]["best_fit_posterior"]["params"])

    if "P3-A01_LCDM_6p" not in spec:
        return
    ref = spec["P3-A01_LCDM_6p"]

    # Fig 5: CMB TT, TE, EE, PP residuals relative to LCDM_6p
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6))
    panels = [
        (axes[0, 0], "tt", r"$\Delta D_\ell^{TT}\;[\mu\mathrm{K}^2]$", (2, 2500), False),
        (axes[0, 1], "te", r"$\Delta D_\ell^{TE}\;[\mu\mathrm{K}^2]$", (2, 2000), False),
        (axes[1, 0], "ee", r"$\Delta D_\ell^{EE}\;[\mu\mathrm{K}^2]$", (2, 2000), False),
        (axes[1, 1], "pp", r"$\Delta C_\ell^{\phi\phi} / C_{\ell,\Lambda\mathrm{CDM}}^{\phi\phi}\;[\%]$", (8, 400), True),
    ]
    for ax, key, ylab, (lmin, lmax), is_frac in panels:
        ell = ref["dl"]["ell"]
        m = (ell >= lmin) & (ell <= lmax)
        ax.axhline(0.0, color="#1f77b4", lw=1.0, ls="-", label=r"$\Lambda$CDM (6p) reference")
        for rid, lbl, col, ls in target_ids[1:4]:
            if rid not in spec:
                continue
            y = spec[rid]["dl"][key][m] - ref["dl"][key][m]
            if is_frac:
                y = 100.0 * y / np.maximum(ref["dl"][key][m], 1e-30)
            ax.plot(ell[m], y, color=col, ls=ls, lw=1.5, label=lbl)
        ax.set_xlabel(r"Multipole $\ell$")
        ax.set_ylabel(ylab)
        ax.grid(alpha=0.25)
        if key == "tt":
            ax.legend(loc="best", frameon=True, fontsize=8)
    fig.suptitle(r"CMB Temperature, Polarization, and Lensing Potential Residuals vs. $\Lambda$CDM Best-Fit", y=0.99, fontsize=12)
    fig.tight_layout()
    save_fig(fig, "fig5_cmb_tt_te_ee_lensing_residuals")

    # Fig 6: P(k)/P_LCDM(k) + f*sigma8(z)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax1.axhline(1.0, color="#1f77b4", lw=1.0, ls="-", label=r"$\Lambda$CDM (6p)")
    for rid, lbl, col, ls in target_ids[1:]:
        if rid not in spec:
            continue
        ax1.semilogx(ref["k_h"], spec[rid]["pk"] / ref["pk"], color=col, ls=ls, lw=1.6, label=lbl)
    ax1.axvspan(0.01, 0.3, color="#d0e8ff", alpha=0.35, label="CMB/BAO/LSS scales")
    ax1.set_xlabel(r"Wavenumber $k\;[h\,\mathrm{Mpc}^{-1}]$")
    ax1.set_ylabel(r"$P_{\mathrm{lin}}(k) / P_{\mathrm{lin},\Lambda\mathrm{CDM}}(k)$")
    ax1.set_title("Linear Matter Power Spectrum Ratio & Native ETHOS DAO Cutoff")
    ax1.set_xlim(1e-3, 100.0)
    ax1.set_ylim(0.0, 1.12)
    ax1.grid(alpha=0.25)
    ax1.legend(loc="lower left", frameon=True, fontsize=7.5)

    for rid, lbl, col, ls in target_ids[:4]:
        if rid not in spec:
            continue
        ax2.plot(spec[rid]["z_fs"], spec[rid]["fs8"], color=col, ls=ls, lw=1.8, label=lbl)
    ax2.set_xlabel(r"Redshift $z$")
    ax2.set_ylabel(r"$f\sigma_8(z)$")
    ax2.set_title("Linear Growth Rate Evolution")
    ax2.grid(alpha=0.25)
    ax2.legend(loc="best", frameon=True, fontsize=8)
    fig.tight_layout()
    save_fig(fig, "fig6_matter_pk_and_fsigma8")


def fig7_chi2_breakdown(bf_all: dict):
    order = [
        ("P3-A01_LCDM_6p", r"$\Lambda$CDM (6p)"),
        ("P3-A05_LCDM_fixed_0p118985", r"$\Lambda$CDM ($0.11899$)"),
        ("P3-A06_LCDM_fixed_0p120000", r"$\Lambda$CDM ($0.12000$)"),
        ("P3-B01a_Pure_PeV_CDM_0p118985", r"Pure PeV ($0.11899$)"),
        ("P3-A02_KANON_80_20_matched_0p118985", r"KANON 80/20 ($0.11899$)"),
        ("P3-A04_KANON_80_20_free_omegaDM", r"KANON 80/20 (free $\omega_{\mathrm{DM}}$)"),
        ("P3-D01_KANON_80_20_full6p_cosmo", r"KANON 80/20 (full 6p)"),
        ("P3-B01b_Pure_PeV_CDM_0p120000", r"Pure PeV ($0.12000$)"),
        ("P3-B03_Mixed_75_25_0p120000", r"Mixed 75/25 ($0.12000$)"),
        ("P3-A03_KANON_80_20_calibrated_0p120000", r"KANON 80/20 ($0.12000$)"),
        ("P3-B04_Mixed_90_10_0p120000", r"Mixed 90/10 ($0.12000$)"),
        ("P3-B02_Pure_SIDM_100_0_0p120000", r"Pure SIDM 100/0 ($0.12000$)"),
    ]
    present = [(rid, lbl) for rid, lbl in order if rid in bf_all]
    if "P3-A01_LCDM_6p" not in bf_all or len(present) < 2:
        return

    ref_c = bf_all["P3-A01_LCDM_6p"]["best_fit_posterior"]["chi2_by_dataset"]
    ref_tot = bf_all["P3-A01_LCDM_6p"]["best_fit_posterior"]["chi2_data_total"]

    groups = [
        ("Planck CMB (lowl+highl+lens)", ["planck_2018_lowl.TT", "planck_2018_lowl.EE", "planck_2018_highl_plik.TTTEEE_lite_native", "planck_2018_lensing.native"], "#1f77b4"),
        ("BICEP/Keck 2018", ["bicep_keck_2018"], "#ff7f0e"),
        ("DESI DR2 BAO", ["bao.desi_dr2"], "#d62728"),
        ("Pantheon+ SNe Ia", ["sn.pantheonplus"], "#2ca02c"),
    ]

    y_pos = np.arange(len(present))
    fig, ax = plt.subplots(figsize=(10.5, 5.8))
    bar_h = 0.18
    for g_idx, (g_lbl, keys, col) in enumerate(groups):
        vals = []
        for rid, _ in present:
            c = bf_all[rid]["best_fit_posterior"]["chi2_by_dataset"]
            vals.append(sum(c[k] - ref_c[k] for k in keys))
        ax.barh(y_pos + (g_idx - 1.5) * bar_h, vals, height=bar_h, color=col, alpha=0.88, label=g_lbl)

    # Mark total Delta chi2 with black diamonds
    tot_d = [bf_all[rid]["best_fit_posterior"]["chi2_data_total"] - ref_tot for rid, _ in present]
    ax.plot(tot_d, y_pos, "kD", ms=5.5, label=r"Total $\Delta\chi^2_{\mathrm{data}}$ vs $\Lambda$CDM (6p)")
    ax.axvline(0.0, color="black", lw=0.9)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in present])
    ax.invert_yaxis()
    ax.set_xlabel(r"$\Delta\chi^2$ Relative to Standard 6-Parameter $\Lambda$CDM Best-Fit")
    ax.set_title("Per-Dataset $\Delta\chi^2$ Decomposition Across Priority A, Branch Controls, and Ablations")
    ax.grid(axis="x", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, fontsize=8.5)
    fig.tight_layout()
    save_fig(fig, "fig7_branch_comparison_and_chi2_breakdown")


def main():
    manifest = json.loads((BASE / "RUN_MANIFEST.json").read_text())
    bf_path = BASE / "bestfits/BEST_FIT_PARAMETERS.json"
    bf_all = json.loads(bf_path.read_text()) if bf_path.exists() else {}

    samples_map = {}
    for rid in manifest["runs"]:
        res = load_post_samples(rid, manifest)
        if res is not None:
            samples_map[rid] = res

    print(f"Generating publication figures from {len(samples_map)} converged runs...")
    fig1_corner(samples_map)
    fig2_h0_om_s8(samples_map)
    fig3_omegaDM_corr(samples_map)
    fig4_desi_residuals()
    fig5_and_fig6_spectra(manifest, bf_all)
    fig7_chi2_breakdown(bf_all)
    print("All publication figures generated in figures/")


if __name__ == "__main__":
    main()
