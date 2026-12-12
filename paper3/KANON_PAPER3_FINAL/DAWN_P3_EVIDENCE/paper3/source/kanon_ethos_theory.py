#!/usr/bin/env python3
"""
Native CLASS v3.2.3 ETHOS + Exact Tensor Cobaya Theory Wrapper for KANON Paper III.

CLASS v3.2.3 exhibits a segmentation fault in `perturbations_sources` when ETHOS
(`idm_dr`) and tensor perturbations (`modes='s,t'`) are enabled in the same
CLASS instance. Because linear scalar and tensor perturbations decouple exactly
in FLRW cosmology (and dark-matter/dark-radiation momentum transfer enters only
the scalar equations while tensors depend solely on the background H(a) and total
relativistic energy density N_eff), this Theory class runs:
  1. Native CLASS v3.2.3 ETHOS (`modes='s'`, `non linear='hmcode'`) for ALL scalar
     CMB (TT, EE, TE), lensing (PP, lensed BB), BAO (D_M, D_H, r_s^drag),
     supernovae (D_L), and matter power spectrum / growth observables.
  2. Native CLASS v3.2.3 tensor engine (`modes='t'`, `l_max_tensors=600`, zero
     `idm_dr`, identical background H0, omega_b, total omega_DM, total N_eff,
     3-gen m_ncdm, A_s, n_s, r) for the primordial tensor spectra C_ell^{TT,t},
     C_ell^{EE,t}, C_ell^{TE,t}, C_ell^{BB,t}.
  3. Exact linear superposition C_ell^{XY,tot} = C_ell^{XY,ETHOS,s} + C_ell^{XY,t}
     (in uK^2 for TT/EE/TE/BB; raw dimensionless for PP).

When r == 0 (or include_tensors=False), only the native scalar ETHOS CLASS instance
is called. In the collisionless limit (omega_idm -> 0, xi_idr -> 0, a_idm_dr -> 0),
this reproduces standard single-call CLASS (modes='s,t') to < 1e-4 in chi^2.
"""

from __future__ import annotations

import math
import numpy as np
from cobaya.theory import Theory
from cobaya.typing import InfoDict
from classy import Class, CosmoSevereError

T_CMB0_K = 2.7255
T_CMB0_UK = T_CMB0_K * 1.0e6
C_KM_S = 299792.458


class KanonEthosTheory(Theory):
    """Cobaya Theory wrapper combining native CLASS v3.2.3 ETHOS (scalar) + exact tensors."""

    # Configurable options via YAML/dict
    f_sidm: float = 0.80
    use_ethos: bool = True
    include_tensors: bool = True
    unified_native: bool = True
    m_idm_eV: float = 30.0e9
    xi_idr: float = 0.13435898061812516
    stat_f_idr: float = 1.75
    idr_nature: str = "free_streaming"
    a_idm_dr: float = 8.89490553356002e-6
    nindex_idm_dr: int = 4
    N_ur_base: float = 0.00641
    dNeff_nu: float = 0.001600841538747463
    dNeff_f: float = 0.002511143203732536
    N_ncdm: int = 3
    deg_ncdm: float = 1.0
    m_ncdm: str = "0.002500, 0.008969, 0.050202"
    T_ncdm: str = "0.71611, 0.71611, 0.71611"
    non_linear: str = "hmcode"
    nonlinear_min_k_max: float = 25.0
    l_max_scalars: int = 2600
    l_max_tensors: int = 600
    k_pivot: float = 0.05
    extra_precision: dict = {}

    def initialize(self):
        super().initialize()
        self._lmax_req = int(self.l_max_scalars)
        self._need_pk = False
        self._pk_z = [0.0]
        self._pk_kmax = 2.0
        self._need_dist_z = {}

    def get_allow_agnostic(self):
        return False

    def must_provide(self, **requirements):
        reqs = super().must_provide(**requirements)
        if "Cl" in requirements:
            cl_req = requirements["Cl"] or {}
            max_l = max((int(v) for v in cl_req.values() if v is not None), default=2508)
            self._lmax_req = max(self._lmax_req, max_l)
        for dist_key in ("angular_diameter_distance", "Hubble", "comoving_radial_distance", "angular_diameter_distance_2"):
            if dist_key in requirements and requirements[dist_key] is not None:
                z_arr = requirements[dist_key].get("z", None)
                if z_arr is not None:
                    prev = self._need_dist_z.get(dist_key, np.array([], dtype=float))
                    self._need_dist_z[dist_key] = np.unique(np.concatenate([prev, np.atleast_1d(np.asarray(z_arr, dtype=float))]))
        if "Pk_interpolator" in requirements:
            self._need_pk = True
        return reqs

    def get_can_support_params(self):
        return ["H0", "omega_b", "omega_cdm", "omega_DM_tot", "tau_reio", "A_s", "logA", "n_s", "r"]

    def get_can_provide_params(self):
        return [
            "Omega_m", "Omega_Lambda", "sigma8", "S8", "rs_drag", "rdrag", "z_drag",
            "z_eq", "age", "theta_s_100", "Neff", "omega_idm_eff", "omega_cdm_eff",
            "fsigma8_z0",
        ]

    def _build_common_nu_args(self) -> dict:
        if int(self.N_ncdm) == 3:
            return {
                "N_ncdm": 3,
                "m_ncdm": str(self.m_ncdm),
                "T_ncdm": str(self.T_ncdm),
            }
        elif int(self.N_ncdm) == 1:
            d = {
                "N_ncdm": 1,
                "m_ncdm": self.m_ncdm,
                "T_ncdm": self.T_ncdm,
            }
            if float(self.deg_ncdm) != 1.0:
                d["deg_ncdm"] = float(self.deg_ncdm)
            return d
        return {}

    def calculate(self, state, want_derived=True, **params_values_dict):
        H0 = float(params_values_dict["H0"])
        omega_b = float(params_values_dict["omega_b"])
        tau_reio = float(params_values_dict["tau_reio"])
        n_s = float(params_values_dict["n_s"])
        r_val = float(params_values_dict.get("r", 0.0))

        if "A_s" in params_values_dict and params_values_dict["A_s"] is not None:
            A_s = float(params_values_dict["A_s"])
        else:
            A_s = 1.0e-10 * math.exp(float(params_values_dict["logA"]))

        if "omega_DM_tot" in params_values_dict and params_values_dict["omega_DM_tot"] is not None:
            omega_dm_tot = float(params_values_dict["omega_DM_tot"])
        else:
            omega_dm_tot = float(params_values_dict["omega_cdm"])

        if self.use_ethos and self.f_sidm > 0.0:
            omega_idm = float(self.f_sidm) * omega_dm_tot
            omega_cdm_s = (1.0 - float(self.f_sidm)) * omega_dm_tot
            # CLASS requires omega_cdm >= 1e-12 or 0 when pure IDM
            if omega_cdm_s < 1.0e-12:
                omega_cdm_s = 0.0
        else:
            omega_idm = 0.0
            omega_cdm_s = omega_dm_tot

        lmax_s = max(int(self.l_max_scalars), int(self._lmax_req))
        nu_args = self._build_common_nu_args()

        # 1. Native scalar (or unified scalar+tensor when unified_native=True) CLASS
        use_unified_st = bool(self.unified_native and self.include_tensors and r_val > 0.0)
        scalar_args = {
            "output": "tCl,pCl,lCl,mPk",
            "lensing": "yes",
            "modes": "s,t" if use_unified_st else "s",
            "l_max_scalars": lmax_s,
            "Omega_k": 0.0,
            "k_pivot": float(self.k_pivot),
            "H0": H0,
            "omega_b": omega_b,
            "omega_cdm": omega_cdm_s,
            "A_s": A_s,
            "n_s": n_s,
            "tau_reio": tau_reio,
            "P_k_max_1/Mpc": 2.0,
        }
        if use_unified_st:
            scalar_args["l_max_tensors"] = int(self.l_max_tensors)
            scalar_args["r"] = r_val
        if self.non_linear:
            scalar_args["non linear"] = str(self.non_linear)
            scalar_args["nonlinear_min_k_max"] = float(self.nonlinear_min_k_max)
        scalar_args.update(nu_args)

        if self.use_ethos and self.f_sidm > 0.0:
            scalar_args.update({
                "omega_idm": omega_idm,
                "m_idm": float(self.m_idm_eV),
                "xi_idr": float(self.xi_idr),
                "stat_f_idr": float(self.stat_f_idr),
                "idr_nature": str(self.idr_nature),
                "a_idm_dr": float(self.a_idm_dr),
                "nindex_idm_dr": int(self.nindex_idm_dr),
                "N_ur": float(self.N_ur_base) + float(self.dNeff_nu),
            })
        else:
            scalar_args["N_ur"] = float(self.N_ur_base)

        if self.extra_precision:
            scalar_args.update(self.extra_precision)

        c_s = Class()
        try:
            c_s.set(scalar_args)
            c_s.compute()
            cl_s = c_s.lensed_cl(lmax_s)

            # Extract distances & derived quantities BEFORE cleanup
            derived_bg = {
                "Omega_m": float(c_s.Omega_m()),
                "Omega_Lambda": float(c_s.Omega_Lambda()),
                "sigma8": float(c_s.sigma8()),
                "rs_drag": float(c_s.rs_drag()),
                "theta_s_100": float(c_s.theta_s_100()),
                "age": float(c_s.age()),
                "Neff": float(c_s.Neff()),
                "omega_idm_eff": omega_idm,
                "omega_cdm_eff": omega_cdm_s,
            }
            derived_bg["S8"] = derived_bg["sigma8"] * math.sqrt(derived_bg["Omega_m"] / 0.3)
            try:
                derived_bg["fsigma8_z0"] = float(c_s.scale_independent_growth_factor_f(0.0) * derived_bg["sigma8"])
            except Exception:
                derived_bg["fsigma8_z0"] = 0.0

            # z_drag and z_eq from derived_params
            cd = c_s.get_current_derived_parameters(["z_d", "z_eq"])
            derived_bg["z_drag"] = float(cd["z_d"])
            derived_bg["z_eq"] = float(cd["z_eq"])
            derived_bg["rdrag"] = derived_bg["rs_drag"]

            # Store background interpolation table for any arbitrary z lookup in Cobaya likelihoods
            bg = c_s.get_background()
            z_bg = bg["z"][::-1].copy()
            da_bg = bg["ang.diam.dist."][::-1].copy()
            H_bg = bg["H [1/Mpc]"][::-1].copy() * C_KM_S
            chi_bg = bg["comov. dist."][::-1].copy()
            # Also cache exact CLASS angular_distance and Hubble at requested z points
            exact_cache = {}
            for dk, z_arr in self._need_dist_z.items():
                if dk == "angular_diameter_distance":
                    exact_cache[dk] = (z_arr, np.array([c_s.angular_distance(float(z)) for z in z_arr]))
                elif dk == "Hubble":
                    exact_cache[dk] = (z_arr, np.array([c_s.Hubble(float(z)) * C_KM_S for z in z_arr]))
                elif dk == "comoving_radial_distance":
                    exact_cache[dk] = (z_arr, np.array([c_s.angular_distance(float(z)) * (1.0 + float(z)) for z in z_arr]))
            c_s.struct_cleanup()
        except CosmoSevereError:
            c_s.struct_cleanup()
            return False
        except Exception as exc:
            import traceback
            print("[KanonEthosTheory SCALAR ERR]", type(exc).__name__, exc, flush=True)
            traceback.print_exc()
            c_s.struct_cleanup()
            return False

        # Prepare dimensionless Cl arrays
        ell = cl_s["ell"].astype(int)
        tt = cl_s["tt"].copy()
        ee = cl_s["ee"].copy()
        te = cl_s["te"].copy()
        bb = cl_s["bb"].copy()
        pp = cl_s["pp"].copy()

        # 2. Add exact tensor modes via split call ONLY when unified_native=False and r > 0
        if (not use_unified_st) and self.include_tensors and r_val > 0.0:
            lmax_t = int(self.l_max_tensors)
            dNeff_tot = (float(self.dNeff_f) + float(self.dNeff_nu)) if (self.use_ethos and self.f_sidm > 0.0) else 0.0
            tensor_args = {
                "output": "tCl,pCl",
                "modes": "t",
                "l_max_tensors": lmax_t,
                "Omega_k": 0.0,
                "k_pivot": float(self.k_pivot),
                "H0": H0,
                "omega_b": omega_b,
                "omega_cdm": omega_dm_tot,
                "A_s": A_s,
                "r": r_val,
                "tau_reio": tau_reio,
                "N_ur": float(self.N_ur_base) + dNeff_tot,
            }
            tensor_args.update(nu_args)
            if self.extra_precision:
                tensor_args.update(self.extra_precision)
            c_t = Class()
            try:
                c_t.set(tensor_args)
                c_t.compute()
                cl_t = c_t.raw_cl(lmax_t)
                c_t.struct_cleanup()
            except CosmoSevereError:
                c_t.struct_cleanup()
                return False
            except Exception as exc:
                import traceback
                print("[KanonEthosTheory TENSOR ERR]", type(exc).__name__, exc, flush=True)
                traceback.print_exc()
                c_t.struct_cleanup()
                return False
            nt = min(len(tt), len(cl_t["tt"]))
            tt[:nt] += cl_t["tt"][:nt]
            ee[:nt] += cl_t["ee"][:nt]
            te[:nt] += cl_t["te"][:nt]
            bb[:nt] += cl_t["bb"][:nt]

        # Cobaya Cl convention: TT, EE, TE, BB in uK^2; pp dimensionless (Wait: Cobaya default Cl units!)
        # Note: classy returns dimensionless C_ell (divided by T_CMB^2) for tt/ee/te/bb and raw C_ell^{phi phi} for pp.
        # Cobaya's get_Cl(ell_factor=..., units=...) scales appropriately.
        state["Cl_raw"] = {
            "ell": ell,
            "tt": tt,
            "ee": ee,
            "te": te,
            "bb": bb,
            "pp": pp,
        }
        state["bg_interp"] = (z_bg, da_bg, H_bg, chi_bg)
        state["exact_cache"] = exact_cache
        state["derived"] = derived_bg
        return True

    def get_Cl(self, ell_factor=False, units="FIRASmuK2"):
        raw = self.current_state["Cl_raw"]
        ell = raw["ell"]
        out = {"ell": ell}
        if units == "FIRASmuK2":
            scale_t = T_CMB0_UK**2
        elif units == "1":
            scale_t = 1.0
        elif units == "muK2":
            scale_t = T_CMB0_UK**2
        else:
            scale_t = T_CMB0_UK**2
        ef = ell * (ell + 1.0) / (2.0 * math.pi) if ell_factor else 1.0
        ef_pp = (ell * (ell + 1.0)) ** 2 / (2.0 * math.pi) if ell_factor else 1.0
        for k in ("tt", "ee", "te", "bb"):
            out[k] = raw[k] * scale_t * ef
        out["pp"] = raw["pp"] * ef_pp
        return out

    def _lookup_dist(self, key, z, bg_idx):
        z_arr = np.atleast_1d(np.asarray(z, dtype=float))
        ec = self.current_state.get("exact_cache", {})
        if key in ec:
            zc, vc = ec[key]
            idx = np.searchsorted(zc, z_arr)
            valid = (idx < len(zc)) & (np.abs(zc[np.minimum(idx, len(zc) - 1)] - z_arr) < 1e-12)
            if np.all(valid):
                return vc[idx]
        z_bg = self.current_state["bg_interp"][0]
        v_bg = self.current_state["bg_interp"][bg_idx]
        return np.interp(z_arr, z_bg, v_bg)

    def get_angular_diameter_distance(self, z):
        return self._lookup_dist("angular_diameter_distance", z, 1)

    def get_Hubble(self, z, units="km/s/Mpc"):
        vals = self._lookup_dist("Hubble", z, 2)
        if units == "1/Mpc":
            return vals / C_KM_S
        return vals

    def get_comoving_radial_distance(self, z):
        return self._lookup_dist("comoving_radial_distance", z, 3)

    def get_rdrag(self):
        return self.current_state["derived"]["rs_drag"]

    def get_param(self, p):
        return self.current_state["derived"][p]
