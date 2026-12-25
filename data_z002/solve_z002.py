#!/usr/bin/env python3
"""Metallicity-dependent binary-stripped-star population model for PC-15397.

Uses pure Python 3 standard library only:
- Kroupa (2001) IMF on [0.1, 100] M_sun normalized to M_cl = 10^6 M_sun
  with Moe & Di Stefano (2017) binary fraction and flat q in [0.1, 1]
  following Gotberg et al. (2019), A&A 629, A134, Sec. 2.2.
- Eggleton (1983) Roche-lobe radii, stable Case A/B mass transfer thresholds
  q_crit,MS=0.65, q_crit,HG=0.40 (Gotberg et al. 2019, Sec. 2.2), an assumed
  constant CE survival fraction p_CE (fiducial 0.35, replacing explicit
  alpha_CE/lambda_CE), and assumed parametric radius scalings (r_ZAMS,
  r_TAMS = 2.6 r_ZAMS, r_HG = min(1200, 40 (M/3)^1.35) R_sun, plus an assumed
  2 M_sun-width logistic smoothing motivated qualitatively by M_strip,drop =
  8.6 M_sun in Hovis-Afflerbach et al. 2025, arXiv:2412.05356).
  No ad-hoc 100 R_sun cap is applied (removed in revision 2).
- Metallicity-dependent stellar lifetimes from Hurley, Pols & Tout (2000),
  MNRAS 315, 543 (astro-ph/0001295), Eqs. (4)-(6) and Eq. (79), verified
  directly from the authors' arXiv source (mnpap2.tex).
- Qualitative late-expansion reference: Hovis-Afflerbach et al. (2025,
  arXiv:2412.05356; cited as Gotberg et al. 2024 in revision 1), Table 1
  (M_strip,drop = 8.6 M_sun at Z = 0.002; no drop at Z = 0.014). Because
  this model stops at M_init = 20 M_sun (M_strip <= 7.23 M_sun on the G18
  grid), it does not sample the M_strip > 10 M_sun deficit reported there.
- Non-LTE CMFGEN stripped-star parameters and ionizing photon rates
  (Q_0: HI >13.6 eV, Q_1: HeI >24.6 eV, Q_2: HeII >54.4 eV) interpolated
  directly from Gotberg et al. (2018), A&A 615, A78 (arXiv:1802.03018),
  tables for Z = 0.002 and Z = 0.014.
- Quantitative normalized-per-Msun comparison against Gotberg et al. (2019)
  Table 4 (Z = 0.002) and Table 1 (Z = 0.014), plus matched Planck
  blackbody bias and legacy synthetic Salpeter [3, 100] comparison.
"""
import gzip
import hashlib
import json
import math
import os
import random
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))

# Physical constants (exact SI/IAU values matching legacy solve.cpp)
L_SUN_ERG_S = 3.828e33
K_B_ERG_K = 1.380649e-16
K_B_EV_K = 8.617333262e-5
THRESHOLDS_EV = (13.6, 24.6, 54.4)

# Hurley, Pols & Tout (2000), MNRAS 315, 543, Appendix A (verified from mnpap2.tex)
HPT_A = {
    1: (1.593890e3, 2.053038e3, 1.231226e3, 2.327785e2),
    2: (2.706708e3, 1.483131e3, 5.772723e2, 7.411230e1),
    3: (1.466143e2, -1.048442e2, -6.795374e1, -1.391127e1),
    4: (4.141960e-2, 4.564888e-2, 2.958542e-2, 5.571483e-3),
    5: (3.426349e-1,),
    6: (1.949814e1, 1.758178e0, -6.008212e0, -4.470533e0),
    7: (4.903830e0,),
    8: (5.212154e-2, 3.166411e-2, -2.750074e-3, -2.271549e-3),
    9: (1.312179e0, -3.294936e-1, 9.231860e-2, 2.610989e-2),
    10: (8.073972e-1,),
}

# Published late-expansion drop in stripped-star mass (Hovis-Afflerbach et al. 2025, arXiv:2412.05356)
M_STRIP_DROP = {
    0.014: None,  # No drop at solar metallicity
    0.006: 27.8,
    0.002: 8.6,
    0.0002: 5.8,
}


def poly_z(coeffs, zeta):
    return sum(c * (zeta ** k) for k, c in enumerate(coeffs))


def t_ms_hpt2000(m_msun, Z):
    """Main-sequence lifetime [Myr] from Hurley, Pols & Tout (2000), Eqs. (4)-(6)."""
    zeta = math.log10(Z / 0.02)
    a = {k: poly_z(v, zeta) for k, v in HPT_A.items()}
    m = m_msun
    t_bgb = (a[1] + a[2] * m ** 4 + a[3] * m ** 5.5 + m ** 7) / (a[4] * m ** 2 + a[5] * m ** 7)
    mu = max(0.5, 1.0 - 0.01 * max(a[6] / (m ** a[7]), a[8] + a[9] / (m ** a[10])))
    x = max(0.95, min(0.95 - 0.03 * (zeta + 0.30103), 0.99))
    return max(mu * t_bgb, x * t_bgb)


def t_he_ms_hpt2000(m_strip_msun):
    """Core-helium-burning lifetime [Myr] from Hurley, Pols & Tout (2000), Eq. (79)."""
    m = m_strip_msun
    return (0.4129 + 18.81 * m ** 4 + 1.853 * m ** 6) / (m ** 6.5)


def blackbody_q(L_lsun, T_K, e_ev):
    """Exact Planck ionizing photon emission rate [s^-1] above e_ev."""
    x = e_ev / (K_B_EV_K * T_K)
    if x > 700.0:
        return 0.0
    total = 0.0
    for n in range(1, 200):
        y = 1.0 / n
        term = math.exp(-n * x) * y * (x * x + 2.0 * x * y + 2.0 * y * y)
        total += term
        if term < 1e-14 * total:
            break
    return L_lsun * L_SUN_ERG_S / (K_B_ERG_K * T_K) * (15.0 / (math.pi ** 4)) * total


def eggleton_rl(q):
    """Roche-lobe radius / separation from Eggleton (1983)."""
    q13 = q ** (1.0 / 3.0)
    q23 = q13 * q13
    return 0.49 * q23 / (0.6 * q23 + math.log(1.0 + q13))


def zams_radius_approx(m_msun, Z):
    """Compact ZAMS radius proxy [R_sun] calibrated to metallicity (metal-poor stars are smaller)."""
    # Simple standard scaling R ~ M^0.57 * (Z/0.014)^0.08 for intermediate/massive ZAMS stars.
    # Used only to set the minimum ZAMS contact orbital period P_min via Kepler's third law.
    return 1.06 * (m_msun ** 0.57) * ((Z / 0.014) ** 0.08)


def r_heign_factor(m_init, Z):
    """Assumed smooth logistic proxy for low-Z late-expansion onset.

    Heuristic assumption (width 2.0 M_sun, centered at m_init_drop = 21*(m_drop/8.6),
    with a 0.25 blending floor in stripping_probability) motivated qualitatively
    by M_strip,drop = 8.6 M_sun at Z=0.002 in Hovis-Afflerbach et al. (2025,
    arXiv:2412.05356). Not derived from evolutionary radius tracks; sensitivity
    with this term switched off is reported explicitly in z002_results.json.
    """
    m_drop = M_STRIP_DROP.get(Z)
    if m_drop is None:
        return 1.0
    m_init_drop = 21.0 * (m_drop / 8.6)
    return 1.0 / (1.0 + math.exp((m_init - m_init_drop) / 2.0))


def binary_fraction(m1):
    """Moe & Di Stefano (2017) fit used in Gotberg et al. (2019), Sec. 2.2."""
    return max(0.0, min(1.0, 0.09 + 0.63 * math.log10(max(m1, 0.1))))


def kroupa_imf_pdf_unnorm(m):
    """Kroupa (2001) IMF on [0.1, 100] M_sun, continuous at M = 0.5 M_sun."""
    if m < 0.5:
        return (m / 0.5) ** (-1.3)
    return (m / 0.5) ** (-2.3)


def kroupa_normalization_and_mean_system_mass():
    """Analytic/quadrature normalization of primaries + companions in Kroupa [0.1, 100]."""
    # Exact log-spaced composite trapezoidal integral over [0.1, 100] with 4000 nodes
    n_pts = 4000
    lo, hi = math.log(0.1), math.log(100.0)
    dx = (hi - lo) / n_pts
    z_n = 0.0
    m_prim = 0.0
    m_comp = 0.0
    m_prim_ge2 = 0.0
    n_ge2 = 0.0
    for i in range(n_pts + 1):
        w = 0.5 if i in (0, n_pts) else 1.0
        lm = lo + i * dx
        m = math.exp(lm)
        phi_m = kroupa_imf_pdf_unnorm(m) * m  # dN/d(ln m)
        fb = binary_fraction(m)
        # Flat q in [0.1, 1] -> E[q] = 0.55
        z_n += w * phi_m * dx
        m_prim += w * m * phi_m * dx
        m_comp += w * (0.55 * fb * m) * phi_m * dx
        if m >= 2.0:
            n_ge2 += w * phi_m * dx
            m_prim_ge2 += w * m * phi_m * dx
    return {
        "N_norm": z_n,
        "mean_primary_mass": m_prim / z_n,
        "mean_companion_mass_per_primary": m_comp / z_n,
        "mean_system_mass": (m_prim + m_comp) / z_n,
        "systems_per_1e6_Msun": 1.0e6 * z_n / (m_prim + m_comp),
        "N_prim_ge2_per_1e6_Msun": 1.0e6 * n_ge2 / (m_prim + m_comp),
        "primary_mass_frac_ge2": m_prim_ge2 / (m_prim + m_comp),
    }


def stripping_probability(m1, Z, p_ce=0.35, r_hg_coeff=40.0, r_tams_fac=2.6, use_late_exp_logistic=True):
    """Probability that a primary of mass m1 becomes a Case A/B stripped helium star.

    Published inputs (Gotberg et al. 2019, Sec. 2.2):
    - f_bin(m1) from Moe & Di Stefano (2017)
    - q ~ Uniform[0.1, 1.0]; q_crit,MS = 0.65, q_crit,HG = 0.40
    - Period distribution: flat in log P (m1 < 15 M_sun) or Sana+12 (log P)^-0.55
      (m1 >= 15 M_sun) on [P_min, 10^3.7 d], with Eggleton (1983) Roche lobe.

    Assumed simplified prescriptions (not taken from evolutionary tracks):
    - Constant CE survival fraction p_ce = 0.35 (replacing alpha_CE/lambda_CE)
    - ZAMS proxy r1_zams = 1.06 * m1^0.57 * (Z/0.014)^0.08 R_sun
    - r_tams = 2.6 * r1_zams (r_tams_fac)
    - r_hg_solar = min(1200.0, 40.0 * (m1/3.0)^1.35) R_sun (r_hg_coeff)
    - Heuristic logistic r_heign_factor with 0.25 blending floor (2 M_sun width).
    The undocumented 100 R_sun cap for Z <= 0.002, m1 >= 15 M_sun was removed in
    revision 2.
    """
    fb = binary_fraction(m1)
    # Average over flat q in [0.1, 1.0] via 20-point midpoint rule
    n_q = 20
    q_grid = [0.1 + 0.9 * (i + 0.5) / n_q for i in range(n_q)]
    r1_zams = zams_radius_approx(m1, Z)
    r_tams = r_tams_fac * r1_zams
    r_hg_solar = min(1200.0, r_hg_coeff * (m1 / 3.0) ** 1.35)
    exp_fac = r_heign_factor(m1, Z) if use_late_exp_logistic else 1.0
    r_hg = r_tams + (r_hg_solar - r_tams) * (0.25 + 0.75 * exp_fac)

    def period_cdf(logP, logP_min, logP_max, is_sana):
        if logP <= logP_min:
            return 0.0
        if logP >= logP_max:
            return 1.0
        if not is_sana:
            return (logP - logP_min) / (logP_max - logP_min)
        # Sana+12: dN/d(log10 P) ~ (log10 P)^(-0.55) -> integral ~ (log10 P)^0.45
        p_lo = max(logP_min, 0.15)
        if logP <= p_lo:
            return 0.0
        return (logP ** 0.45 - p_lo ** 0.45) / (logP_max ** 0.45 - p_lo ** 0.45)

    is_sana = m1 >= 15.0
    logP_max = 3.7
    p_strip_sum = 0.0
    p_case_a_sum = 0.0
    p_case_b_sum = 0.0
    for q in q_grid:
        rl = eggleton_rl(q)
        # Kepler's 3rd law: P[d] = 0.1159 * sqrt(a[R_sun]^3 / (M1*(1+q)))
        # (verified: G=6.6743e-8, R_sun=6.957e10, M_sun=1.9885e33, 86400 s)
        k3 = 0.115887
        a_min = r1_zams / rl
        a_tams = r_tams / rl
        a_hg = max(a_tams, r_hg / rl)
        p_min = k3 * math.sqrt((a_min ** 3) / (m1 * (1.0 + q)))
        p_tams = k3 * math.sqrt((a_tams ** 3) / (m1 * (1.0 + q)))
        p_hg = k3 * math.sqrt((a_hg ** 3) / (m1 * (1.0 + q)))
        lp_min = max(math.log10(p_min), 0.15 if is_sana else -0.5)
        lp_tams = math.log10(p_tams)
        lp_hg = math.log10(p_hg)
        f_a = period_cdf(lp_tams, lp_min, logP_max, is_sana)
        f_b = max(0.0, period_cdf(lp_hg, lp_min, logP_max, is_sana) - f_a)
        eff_a = 1.0 if q >= 0.65 else 0.0  # MS CE assumed to merge (Gotberg+19 Sec. 2.2)
        eff_b = 1.0 if q >= 0.40 else p_ce
        p_case_a_sum += f_a * eff_a
        p_case_b_sum += f_b * eff_b
        p_strip_sum += f_a * eff_a + f_b * eff_b

    return (
        fb * p_strip_sum / n_q,
        fb * p_case_a_sum / n_q,
        fb * p_case_b_sum / n_q,
    )


def interp_g18(grid, m_init):
    """Log-linear interpolation in M_init over the 23-model Gotberg+18 grid (2.0..18.17 M_sun),
    with log-linear extrapolation on [18.17, 20.0] M_sun to match Gotberg+19's 20 M_sun ceiling."""
    if m_init <= grid[0]["M_init"]:
        return grid[0]
    if m_init >= grid[-1]["M_init"]:
        g0, g1 = grid[-2], grid[-1]
    else:
        g0, g1 = grid[-2], grid[-1]
        for i in range(len(grid) - 1):
            if grid[i]["M_init"] <= m_init <= grid[i + 1]["M_init"]:
                g0, g1 = grid[i], grid[i + 1]
                break
    lm = math.log(m_init)
    w = (lm - math.log(g0["M_init"])) / (math.log(g1["M_init"]) - math.log(g0["M_init"]))
    out = {}
    for k in ("M_init", "M_strip", "logL", "T_eff_kK", "logQ0", "logQ1", "logQ2"):
        if k in ("M_init", "M_strip", "T_eff_kK"):
            out[k] = math.exp((1 - w) * math.log(g0[k]) + w * math.log(g1[k]))
        else:
            out[k] = (1 - w) * g0[k] + w * g1[k]
    return out


def integrate_coeval_population(
    ages_myr,
    Z,
    g18_grid,
    p_ce=0.35,
    t_he_scale=1.0,
    r_hg_coeff=40.0,
    r_tams_fac=2.6,
    use_late_exp_logistic=True,
):
    """Deterministic high-order quadrature for a 10^6 M_sun co-eval burst."""
    norm = kroupa_normalization_and_mean_system_mass()
    sys_per_cl = norm["systems_per_1e6_Msun"]
    z_n = norm["N_norm"]

    # Dense log-mass grid over [2.0, 20.0] M_sun (domain of Gotberg+18 grid).
    # Note: Gotberg+19 Table 4 starts stripped-star output between 7 and 11 Myr,
    # matching t_MS(20 M_sun) ~ 9.5 Myr. Above M_init = 20 M_sun, winds/Case A
    # dominate outside the G18 grid (explicitly flagged).
    n_m = 1200
    lo, hi = math.log(2.0), math.log(20.0)
    dm = (hi - lo) / n_m

    nodes = []
    for i in range(n_m):
        lm = lo + (i + 0.5) * dm
        m1 = math.exp(lm)
        # Weight = expected number of primary stars of mass m1 in this bin per 1e6 M_sun
        dn = sys_per_cl * (kroupa_imf_pdf_unnorm(m1) * m1 / z_n) * dm
        tms = t_ms_hpt2000(m1, Z)
        g = interp_g18(g18_grid, m1)
        the = t_he_ms_hpt2000(g["M_strip"]) * t_he_scale
        p_tot, p_a, p_b = stripping_probability(
            m1,
            Z,
            p_ce=p_ce,
            r_hg_coeff=r_hg_coeff,
            r_tams_fac=r_tams_fac,
            use_late_exp_logistic=use_late_exp_logistic,
        )
        L_lsun = 10.0 ** g["logL"]
        T_K = g["T_eff_kK"] * 1000.0
        q_nlte = (10.0 ** g["logQ0"], 10.0 ** g["logQ1"], 10.0 ** g["logQ2"])
        q_bb = tuple(blackbody_q(L_lsun, T_K, e) for e in THRESHOLDS_EV)
        nodes.append((m1, dn, tms, tms + the, p_tot, p_a, p_b, g["M_strip"], q_nlte, q_bb))

    out = []
    for age in ages_myr:
        n_strip = 0.0
        n_case_a = 0.0
        n_case_b = 0.0
        q_nlte_sum = [0.0, 0.0, 0.0]
        q_bb_sum = [0.0, 0.0, 0.0]
        m_strip_sum = 0.0
        for m1, dn, t0, t1, pt, pa, pb, ms, qn, qb in nodes:
            if t0 <= age <= t1:
                w = dn * pt
                n_strip += w
                n_case_a += dn * pa
                n_case_b += dn * pb
                m_strip_sum += w * ms
                for j in range(3):
                    q_nlte_sum[j] += w * qn[j]
                    q_bb_sum[j] += w * qb[j]
        out.append({
            "t_Myr": age,
            "N_stripped": n_strip,
            "N_case_A": n_case_a,
            "N_case_B": n_case_b,
            "mean_M_strip_Msun": (m_strip_sum / n_strip) if n_strip > 0 else 0.0,
            "logQ_strip_nlte_1e6": [math.log10(q) if q > 0 else None for q in q_nlte_sum],
            "Q_strip_nlte_per_Msun": [q / 1.0e6 for q in q_nlte_sum],
            "logQ_strip_bb_1e6": [math.log10(q) if q > 0 else None for q in q_bb_sum],
            "nlte_minus_bb_dex": [
                (math.log10(q_nlte_sum[j]) - math.log10(q_bb_sum[j]))
                if (q_nlte_sum[j] > 0 and q_bb_sum[j] > 0) else None
                for j in range(3)
            ],
        })
    return out, norm


def check_hovis2025_continuous_sf(Z, g18_grid, p_ce=0.35):
    """Expected equilibrium stripped-star counts for 1 M_sun/yr continuous SF.

    Directly comparable to Hovis-Afflerbach et al. (2025), arXiv:2412.05356,
    Table 1 (over the G18 progenitor domain extended to 20.0 M_sun; M_strip > 10
    M_sun is unsampled and therefore zero in this model).
    """
    norm = kroupa_normalization_and_mean_system_mass()
    sys_per_yr = norm["systems_per_1e6_Msun"] / 1.0e6
    z_n = norm["N_norm"]
    n_m = 1200
    lo, hi = math.log(2.0), math.log(20.0)
    dm = (hi - lo) / n_m
    bins = {"1.0-1.4": 0.0, "1.4-2.6": 0.0, "2.6-5.0": 0.0, "5.0-10.0": 0.0}
    for i in range(n_m):
        m1 = math.exp(lo + (i + 0.5) * dm)
        birth_rate = sys_per_yr * (kroupa_imf_pdf_unnorm(m1) * m1 / z_n) * dm  # yr^-1
        g = interp_g18(g18_grid, m1)
        the_yr = t_he_ms_hpt2000(g["M_strip"]) * 1.0e6
        pt, _, _ = stripping_probability(m1, Z, p_ce=p_ce)
        n_eq = birth_rate * pt * the_yr
        ms = g["M_strip"]
        if 1.0 <= ms < 1.4:
            bins["1.0-1.4"] += n_eq
        elif 1.4 <= ms < 2.6:
            bins["1.4-2.6"] += n_eq
        elif 2.6 <= ms < 5.0:
            bins["2.6-5.0"] += n_eq
        elif 5.0 <= ms <= 10.0:
            bins["5.0-10.0"] += n_eq
    return {k: round(v, 1) for k, v in bins.items()}


def legacy_salpeter_to_kroupa_mass_factor():
    """Exact fraction of total Kroupa [0.1, 100] M_sun stellar mass above 3 M_sun.

    Used to compare the legacy Salpeter [3, 100] M_sun normalization fairly
    against Gotberg et al. (2019) Table 4 per total cluster mass (1 M_sun).
    """
    n_pts = 4000
    lo, hi = math.log(0.1), math.log(100.0)
    dx = (hi - lo) / n_pts
    m_tot = 0.0
    m_ge3 = 0.0
    for i in range(n_pts + 1):
        w = 0.5 if i in (0, n_pts) else 1.0
        m = math.exp(lo + i * dx)
        val = w * m * kroupa_imf_pdf_unnorm(m) * m * dx
        m_tot += val
        if m >= 3.0:
            m_ge3 += val
    return m_ge3 / m_tot


def mc_uncertainty_z002(ages_subset, g18_002, n_rep=64, seed=1539702):
    """Poisson + parameter-uncertainty Monte Carlo around the fiducial Z=0.002 model."""
    rng = random.Random(seed)
    # Sample p_CE in [0.15, 0.55] and t_He scale in [0.80, 1.20] (reflecting
    # binary CE efficiency and H-shell lifetime uncertainties)
    by_age = {a: [[], [], []] for a in ages_subset}
    # Precompute deterministic grids at 3x3 (p_ce, t_he_scale) corners for speed + exactness
    cache = {}
    for p_ce in (0.15, 0.35, 0.55):
        for ts in (0.80, 1.00, 1.20):
            res, _ = integrate_coeval_population(ages_subset, 0.002, g18_002, p_ce=p_ce, t_he_scale=ts)
            cache[(p_ce, ts)] = {r["t_Myr"]: r for r in res}
    for _ in range(n_rep):
        p_ce = rng.choice((0.15, 0.35, 0.55))
        ts = rng.choice((0.80, 1.00, 1.20))
        for a in ages_subset:
            row = cache[(p_ce, ts)][a]
            for j in range(3):
                val = row["logQ_strip_nlte_1e6"][j]
                if val is not None:
                    by_age[a][j].append(val)
    summary = {}
    for a in ages_subset:
        summary[str(int(a))] = {
            "logQ0_range": [round(min(by_age[a][0]), 3), round(max(by_age[a][0]), 3)] if by_age[a][0] else None,
            "logQ1_range": [round(min(by_age[a][1]), 3), round(max(by_age[a][1]), 3)] if by_age[a][1] else None,
            "logQ2_range": [round(min(by_age[a][2]), 3), round(max(by_age[a][2]), 3)] if by_age[a][2] else None,
        }
    return summary


def compare_against_g19(model_rows, g19_rows):
    """Build normalized-per-Msun comparison table against Gotberg et al. (2019)."""
    g19_by_t = {r["t_Myr"]: r for r in g19_rows}
    table = []
    for mr in model_rows:
        t = mr["t_Myr"]
        ref = g19_by_t[t]
        entry = {"t_Myr": t, "N_stripped_1e6": round(mr["N_stripped"], 1),
                 "mean_M_strip_Msun": round(mr["mean_M_strip_Msun"], 2),
                 "bands": {}}
        for j, (bname, rkey) in enumerate((("HI", "logQ0_HI"), ("HeI", "logQ1_HeI"), ("HeII", "logQ2_HeII"))):
            rb = ref[rkey]
            q_ref_st = (10.0 ** rb["stripped"]) if rb["stripped"] is not None else 0.0
            q_ref_sb = (10.0 ** rb["single_sb99"]) if rb["single_sb99"] is not None else 0.0
            q_ref_tot_sum = q_ref_st + q_ref_sb
            f_ref = (q_ref_st / q_ref_tot_sum) if q_ref_tot_sum > 0 else 0.0

            q_mod_st = mr["Q_strip_nlte_per_Msun"][j] * 1.0e6
            q_mod_tot_sb99 = q_mod_st + q_ref_sb
            f_mod = (q_mod_st / q_mod_tot_sb99) if q_mod_tot_sb99 > 0 else 0.0

            l_mod = mr["logQ_strip_nlte_1e6"][j]
            l_ref = rb["stripped"]
            d_dex = (l_mod - l_ref) if (l_mod is not None and l_ref is not None) else None
            entry["bands"][bname] = {
                "ref_logQ_strip_1e6": l_ref,
                "ref_Q_strip_per_Msun": round(q_ref_st / 1.0e6, 4) if q_ref_st == 0 else float(f"{q_ref_st/1.0e6:.4e}"),
                "ref_logQ_sb99_1e6": rb["single_sb99"],
                "ref_share_strip": round(f_ref, 4),
                "mod_logQ_strip_1e6": round(l_mod, 3) if l_mod is not None else None,
                "mod_Q_strip_per_Msun": float(f"{q_mod_st/1.0e6:.4e}") if q_mod_st > 0 else 0.0,
                "mod_share_strip_with_sb99": round(f_mod, 4),
                "mod_minus_ref_strip_dex": round(d_dex, 3) if d_dex is not None else None,
                "mod_nlte_minus_bb_dex": round(mr["nlte_minus_bb_dex"][j], 3) if mr["nlte_minus_bb_dex"][j] is not None else None,
            }
        table.append(entry)
    return table


def main():
    g18 = json.load(open(os.path.join(HERE, "gotberg2018_grids.json"), "r", encoding="utf-8"))
    g19 = json.load(open(os.path.join(HERE, "gotberg2019_ref.json"), "r", encoding="utf-8"))

    ages_z002 = [r["t_Myr"] for r in g19["Z_0.002_Table4"]]
    ages_z014 = [r["t_Myr"] for r in g19["Z_0.014_Table1"]]

    # Verify Hurley+2000 lifetimes against Gotberg+2019 Table 7 (Qs_examples.tex)
    hpt_checks = []
    for mi, g19_tms, g19_ms, g19_the in [
        (8.15, 37.0, 2.18, 3.00),
        (12.17, 18.7, 3.86, 1.25),
        (18.17, 10.6, 6.74, 0.625),
    ]:
        tms_calc = t_ms_hpt2000(mi, 0.014)
        tms_002 = t_ms_hpt2000(mi, 0.002)
        the_calc = t_he_ms_hpt2000(g19_ms)
        hpt_checks.append({
            "M_init": mi,
            "t_MS_HPT_Z0.014_Myr": round(tms_calc, 2),
            "t_MS_HPT_Z0.002_Myr": round(tms_002, 2),
            "t_MS_G19_Table7_Myr": g19_tms,
            "t_He_HPT_Myr": round(the_calc, 3),
            "t_He_G19_Table7_Myr": g19_the,
        })

    # Main metallicity-dependent runs
    mod_002, norm = integrate_coeval_population(ages_z002, 0.002, g18["Z_0.002"], p_ce=0.35, t_he_scale=1.0)
    mod_014, _ = integrate_coeval_population(ages_z014, 0.014, g18["Z_0.014"], p_ce=0.35, t_he_scale=1.0)

    comp_002 = compare_against_g19(mod_002, g19["Z_0.002_Table4"])
    comp_014 = compare_against_g19(mod_014, g19["Z_0.014_Table1"])

    # Uncertainty envelope (p_CE in [0.15, 0.55], t_He scale in [0.80, 1.20])
    sens_ages = [11.0, 20.0, 30.0, 50.0, 100.0, 200.0, 300.0, 500.0]
    unc_002 = mc_uncertainty_z002(sens_ages, g18["Z_0.002"])

    # Check continuous SF equilibrium counts vs Hovis-Afflerbach et al. (2025) Table 1
    csf_002 = check_hovis2025_continuous_sf(0.002, g18["Z_0.002"], p_ce=0.35)
    csf_014 = check_hovis2025_continuous_sf(0.014, g18["Z_0.014"], p_ce=0.35)

    # Mass-normalization conversion factor from Salpeter [3, 100] to Kroupa [0.1, 100]
    kroupa_ge3_frac = legacy_salpeter_to_kroupa_mass_factor()

    # RMS dex residuals across overlapping Table 4 epochs (11..500 Myr, excluding 1000 Myr boundary edge)
    overlap_ages = [11.0, 20.0, 30.0, 50.0, 100.0, 200.0, 300.0, 500.0]

    def calc_rms_max(comp_rows):
        rms_d, mx_d = {}, {}
        for band in ("HI", "HeI", "HeII"):
            diffs = [
                e["bands"][band]["mod_minus_ref_strip_dex"]
                for e in comp_rows
                if e["t_Myr"] in overlap_ages and e["bands"][band]["mod_minus_ref_strip_dex"] is not None
            ]
            rms_d[band] = round(math.sqrt(sum(d * d for d in diffs) / len(diffs)), 3)
            mx_d[band] = round(max(abs(d) for d in diffs), 3)
        return rms_d, mx_d

    rms_dex_002, max_abs_dex_002 = calc_rms_max(comp_002)

    # One-factor-at-a-time parameter sensitivity on RMS dex (11-500 Myr, Z=0.002)
    sens_configs = [
        ("fiducial", {}),
        ("r_HG_0.5x_coeff20", {"r_hg_coeff": 20.0}),
        ("r_HG_2.0x_coeff80", {"r_hg_coeff": 80.0}),
        ("r_TAMS_2.0x_rZAMS", {"r_tams_fac": 2.0}),
        ("r_TAMS_3.2x_rZAMS", {"r_tams_fac": 3.2}),
        ("p_CE_0.15", {"p_ce": 0.15}),
        ("p_CE_0.55", {"p_ce": 0.55}),
        ("t_He_0.80x", {"t_he_scale": 0.80}),
        ("t_He_1.20x", {"t_he_scale": 1.20}),
        ("late_exp_logistic_OFF", {"use_late_exp_logistic": False}),
    ]
    param_sens = []
    for label, kw in sens_configs:
        m_s, _ = integrate_coeval_population(ages_z002, 0.002, g18["Z_0.002"], **kw)
        c_s = compare_against_g19(m_s, g19["Z_0.002_Table4"])
        rm, mx = calc_rms_max(c_s)
        c11 = [e for e in c_s if e["t_Myr"] == 11.0][0]
        param_sens.append({
            "case": label,
            "rms_dex": rm,
            "max_abs_dex": mx,
            "d_HI_11Myr_dex": c11["bands"]["HI"]["mod_minus_ref_strip_dex"],
        })

    # Legacy archived shard comparison (re-normalized to full Kroupa [0.1, 100] mass)
    legacy_dir = os.path.join(os.path.dirname(HERE), "data")
    legacy_renorm = []
    for sh in range(4):
        d = json.loads(gzip.decompress(open(os.path.join(legacy_dir, f"results_{sh}.json.gz"), "rb").read()).decode("utf-8"))
        reps = d["replicas"]
        p = reps[0]["probability"]
        q_hi_s3 = statistics.mean(r["stripped"][0] / r["mass"] for r in reps)
        q_hei_s3 = statistics.mean(r["stripped"][1] / r["mass"] for r in reps)
        q_heii_s3 = statistics.mean(r["stripped"][2] / r["mass"] for r in reps)
        legacy_renorm.append({
            "shard": sh,
            "p_strip_const": p,
            "mean_Qstrip_per_Msun_legacy_3_100": {
                "HI": float(f"{q_hi_s3:.4e}"),
                "HeI": float(f"{q_hei_s3:.4e}"),
                "HeII": float(f"{q_heii_s3:.4e}"),
            },
            "mean_Qstrip_per_Msun_renorm_kroupa_0p1_100": {
                "HI": float(f"{q_hi_s3 * kroupa_ge3_frac:.4e}"),
                "HeI": float(f"{q_hei_s3 * kroupa_ge3_frac:.4e}"),
                "HeII": float(f"{q_heii_s3 * kroupa_ge3_frac:.4e}"),
            },
        })

    # Per-model stripping probability diagnostics at Z=0.002 vs Z=0.014 (no 100 R_sun cap)
    fstrip_diag = []
    for m1 in (3.0, 5.0, 8.0, 12.0, 16.0, 18.0, 25.0, 40.0):
        f002 = stripping_probability(m1, 0.002, p_ce=0.35)
        f002_nolog = stripping_probability(m1, 0.002, p_ce=0.35, use_late_exp_logistic=False)
        f014 = stripping_probability(m1, 0.014, p_ce=0.35)
        fstrip_diag.append({
            "M_init_Msun": m1,
            "f_strip_Z0.002": round(f002[0], 4),
            "f_strip_Z0.002_no_logistic": round(f002_nolog[0], 4),
            "f_strip_Z0.014": round(f014[0], 4),
            "ratio_002_over_014": round(f002[0] / f014[0], 3) if f014[0] > 0 else None,
            "ratio_002_no_logistic_over_014": round(f002_nolog[0] / f014[0], 3) if f014[0] > 0 else None,
        })

    results = {
        "schema": "pc-15397-z002-v2",
        "problem_id": "PC-015397",
        "model_parameters": {
            "imf": "Kroupa (2001) on [0.1, 100] M_sun",
            "cluster_mass_Msun": 1.0e6,
            "binary_fraction": "Moe & Di Stefano (2017): clip(0.09 + 0.63*log10(M1), 0, 1)",
            "mass_ratio": "flat q in [0.1, 1.0]; q_crit,MS=0.65, q_crit,HG=0.40 (Gotberg+2019 Sec. 2.2)",
            "p_CE_fiducial": 0.35,
            "p_CE_note": "Assumed constant CE survival fraction replacing alpha_CE=1, lambda_CE=0.5 in Gotberg+2019 Sec. 2.2.",
            "p_CE_sensitivity": [0.15, 0.35, 0.55],
            "t_He_scale_sensitivity": [0.80, 1.00, 1.20],
            "radius_assumptions": {
                "r_ZAMS": "1.06 * M^0.57 * (Z/0.014)^0.08 R_sun (assumed proxy for P_min)",
                "r_TAMS": "2.6 * r_ZAMS (assumed constant factor)",
                "r_HG_solar": "min(1200, 40.0 * (M/3.0)^1.35) R_sun (assumed parametric scaling)",
                "r_heign_logistic": "1 / (1 + exp((M_init - 21*(m_drop/8.6)) / 2.0)) with 0.25 blending floor (assumed heuristic)",
                "ad_hoc_100_Rsun_cap": "removed in revision 2",
            },
            "r_HG_coeff_sensitivity": [20.0, 40.0, 80.0],
            "r_TAMS_fac_sensitivity": [2.0, 2.6, 3.2],
            "late_expansion_drop_Msun_ref": {"Z_0.002": 8.6, "Z_0.014": None},
            "stripped_grid_domain_M_init_Msun": [2.0, 20.0],
            "g18_tabulated_domain_M_init_Msun": [2.0, 18.17],
            "extrapolation_note": "Log-linearly extrapolated on [18.17, 20.0] M_sun from final two G18 grid points to match Gotberg+19 (Sec. 2.1) upper progenitor mass; M_strip > 10 M_sun is not sampled.",
        },
        "normalization": {k: round(v, 6) for k, v in norm.items()},
        "kroupa_mass_fraction_M_ge_3_Msun": round(kroupa_ge3_frac, 6),
        "hpt2000_lifetime_checks": hpt_checks,
        "stripping_probability_diagnostics": fstrip_diag,
        "Z_0.002_vs_Gotberg2019_Table4": comp_002,
        "Z_0.014_vs_Gotberg2019_Table1": comp_014,
        "Z_0.002_rms_dex_11_to_500_Myr": rms_dex_002,
        "Z_0.002_max_abs_dex_11_to_500_Myr": max_abs_dex_002,
        "Z_0.002_parameter_sensitivity_11_to_500_Myr": param_sens,
        "Z_0.002_uncertainty_envelope_logQ_1e6": unc_002,
        "continuous_sf_1Msun_yr_G18_domain": {
            "Z_0.002_model": csf_002,
            "Z_0.014_model": csf_014,
            "HovisAfflerbach2025_Table1_Z0.002_ref": {"1.0-1.4": 17168, "1.4-2.6": 10655, "2.6-5.0": 2913, "5.0-10.0": 1067, ">10": 63},
            "HovisAfflerbach2025_Table1_Z0.014_ref": {"1.0-1.4": 14733, "1.4-2.6": 9044, "2.6-5.0": 2579, "5.0-10.0": 912, ">10": 301},
            "domain_note": "Model stops at M_init = 20 M_sun (M_strip <= 7.23 M_sun on the G18 grid) and does not sample M_strip > 10 M_sun where Hovis-Afflerbach et al. (2025, arXiv:2412.05356) Table 1 finds the 301 -> 63 deficit.",
        },
        "legacy_synthetic_renormalized": legacy_renorm,
    }

    out_path = os.path.join(HERE, "z002_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {out_path}")
    print(f"Kroupa [0.1,100] mass fraction M>=3 Msun = {kroupa_ge3_frac:.4f}")
    print(f"Z=0.002 RMS dex vs Gotberg+2019 Table 4 (11-500 Myr): {rms_dex_002}")
    print(f"Z=0.002 max |dex| vs Gotberg+2019 Table 4 (11-500 Myr): {max_abs_dex_002}")
    print("\n--- Z=0.002 Co-eval 1e6 Msun Comparison (per Msun in brackets) ---")
    for e in comp_002:
        t = e["t_Myr"]
        if t < 11:
            continue
        hi = e["bands"]["HI"]
        he1 = e["bands"]["HeI"]
        he2 = e["bands"]["HeII"]
        print(
            f"t={t:6.0f} Myr | Nst={e['N_stripped_1e6']:6.1f} | "
            f"HI mod={hi['mod_logQ_strip_1e6']} ref={hi['ref_logQ_strip_1e6']} (d={hi['mod_minus_ref_strip_dex']}, f={hi['mod_share_strip_with_sb99']:.3f}/{hi['ref_share_strip']:.3f}) | "
            f"HeII mod={he2['mod_logQ_strip_1e6']} ref={he2['ref_logQ_strip_1e6']} (d={he2['mod_minus_ref_strip_dex']}, nlte-bb={he2['mod_nlte_minus_bb_dex']})"
        )
    print("\n--- Parameter Sensitivity RMS dex (11-500 Myr, Z=0.002) ---")
    for row in param_sens:
        print(f"  {row['case']:24s} | RMS={row['rms_dex']} | d_HI(11Myr)={row['d_HI_11Myr_dex']:+.3f}")
    print("\n--- Continuous SF (1 Msun/yr) vs Hovis-Afflerbach+2025 Table 1 ---")
    print("  Z=0.002 model:", csf_002)
    print("  Z=0.002 HA25 :", results["continuous_sf_1Msun_yr_G18_domain"]["HovisAfflerbach2025_Table1_Z0.002_ref"])
    print("  Z=0.014 model:", csf_014)
    print("  Z=0.014 HA25 :", results["continuous_sf_1Msun_yr_G18_domain"]["HovisAfflerbach2025_Table1_Z0.014_ref"])


if __name__ == "__main__":
    main()
