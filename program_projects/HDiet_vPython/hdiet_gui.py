#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Dietary Hazard Index (H_diet) Calculator  -  v1.4
Desktop calculator (Tkinter) for the food-specific radiological screening index H_diet.

v1.4 changes:
  * infant age group "Infant (Codex)": the Codex infant construction of Section 2.12, i.e. the ICRP-72
    coefficients for intake during the first year of life (age group 3 months) with the infant reference
    consumption M_inf = 200 kg/y, a new parameter; it reproduces the infant column of Table S10a.  The
    help text explains the IAEA-TECDOC-2011 convention (the same 200 kg/y with the 1-year coefficients)
  * critical daily intakes m_d* = H x D_ref / (0.365 sum_i C_i e_ing,i) at which the index reaches 0.1, 1
    and 10, with propagated uncertainty (Section 2.12; Table 7 and Table S12a)
  * Parameters tab: limits per daily intake, Eq. (9), for the default habitual portion (Table 6)
  * wording of Sections 2.11-2.12: f = 1 is the concentration screen; the bands are provisional
    categories for prioritisation, Band I lies below the screening level and, for a partial index, every
    band assignment is a lower bound; ELCR is the nominal lifetime risk indicator of Eq. (10)
  * references follow the current numbering (Eqs. 6-10, Tables 6 and 7, Tables S10a, S12a and S14)

v1.3 changes:
  * intake scenarios of Section 2.12: besides f = 1 and f = 0.1, the per-capita consumption m (kg/y)
    gives the population-average scenario f = m/M, and a daily portion gives the habitual-consumer
    scenario (default 20 g/d = 7.3 kg/y, f = 0.0133); the custom f is kept
  * partial indices (Section 2.10): a blank activity field now means "not measured" instead of zero;
    the report names the index by the nuclides it includes (e.g. H_diet,Ra for 226-Ra + 228-Ra) and
    states that a partial index is a lower bound of the complete one
  * optional combined uncertainty for each activity, propagated to H_diet as in Table 7 of the
    manuscript: u_H = sqrt(sum (u_i / L_i)^2), nuclides treated as uncorrelated
  * mass-basis selector (dry product as marketed / food as consumed): for a dry or dehydrated product
    the report warns that f = 1 is a hypothetical extreme, not the Codex reference diet
  * new "Diet basket" tab: H_diet is additive across foods (Section 2.10); each food k gets its own
    f_k = m_k/M, the tab sums H_diet,k(f_k), propagates the uncertainty, checks sum f_k <= 1 and
    exports the basket to CSV
  * interpretation bands worded as in Section 2.11, with the dose range of each band computed from the
    current D_ref (v1.2 printed fixed mSv values); ELCR reported as an order-of-magnitude indicator;
    D_ref described as a reference dose, not a food-safety limit
  * results laid out as aligned tables (scenarios; per-radionuclide breakdown with each nuclide's
    share of H_diet); wider results panel; the saved report keeps the notation (H_diet,Ra, 226-Ra
    as superscript digits) and the column alignment
  * Parameters tab: age-group selector, screening limits L_i at f = 1 and f = 0.1 (Table 6 and
    Table S10a regenerated for any D_ref, M or coefficient set) and a Source column that marks edited
    coefficients
  * fixes: coefficient edits are no longer lost when the age group changes; typing back the preset
    value removes the override; an invalid coefficient is reported instead of silently ignored;
    all parameters are validated before they are applied
  * the results are recomputed automatically when the age group or the parameters change; Enter in
    any input field runs Calculate
  * traditional indices: nuclides that were not entered are listed as omitted terms
  * "Load example" reproduces the Brazil-nut flour row of Table 7 (published activities, uncertainties
    and per-capita consumption)

v1.2 changes:
  * full age-dependent ICRP Publication 72/119 ingestion coefficients for all eight radionuclides
  * traditional indices: the thorium-series term uses the measured 228-Ra when entered and 232-Th
    otherwise; the report says which one was used
  * the closing note uses the current value of M instead of a hard-coded 550 kg/y

v1.1 additions:
  * "?" help icons with hover tooltips next to every parameter
  * typographic notation (H with 'diet' subscript; mass numbers as superscripts, e.g. 226-Ra, 40-K)
  * colour-coded, easy-to-read results (a summary card + band-coloured scenarios)

Pure standard library (tkinter).  Run:   python hdiet_gui.py
"""

import os
import re
import csv
import json
import math
import datetime
from contextlib import contextmanager
import tkinter as tk
import tkinter.font as tkfont
from tkinter import ttk, messagebox, filedialog, scrolledtext

# =====================================================================
#  DATA / DEFAULTS  (the editable "database")
# =====================================================================
APP_VERSION = "1.4"
APP_TITLE = f"Dietary Hazard Index (H_diet) Calculator  -  v{APP_VERSION}"
CONFIG_FILE = "hdiet_params.json"

NUCLIDES = ["Po-210", "Pb-210", "Ra-228", "Ra-226", "Th-232", "U-238", "Sr-90", "Cs-137"]
ORIGIN = {
    "Po-210": "U-238 series", "Pb-210": "U-238 series", "Ra-228": "Th-232 series",
    "Ra-226": "U-238 series", "Th-232": "Th-232 series", "U-238": "U-238 series",
    "Sr-90": "Anthropogenic", "Cs-137": "Anthropogenic",
}
AGES = ["Infant (Codex)", "1 yr", "5 yr", "10 yr", "15 yr", "Adult"]
# Codex infant construction (Section 2.12): first-year coefficients combined with M_inf instead of M
INFANT = AGES[0]

# Ingestion dose coefficients e_ing (Sv/Bq) for members of the public, ICRP Publication 72 (1996)
# as compiled in ICRP Publication 119 (2012) -- identical to Table S10a of the Supplementary Material.
# INFANT holds the coefficients of the 3-month age group, which the Codex derivation applies to intake
# during the first year of life.
COEFF_PRESET = {
    "Po-210": {INFANT: 2.6e-5, "1 yr": 8.8e-6, "5 yr": 4.4e-6, "10 yr": 2.6e-6, "15 yr": 1.6e-6, "Adult": 1.2e-6},
    "Pb-210": {INFANT: 8.4e-6, "1 yr": 3.6e-6, "5 yr": 2.2e-6, "10 yr": 1.9e-6, "15 yr": 1.9e-6, "Adult": 6.9e-7},
    "Ra-228": {INFANT: 3.0e-5, "1 yr": 5.7e-6, "5 yr": 3.4e-6, "10 yr": 3.9e-6, "15 yr": 5.3e-6, "Adult": 6.9e-7},
    "Ra-226": {INFANT: 4.7e-6, "1 yr": 9.6e-7, "5 yr": 6.2e-7, "10 yr": 8.0e-7, "15 yr": 1.5e-6, "Adult": 2.8e-7},
    "Th-232": {INFANT: 4.6e-6, "1 yr": 4.5e-7, "5 yr": 3.5e-7, "10 yr": 2.9e-7, "15 yr": 2.5e-7, "Adult": 2.3e-7},
    "U-238":  {INFANT: 3.4e-7, "1 yr": 1.2e-7, "5 yr": 8.0e-8, "10 yr": 6.8e-8, "15 yr": 6.7e-8, "Adult": 4.5e-8},
    "Sr-90":  {INFANT: 2.3e-7, "1 yr": 7.3e-8, "5 yr": 4.7e-8, "10 yr": 6.0e-8, "15 yr": 8.0e-8, "Adult": 2.8e-8},
    "Cs-137": {INFANT: 2.1e-8, "1 yr": 1.2e-8, "5 yr": 9.6e-9, "10 yr": 1.0e-8, "15 yr": 1.3e-8, "Adult": 1.3e-8},
}
DEFAULT_PARAMS = {"D_ref": 1.0e-3, "M": 550.0, "M_infant": 200.0, "T": 70.0, "r": 0.057, "f_custom": 0.1,
                  "portion_g_d": 20.0}
CRIT_TARGETS = (0.1, 1.0, 10.0)        # index values of the critical daily intakes (Section 2.12)
DEFAULT_TRAD = {"Ra_ex": 370.0, "Th_ex": 259.0, "K_ex": 4810.0, "Ra_in": 185.0,
                "raeq_Th": 1.43, "raeq_K": 0.077}
DAYS_PER_YEAR = 365.0
BASES = ["dry product, as marketed", "food as consumed"]
# order used to name an index by its nuclides (226-Ra before 228-Ra, as in H_diet,Ra)
IDENT_ORDER = ["Po-210", "Pb-210", "Ra-226", "Ra-228", "Th-232", "U-238", "Sr-90", "Cs-137"]

# Brazil-nut flour: activities, combined uncertainties and national per-capita consumption published
# by Faria da Silva et al. (2026); reproduces the corresponding row of Table 7 of the manuscript.
EXAMPLE = {"name": "Brazil nut flour", "activities": {"Ra-226": (33.0, 1.0), "Ra-228": (23.5, 0.8)},
           "K-40": 180.0, "m_percap": 0.05, "basis": BASES[0]}

_SUP = {"0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴",
        "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹"}


def pretty(n):
    el, mass = n.split("-")
    return "".join(_SUP[d] for d in mass) + el          # "Ra-226" -> superscript 226 + Ra


HELP = {
 "sample": "A name or label for this food sample. Used in the report header and in the diet basket.",
 "age": "Age group whose ICRP-72/119 ingestion dose coefficients are used. Age-specific values are "
        "preset for all eight radionuclides (Supplementary Table S10a); children usually have higher "
        "coefficients, so the screening limits are tighter - except for 137-Cs, which is nearly "
        "age-independent.\n\n"
        "1 yr to 15 yr: the reference consumption M stays at the adult value unless you change it in the "
        "Parameters tab, so the results isolate the effect of the coefficient (Section 2.12).\n\n"
        "Infant (Codex): the Codex infant construction - coefficients for intake during the first year "
        "of life (ICRP age group 3 months) with the infant reference consumption M_inf (default "
        "200 kg/y). IAEA-TECDOC-2011 pairs the same 200 kg/y with the 1-year coefficients: select 1 yr "
        "(and set M = 200 kg/y for the f-based results). Intake-based results do not depend on M.\n\n"
        "Neither approach replaces a complete age-specific dietary assessment.",
 "basis": "Mass basis of the activity concentrations and of the consumption m; both must refer to the "
        "same basis (Section 2.10). For a dry or dehydrated product (e.g. a flour as marketed), f = 1 "
        "means M kilograms of that dry product per year: a hypothetical extreme that should not be "
        "equated with the Codex reference diet, which refers to food as consumed. The choice only "
        "changes the notes of the report.",
 "scenarios": "The same measurements are read under several intake assumptions (Section 2.12). "
        "H_diet scales linearly with the dietary fraction f = m/M, so every scenario is computed at "
        "once:\n\n"
        "  f = 1     concentration screen (the food as the whole diet; a theoretical upper bound)\n"
        "  f = 0.1   Codex assumption (fraction used in the Codex derivation)\n"
        "  f = m/M   population average, from the per-capita consumption m\n"
        "  habitual consumer, from a daily portion (default 20 g/d = 7.3 kg/y)\n"
        "  custom f, any other value you set\n\n"
        "The report also gives the critical daily intakes at which the index reaches 0.1, 1 and 10 "
        "(Table 7, Table S12a).",
 "m_percap": "Per-capita consumption m of this food (kg/y, same mass basis as the activities), e.g. a "
        "national average from household budget surveys. It gives the population-average scenario "
        "f = m/M. National averages include non-consumers, so they are not the intake of a regular "
        "consumer. Leave blank to skip this scenario.",
 "portion": "Daily portion eaten by a hypothetical habitual consumer (g/d). It is converted to "
        "m = portion x 365 / 1000 kg/y and to f = m/M (20 g/d = 7.3 kg/y, f = 0.0133 at "
        "M = 550 kg/y). The default comes from the Parameters tab. Leave blank to skip this scenario.",
 "f": "Custom dietary fraction f = m/M (0 < f <= 1): the share of the whole diet that this food "
      "represents. It is shown as an extra scenario whenever it differs from 1 and 0.1.",
 "activities": "Measured activity concentration C of each radionuclide (Bq/kg) and, optionally, its "
        "combined standard uncertainty u (same units), e.g. from gamma spectrometry.\n\n"
        "Leave C blank for a nuclide that was NOT measured: the index is then a partial index, named "
        "by the nuclides it includes (e.g. H_diet,Ra for 226-Ra + 228-Ra) and a lower bound of the "
        "complete index. Enter 0 only for a nuclide measured as zero.\n\n"
        "Uncertainties are propagated as u_H = sqrt(sum (u_i / L_i)^2), nuclides uncorrelated.",
 "k40": "40-K is EXCLUDED from H_diet on purpose: body potassium is held constant by homeostasis, "
        "so the 40-K dose does not change with how much you eat. This value feeds ONLY the "
        "traditional comparison indices (Ra_eq, H_ex, H_in). The small, fixed 40-K dose must be added "
        "separately where a complete dose accounting is required.",
 "D_ref": "Reference dose (Sv/y) against which the committed effective dose is compared: "
        "H_diet = E / D_ref. Default 1 mSv/y = 1e-3 Sv, the individual dose criterion behind the "
        "Codex guideline levels, the IAEA reference level for commodities and the ICRP public dose "
        "limit for planned exposures. It is a reference dose, not a food-safety limit: natural "
        "radionuclides in food are an existing exposure situation. The dose ranges of the bands "
        "scale with D_ref: with D_ref = 1e-4 Sv, for example, H_diet = 1 corresponds to the "
        "0.1 mSv/y screening level of Band I.",
 "M": "Annual reference food consumption for an adult (kg/y). Default 550 kg/y (Codex Alimentarius "
      "adult reference). Every scenario uses f = m/M. M applies to every age group except "
      "Infant (Codex), which uses M_inf.",
 "M_infant": "Annual reference food consumption for infants, M_inf (kg/y), used only with the age group "
      "Infant (Codex). Default 200 kg/y, the infant consumption of the Codex derivation (Codex infant "
      "construction, Table S10a).",
 "T": "Exposure duration (y) used in the nominal lifetime risk indicator "
      "ELCR = H_diet x D_ref x T x r (Eq. 10). Default 70 years.",
 "r": "Nominal risk coefficient (1/Sv) used in the ELCR. Default 0.057 per Sv (ICRP 103, whole "
      "population). The ICRP coefficient is detriment-adjusted and population-averaged, so the ELCR "
      "is an order-of-magnitude indicator, not an individual probability of cancer.",
 "f_custom": "The custom dietary fraction f loaded by default on the Calculator tab.",
 "portion_g_d": "The daily portion (g/d) of the habitual-consumer scenario loaded by default on the "
        "Calculator tab. The manuscript uses 20 g/d (7.3 kg/y).",
 "coeff": "ICRP-72/119 ingestion dose coefficient e_ing (Sv/Bq) for the selected age group (this "
        "selector and the one on the Calculator tab are linked): the committed effective dose "
        "delivered per becquerel ingested. Editing a value overrides it for that age group only, e.g. "
        "to enter the revised ICRP-158 coefficients as they are published; the Source column then "
        "shows 'edited'. Typing back the preset value removes the override.\n\nThe limit columns give "
        "L_i = D_ref / (f M e_ing,i) (Eq. 7) at f = 1 and f = 0.1 for the applied D_ref and M (M_inf for "
        "Infant (Codex)), and L_i = D_ref / (m e_ing,i) (Eq. 9) for the default habitual portion: Table 6 "
        "(adults) and Table S10a (other ages and infants) regenerated for the current settings.",
 "trad": "Reference values used by the traditional building-material indices (H_ex, H_in, Ra_eq), "
        "shown for comparison only. The thorium-series term uses the measured 228-Ra when it is "
        "entered (the usual practice in food studies, C_Th = A(228-Ra)) and 232-Th otherwise. Change "
        "the reference values only to match a particular standard.",
 "basket": "H_diet is additive across foods (Section 2.10): with f_k = m_k / M for each food k, the "
        "sum of H_diet,k(f_k) is the total committed effective dose from the basket as a fraction of "
        "D_ref, and the condition sum f_k <= 1 is a built-in plausibility check on the consumption "
        "data.\n\nFoods are added from the Calculator tab with the per-capita consumption m (or, if "
        "it is blank, the habitual portion or the custom f). Select a row to change its m. All foods "
        "are recomputed with the age group, parameters and coefficients currently in use.",
}


# =====================================================================
#  COMPUTE CORE  (pure functions -- unit-testable without a GUI)
# =====================================================================
def band_num(h):
    return "I" if h <= 0.1 else "II" if h <= 1.0 else "III" if h <= 10.0 else "IV"


def band_range(b, D_ref):
    d = D_ref * 1000.0                                   # mSv/y
    return {"I": f"<= {0.1 * d:g} mSv/y", "II": f"{0.1 * d:g}-{d:g} mSv/y",
            "III": f"{d:g}-{10 * d:g} mSv/y", "IV": f"> {10 * d:g} mSv/y"}[b]


def band_desc(h, D_ref=1.0e-3):
    """Interpretation bands of Section 2.11; the dose range follows the current D_ref."""
    b = band_num(h)
    default = abs(D_ref - 1.0e-3) < 1e-12
    if b == "I":
        text = ("Below the screening level (WHO individual-dose criterion for drinking water)" if default
                else "Below the screening level (one tenth of the reference dose)")
    elif b == "II":
        text = ("Below the reference dose but above the screening level - record and monitor" if default
                else "Below the reference dose but above one tenth of it - record and monitor")
    else:
        text = {"III": "Exceeds the reference dose under the assumed intake - re-evaluate with realistic "
                       "intake data",
                "IV": "Priority for detailed assessment"}[b]
    return f"{text} ({band_range(b, D_ref)})"


def eff_coeff(nuclide, age, preset, overrides):
    if (nuclide, age) in overrides:
        return overrides[(nuclide, age)]
    d = preset[nuclide]
    return d.get(age, d["Adult"])


def screening_limit(e, D_ref, M, f=1.0):
    """Eq. (7): L_i = D_ref / (f M e_ing,i), in Bq/kg."""
    return D_ref / (f * M * e) if e > 0 else float("inf")


def limit_per_intake(e, D_ref, m):
    """Eq. (9): L_i = D_ref / (m e_ing,i), in Bq/kg, for an intake m in kg/y."""
    return D_ref / (m * e) if e > 0 and m > 0 else float("inf")


def ref_consumption(age, params):
    """Reference annual consumption (kg/y) of the age group (Section 2.12): M_inf for the Codex infant
    construction, the adult M otherwise (which isolates the effect of the coefficient)."""
    return params.get("M_infant", DEFAULT_PARAMS["M_infant"]) if age == INFANT else params["M"]


def params_for_age(age, params):
    """Copy of params whose M is the reference consumption of the age group."""
    p = dict(params)
    p["M"] = ref_consumption(age, params)
    return p


def scenario_list(params, m_percap=None, portion_g_d=None, f_custom=None):
    """Intake scenarios of Section 2.12 as (key, f, description)."""
    M = params["M"]
    sc = [("f1", 1.0, "concentration screen"), ("f01", 0.1, "Codex assumption")]
    if m_percap:
        sc.append(("pop", m_percap / M, f"population average, m = {m_percap:g} kg/y"))
    if portion_g_d:
        m_hab = portion_g_d * DAYS_PER_YEAR / 1000.0
        sc.append(("hab", m_hab / M, f"habitual consumer, {portion_g_d:g} g/d = {m_hab:.3g} kg/y"))
    if f_custom and abs(f_custom - 1.0) > 1e-12 and abs(f_custom - 0.1) > 1e-12:
        sc.append(("fc", float(f_custom), "custom f"))
    return sc


def ident_order(names):
    return sorted(names, key=IDENT_ORDER.index)


def lim_fmt(x):
    """Screening limit formatted as in Table 6."""
    return f"{x:.0f}" if x >= 1000 else f"{x:.3g}"


def index_subscript(entered):
    """Subscript that identifies the index by the nuclides it includes (Section 2.10) and whether the
    index is partial."""
    if len(entered) == len(NUCLIDES):
        return "diet", False
    if set(entered) == {"Ra-226", "Ra-228"}:
        return "diet,Ra", True
    return "diet", True


def traditional(activities, K, trad):
    """Building-material indices, for comparison only. C_Th: measured 228-Ra when available (standard
    practice in food studies, C_Th = A(228-Ra)); otherwise 232-Th. Nuclides not entered add nothing."""
    Ra = activities.get("Ra-226", 0.0)
    if "Ra-228" in activities and (activities["Ra-228"] > 0 or "Th-232" not in activities):
        Th, th_source = activities["Ra-228"], "Ra-228"
    elif "Th-232" in activities:
        Th, th_source = activities["Th-232"], "Th-232"
    else:
        Th, th_source = 0.0, None
    Raeq = Ra + trad["raeq_Th"] * Th + trad["raeq_K"] * K
    Hex = Ra / trad["Ra_ex"] + Th / trad["Th_ex"] + K / trad["K_ex"]
    Hin = Ra / trad["Ra_in"] + Th / trad["Th_ex"] + K / trad["K_ex"]
    Kpct = (trad["raeq_K"] * K / Raeq * 100.0) if Raeq > 0 else 0.0
    return {"Raeq": Raeq, "Hex": Hex, "Hin": Hin, "Kpct": Kpct, "Th_source": th_source}


def compute(activities, uncertainties, age, params, trad, preset, overrides, scenarios, k40=None):
    """activities: {nuclide: C (Bq/kg)} for the measured nuclides only (blank fields are absent);
    uncertainties: {nuclide: u (Bq/kg)}; scenarios: output of scenario_list()."""
    D_ref, M, T, r = params["D_ref"], params["M"], params["T"], params["r"]
    entered = [n for n in NUCLIDES if n in activities]
    per, h1, var1 = [], 0.0, 0.0
    for n in entered:
        C = activities[n]
        u = uncertainties.get(n, 0.0)
        e = eff_coeff(n, age, preset, overrides)
        L1 = screening_limit(e, D_ref, M, 1.0)
        ok = math.isfinite(L1) and L1 > 0
        q = C / L1 if ok else 0.0
        h1 += q
        var1 += (u / L1) ** 2 if ok else 0.0
        per.append({"nuclide": n, "C": C, "u": u, "e": e, "L_f1": L1, "contrib_f1": q})
    u1 = math.sqrt(var1)
    for p in per:
        p["share"] = p["contrib_f1"] / h1 * 100.0 if h1 > 0 else 0.0
    scen = []
    for key, f, note in scenarios:
        h = f * h1                                       # L_i scales as 1/f, so H scales as f
        scen.append({"key": key, "f": f, "note": note, "H": h, "u": f * u1,
                     "E_mSv": h * D_ref * 1000.0, "ELCR": h * D_ref * T * r, "band": band_num(h)})
    # critical daily intakes (Section 2.12): m_d* = H D_ref / (0.365 sum_i C_i e_ing,i), in g/d;
    # since H(f = 1) = M sum_i C_i e_ing,i / D_ref, this is H M / H(f = 1) in kg/y, independent of M
    crit = []
    for t in CRIT_TARGETS:
        if h1 > 0:
            g_d = t * M / h1 * 1000.0 / DAYS_PER_YEAR
            crit.append({"H": t, "g_d": g_d, "u": g_d * u1 / h1})
        else:
            crit.append({"H": t, "g_d": float("inf"), "u": 0.0})
    return {"entered": entered, "per": per, "H1": h1, "u1": u1, "scen": scen, "crit": crit,
            "trad": traditional(activities, k40 or 0.0, trad)}


def basket_summary(items, age, params, trad, preset, overrides):
    """Section 2.10: sum over foods k of H_diet,k(f_k), with f_k = m_k / M."""
    rows, sum_f, H, var = [], 0.0, 0.0, 0.0
    for it in items:
        res = compute(it["activities"], it["unc"], age, params, trad, preset, overrides, [])
        f = it["m"] / params["M"]
        sub, partial = index_subscript(res["entered"])
        rows.append({"H1": res["H1"], "u1": res["u1"], "f": f, "H": f * res["H1"], "u": f * res["u1"],
                     "sub": sub, "partial": partial, "entered": res["entered"]})
        sum_f += f
        H += f * res["H1"]
        var += (f * res["u1"]) ** 2
    tot = {"n": len(items), "sum_f": sum_f, "H": H, "u": math.sqrt(var), "band": band_num(H),
           "E_mSv": H * params["D_ref"] * 1000.0, "ELCR": H * params["D_ref"] * params["T"] * params["r"],
           "partial": any(r_["partial"] for r_ in rows)}
    return rows, tot


def fmt_value(h, u=0.0):
    """Value (and uncertainty, 2 significant figures) formatted for the report."""
    if h == 0:
        return "0"
    if abs(h) < 0.01:
        return f"{h:.2e}" + (f" ± {u:.1e}" if u > 0 else "")
    if u > 0:
        u2 = float(f"{u:.2g}")                           # round u first (0.0996 -> 0.10, not 0.100)
        d = min(6, max(0, 1 - int(math.floor(math.log10(u2)))))
        return f"{h:.{d}f} ± {u2:.{d}f}"
    a = abs(h)
    return f"{h:.0f}" if a >= 100 else f"{h:.1f}" if a >= 10 else f"{h:.2f}" if a >= 1 else f"{h:.3f}"


# =====================================================================
#  Tooltip + help icon
# =====================================================================
class ToolTip:
    def __init__(self, widget, text):
        self.widget = widget
        self.text = text
        self.tip = None
        widget.bind("<Enter>", self.show)
        widget.bind("<Leave>", self.hide)

    def show(self, _=None):
        if self.tip:
            return
        x = self.widget.winfo_rootx() + 18
        y = self.widget.winfo_rooty() + 20
        self.tip = tk.Toplevel(self.widget)
        self.tip.wm_overrideredirect(True)
        self.tip.wm_geometry(f"+{x}+{y}")
        tk.Label(self.tip, text=self.text, justify="left", background="#FFFCE8",
                 relief="solid", borderwidth=1, font=("Segoe UI", 9),
                 wraplength=360, padx=7, pady=5).pack()

    def hide(self, _=None):
        if self.tip:
            self.tip.destroy()
            self.tip = None


def help_icon(parent, text):
    lab = ttk.Label(parent, text="ⓘ", foreground="#1155CC",
                    cursor="question_arrow", font=("Segoe UI", 11, "bold"))
    ToolTip(lab, text)
    return lab


BAND_COLORS = {"I": "#2E7D32", "II": "#B8860B", "III": "#E07B00", "IV": "#C0392B"}


# =====================================================================
#  GUI
# =====================================================================
class HdietApp:
    def __init__(self, root):
        self.root = root
        root.title(APP_TITLE)
        root.geometry("1120x780")
        root.minsize(1000, 720)
        self.params = dict(DEFAULT_PARAMS)
        self.trad = dict(DEFAULT_TRAD)
        self.overrides = {}
        self.act_vars = {}
        self.unc_vars = {}
        self.param_vars = {}
        self.trad_vars = {}
        self.coeff_vars = {}
        self.coeff_shown = {}
        self.limit_labels = {}
        self.basket = []
        self.last_report = ""
        self._has_result = False

        self._style()
        self._build_header()
        self.nb = ttk.Notebook(root)
        self.nb.pack(fill="both", expand=True, padx=10, pady=(0, 10))
        self._build_calculator_tab()
        self._build_basket_tab()
        self._build_parameters_tab()
        self._build_help_tab()
        self._table_age = self.age_var.get()
        if os.path.exists(CONFIG_FILE):
            self._load_config(CONFIG_FILE, silent=True)
        self._refresh_coeff_table()
        self.nb.bind("<<NotebookTabChanged>>", lambda e: self._refresh_basket())

    def _style(self):
        s = ttk.Style()
        try:
            s.theme_use("clam")
        except Exception:
            pass
        s.configure("TLabel", font=("Segoe UI", 10))
        s.configure("TButton", font=("Segoe UI", 10))
        s.configure("Head.TLabel", font=("Segoe UI", 15, "bold"), foreground="#0F3D5C")
        s.configure("Sub.TLabel", font=("Segoe UI", 9), foreground="#555")
        s.configure("Sect.TLabel", font=("Segoe UI", 10, "bold"), foreground="#0F7173")
        s.configure("Accent.TButton", font=("Segoe UI", 10, "bold"))
        s.configure("Treeview", rowheight=22, font=("Segoe UI", 10))
        s.configure("Treeview.Heading", font=("Segoe UI", 9, "bold"))

    def _hdiet_label(self, parent, prefix="", suffix="", base="Head.TLabel", subfont=("Segoe UI", 10, "bold")):
        fr = ttk.Frame(parent)
        if prefix:
            ttk.Label(fr, text=prefix, style=base).pack(side="left")
        ttk.Label(fr, text="H", style=base).pack(side="left")
        ttk.Label(fr, text="diet", font=subfont, foreground="#0F3D5C").pack(side="left", anchor="s", pady=(0, 3))
        if suffix:
            ttk.Label(fr, text=suffix, style=base).pack(side="left")
        return fr

    def _build_header(self):
        top = ttk.Frame(self.root)
        top.pack(fill="x", padx=12, pady=(10, 4))
        self._hdiet_label(top, prefix="Dietary Hazard Index   (", suffix=")").pack(anchor="w")
        ttk.Label(top, text="Enter your data, press Calculate, and every intake scenario is computed "
                            "automatically.  Hover the ⓘ icons for help.",
                  style="Sub.TLabel").pack(anchor="w")

    # ---------------------------------------------------------------
    #  CALCULATOR TAB
    # ---------------------------------------------------------------
    def _build_calculator_tab(self):
        tab = ttk.Frame(self.nb)
        self.nb.add(tab, text="  Calculator  ")
        tab.columnconfigure(1, weight=1)
        tab.rowconfigure(0, weight=1)

        left = ttk.Frame(tab, padding=(6, 6))
        left.grid(row=0, column=0, sticky="ns")

        def entry(var, width):
            e = ttk.Entry(left, textvariable=var, width=width)
            e.bind("<Return>", lambda _e: self.on_calculate())     # Enter = Calculate
            return e

        def field(r, label, var, helpkey, width=24):
            ttk.Label(left, text=label).grid(row=r, column=0, sticky="w", padx=(0, 6))
            entry(var, width).grid(row=r, column=1, columnspan=2, sticky="w", pady=1)
            help_icon(left, HELP[helpkey]).grid(row=r, column=3, sticky="w", padx=(4, 0))

        def section(r, text, helpkey=None):
            fr = ttk.Frame(left)
            fr.grid(row=r, column=0, columnspan=4, sticky="w", pady=(0, 2))
            ttk.Label(fr, text=text, style="Sect.TLabel").pack(side="left")
            if helpkey:
                help_icon(fr, HELP[helpkey]).pack(side="left", padx=(5, 0))

        # sample
        section(0, "Sample")
        self.sample_var = tk.StringVar()
        field(1, "Sample name", self.sample_var, "sample")
        ttk.Label(left, text="Age group").grid(row=2, column=0, sticky="w")
        self.age_var = tk.StringVar(value="Adult")
        cb = ttk.Combobox(left, textvariable=self.age_var, values=AGES, width=22, state="readonly")
        cb.grid(row=2, column=1, columnspan=2, sticky="w", pady=1)
        cb.bind("<<ComboboxSelected>>", self._on_age_change)
        help_icon(left, HELP["age"]).grid(row=2, column=3, sticky="w", padx=(4, 0))
        ttk.Label(left, text="Mass basis").grid(row=3, column=0, sticky="w")
        self.basis_var = tk.StringVar(value=BASES[0])
        ttk.Combobox(left, textvariable=self.basis_var, values=BASES, width=22,
                     state="readonly").grid(row=3, column=1, columnspan=2, sticky="w", pady=1)
        help_icon(left, HELP["basis"]).grid(row=3, column=3, sticky="w", padx=(4, 0))

        # intake scenarios
        ttk.Separator(left, orient="horizontal").grid(row=4, column=0, columnspan=4, sticky="ew", pady=5)
        section(5, "Intake scenarios", "scenarios")
        self.m_var = tk.StringVar()
        field(6, "Per-capita m (kg/y)", self.m_var, "m_percap")
        self.portion_var = tk.StringVar(value=f"{self.params['portion_g_d']:g}")
        field(7, "Habitual portion (g/d)", self.portion_var, "portion")
        self.fc_var = tk.StringVar(value=f"{self.params['f_custom']:g}")
        field(8, "Custom fraction f", self.fc_var, "f")

        # activities
        ttk.Separator(left, orient="horizontal").grid(row=9, column=0, columnspan=4, sticky="ew", pady=5)
        section(10, "Activity concentrations (Bq/kg)", "activities")
        ttk.Label(left, text="C", style="Sub.TLabel").grid(row=11, column=1, sticky="w")
        ttk.Label(left, text="± u (optional)", style="Sub.TLabel").grid(row=11, column=2, sticky="w")
        r0 = 12
        for i, n in enumerate(NUCLIDES):
            ttk.Label(left, text=pretty(n), font=("Segoe UI", 10)).grid(row=r0 + i, column=0, sticky="w")
            v = tk.StringVar()
            self.act_vars[n] = v
            entry(v, 11).grid(row=r0 + i, column=1, sticky="w", pady=1)
            uv = tk.StringVar()
            self.unc_vars[n] = uv
            entry(uv, 9).grid(row=r0 + i, column=2, sticky="w", padx=(4, 0), pady=1)
        rk = r0 + len(NUCLIDES)
        ttk.Label(left, text=pretty("K-40") + "  (comparison only)",
                  foreground="#7A6A00", font=("Segoe UI", 10)).grid(row=rk, column=0, sticky="w")
        self.act_vars["K-40"] = tk.StringVar()
        entry(self.act_vars["K-40"], 11).grid(row=rk, column=1, sticky="w", pady=1)
        help_icon(left, HELP["k40"]).grid(row=rk, column=3, sticky="w", padx=(4, 0))

        btns = ttk.Frame(left)
        btns.grid(row=rk + 1, column=0, columnspan=4, sticky="w", pady=(10, 0))
        ttk.Button(btns, text="Calculate", style="Accent.TButton",
                   command=self.on_calculate).pack(side="left", padx=(0, 6))
        ttk.Button(btns, text="Add to basket", command=self.add_to_basket).pack(side="left", padx=3)
        btns2 = ttk.Frame(left)
        btns2.grid(row=rk + 2, column=0, columnspan=4, sticky="w", pady=(6, 0))
        ttk.Button(btns2, text="Load example", command=self.load_example).pack(side="left", padx=(0, 6))
        ttk.Button(btns2, text="Clear", command=self.on_clear).pack(side="left", padx=3)

        right = ttk.Frame(tab, padding=(6, 6))
        right.grid(row=0, column=1, sticky="nsew")
        right.rowconfigure(1, weight=1)
        right.columnconfigure(0, weight=1)
        head = ttk.Frame(right)
        head.grid(row=0, column=0, sticky="ew", columnspan=2)
        ttk.Label(head, text="Results", style="Sect.TLabel").pack(side="left")
        ttk.Button(head, text="Save report...", command=self.save_report).pack(side="right")
        self.out = tk.Text(right, wrap="word", height=30, background="#FCFCFD",
                           relief="solid", borderwidth=1, padx=10, pady=8, font=("Consolas", 10))
        self.out.grid(row=1, column=0, sticky="nsew", pady=(4, 0))
        sb = ttk.Scrollbar(right, command=self.out.yview)
        sb.grid(row=1, column=1, sticky="ns", pady=(4, 0))
        self.out.configure(yscrollcommand=sb.set)
        self._config_tags()
        self.out.configure(state="disabled")
        self._banner()

    # column layout of the report tables, in character widths of the report font
    SCEN_COLS = (10, 20, 5)                  # f | H +- u | band | (scenario description)
    TABLE_COLS = (9, 15, 14, 11, 9)          # nuclide | C +- u | e_ing | L | C/L | (share)

    def _config_tags(self):
        o = self.out
        fam = "Consolas"
        self.fonts = F = {
            "mono": tkfont.Font(family=fam, size=10),
            "bold": tkfont.Font(family=fam, size=10, weight="bold"),
            "dim": tkfont.Font(family=fam, size=9),
            "small": tkfont.Font(family=fam, size=8),
            "title": tkfont.Font(family=fam, size=13, weight="bold"),
            "sect": tkfont.Font(family=fam, size=11, weight="bold"),
            "big": tkfont.Font(family=fam, size=20, weight="bold"),
            "dot": tkfont.Font(family=fam, size=11, weight="bold"),
        }
        o.configure(font=F["mono"])
        o.tag_configure("title", font=F["title"], foreground="#0F3D5C", spacing3=2)
        o.tag_configure("sect", font=F["sect"], foreground="#0F7173", spacing1=12, spacing3=3)
        o.tag_configure("dim", font=F["dim"], foreground="#777")
        o.tag_configure("head", font=F["mono"], foreground="#777")
        o.tag_configure("mono", font=F["mono"])
        o.tag_configure("key", font=F["bold"])
        o.tag_configure("ghost", font=F["dot"], foreground="#FCFCFD")    # invisible bullet (alignment)
        o.tag_configure("warn", font=F["bold"], foreground="#C0392B")
        o.tag_configure("okay", font=F["bold"], foreground="#2E7D32")
        for b, c in BAND_COLORS.items():
            o.tag_configure("b" + b, foreground=c, font=F["bold"])
            o.tag_configure("big" + b, foreground=c, font=F["big"])
            o.tag_configure("dot" + b, foreground=c, font=F["dot"])
        o.tag_configure("sub", offset=-3, font=F["small"])       # created last: wins the font
        o.tag_configure("sup", offset=5, font=F["small"])
        # hanging indents (continuation lines of a wrapped line) and tab stops of the two tables
        cw = F["mono"].measure("0")
        x0 = F["mono"].measure("   ") + F["dot"].measure("● ")
        stops, x = [], x0
        for w in self.SCEN_COLS:
            x += w * cw
            stops.append(x)
        o.tag_configure("scen", tabs=tuple(stops), lmargin2=stops[-1])
        stops, x = [], 3 * cw
        for w in self.TABLE_COLS:
            x += w * cw
            stops.append(x)
        o.tag_configure("tbl", tabs=tuple(stops), wrap="none")     # a table row never breaks
        o.tag_configure("hang3", lmargin2=3 * cw)
        o.tag_configure("hangidx", lmargin2=F["bold"].measure("Index  "))
        o.tag_configure("note", lmargin2=F["dim"].measure(" - "))

    def _banner(self):
        self._has_result = False
        self.last_report = ""
        o = self.out
        o.configure(state="normal")
        o.delete("1.0", "end")
        o.insert("end", "Enter a sample's activity concentrations on the left and press ", "mono")
        o.insert("end", "Calculate", "key")
        o.insert("end", ".\n\nTip: press ", "mono")
        o.insert("end", "Load example", "key")
        o.insert("end", " to fill Brazil-nut flour with its published values and see a worked, colour-coded "
                        "result with all intake scenarios (with the default parameters it reproduces the "
                        "Brazil-nut row of Table 7).\n", "mono")
        o.configure(state="disabled")

    # ---------------------------------------------------------------
    #  DIET BASKET TAB
    # ---------------------------------------------------------------
    def _build_basket_tab(self):
        tab = ttk.Frame(self.nb, padding=10)
        self.nb.add(tab, text="  Diet basket  ")
        tab.columnconfigure(0, weight=1)
        tab.rowconfigure(1, weight=1)

        head = ttk.Frame(tab)
        head.grid(row=0, column=0, sticky="w")
        ttk.Label(head, text="Diet basket - the index is additive across foods (Section 2.10)",
                  style="Sect.TLabel").pack(side="left")
        help_icon(head, HELP["basket"]).pack(side="left", padx=(5, 0))

        cols = ("food", "index", "H1", "u1", "m", "f", "Hf")
        heads = ("Food", "Index", "H_diet (f = 1)", "± u", "m (kg/y)", "f = m/M", "H_diet (f)")
        widths = (220, 170, 110, 70, 90, 90, 110)
        frame = ttk.Frame(tab)
        frame.grid(row=1, column=0, sticky="nsew", pady=(6, 6))
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(0, weight=1)
        self.tree = ttk.Treeview(frame, columns=cols, show="headings", selectmode="extended", height=10)
        for c, h, w in zip(cols, heads, widths):
            self.tree.heading(c, text=h)
            self.tree.column(c, width=w, anchor="w" if c in ("food", "index") else "e", stretch=(c == "food"))
        self.tree.grid(row=0, column=0, sticky="nsew")
        tsb = ttk.Scrollbar(frame, command=self.tree.yview)
        tsb.grid(row=0, column=1, sticky="ns")
        self.tree.configure(yscrollcommand=tsb.set)
        self.tree.bind("<<TreeviewSelect>>", self._on_basket_select)

        ctrl = ttk.Frame(tab)
        ctrl.grid(row=2, column=0, sticky="w")
        ttk.Label(ctrl, text="m of the selected food (kg/y)").pack(side="left")
        self.basket_m_var = tk.StringVar()
        ttk.Entry(ctrl, textvariable=self.basket_m_var, width=10).pack(side="left", padx=(6, 4))
        ttk.Button(ctrl, text="Update m", command=self.basket_update_m).pack(side="left", padx=3)
        ttk.Button(ctrl, text="Remove selected", command=self.basket_remove).pack(side="left", padx=3)
        ttk.Button(ctrl, text="Clear basket", command=self.basket_clear).pack(side="left", padx=3)
        ttk.Button(ctrl, text="Export CSV...", command=self.basket_export).pack(side="left", padx=3)

        self.basket_total = tk.Label(tab, text="", justify="left", anchor="w", font=("Segoe UI", 11, "bold"),
                                     foreground="#333")
        self.basket_total.grid(row=3, column=0, sticky="ew", pady=(10, 2))
        self.basket_check = tk.Label(tab, text="", justify="left", anchor="w", font=("Segoe UI", 10),
                                     foreground="#555", wraplength=900)
        self.basket_check.grid(row=4, column=0, sticky="ew")
        ttk.Label(tab, text="Each food k contributes f_k x H_diet,k(f = 1), with f_k = m_k / M. All foods use the "
                            "age group, parameters and coefficients currently in use; uncertainties are combined "
                            "as independent.", style="Sub.TLabel", wraplength=900,
                  justify="left").grid(row=5, column=0, sticky="w", pady=(6, 0))

    def _refresh_basket(self):
        if not hasattr(self, "tree"):
            return
        self.tree.delete(*self.tree.get_children())
        if not self.basket:
            self.basket_total.configure(text="The basket is empty. Add foods from the Calculator tab "
                                             "(button 'Add to basket').", foreground="#555")
            self.basket_check.configure(text="")
            return
        age = self.age_var.get()
        P = params_for_age(age, self.params)
        rows, tot = basket_summary(self.basket, age, P, self.trad, COEFF_PRESET, self.overrides)
        for k, (it, row) in enumerate(zip(self.basket, rows)):
            if row["partial"] and row["sub"] == "diet":
                idx = "partial: " + " + ".join(pretty(n) for n in ident_order(row["entered"]))
            else:
                idx = "H_" + row["sub"] + (" (partial)" if row["partial"] else " (complete)")
            self.tree.insert("", "end", iid=str(k), values=(
                it["name"], idx, fmt_value(row["H1"]), f"{row['u1']:.2g}" if row["u1"] > 0 else "-",
                f"{it['m']:.3g}", f"{row['f']:.3g}", fmt_value(row["H"])))
        b = tot["band"]
        self.basket_total.configure(
            text=(f"Basket total ({tot['n']} food{'s' if tot['n'] > 1 else ''}):   "
                  f"H_diet = {fmt_value(tot['H'], tot['u'])}   Band {b}   dose = {tot['E_mSv']:.3g} mSv/y   "
                  f"ELCR ~ {tot['ELCR']:.1e}\n"
                  f"sum f = {tot['sum_f']:.3g}   ({100 * tot['sum_f']:.2g} % of M = {P['M']:g} kg/y)"),
            foreground=BAND_COLORS[b])
        if tot["sum_f"] <= 1.0:
            check = ("Plausibility check passed: sum f <= 1, i.e. the intakes fit within the annual reference "
                     "consumption M.")
        else:
            check = ("Plausibility check FAILED: sum f > 1, i.e. the intakes exceed the annual reference "
                     "consumption M - check the consumption data.")
        check += "  " + band_desc(tot["H"], self.params["D_ref"]) + "."
        if tot["partial"]:
            check += "  Partial indices are included, so the total is a lower bound."
        self.basket_check.configure(text=check)

    def _on_basket_select(self, _=None):
        sel = self.tree.selection()
        if len(sel) == 1:
            self.basket_m_var.set(f"{self.basket[int(sel[0])]['m']:g}")

    def basket_update_m(self):
        sel = self.tree.selection()
        if len(sel) != 1:
            messagebox.showwarning("Diet basket", "Select one food first.")
            return
        try:
            m = self._num_or_none(self.basket_m_var.get(), "m")
            M = ref_consumption(self.age_var.get(), self.params)
            if m is None or m <= 0 or m > M:
                raise ValueError(f"m must be greater than 0 and not exceed M = {M:g} kg/y")
        except ValueError as e:
            messagebox.showerror("Invalid value", str(e))
            return
        self.basket[int(sel[0])]["m"] = m
        self._refresh_basket()

    def basket_remove(self):
        for iid in sorted((int(i) for i in self.tree.selection()), reverse=True):
            del self.basket[iid]
        self._refresh_basket()

    def basket_clear(self):
        if self.basket and messagebox.askyesno("Diet basket", "Remove all foods from the basket?"):
            self.basket = []
            self._refresh_basket()

    def basket_export(self):
        if not self.basket:
            messagebox.showwarning("Diet basket", "The basket is empty.")
            return
        path = filedialog.asksaveasfilename(defaultextension=".csv", initialfile="Hdiet_basket.csv",
                                            filetypes=[("CSV", "*.csv")])
        if not path:
            return
        age = self.age_var.get()
        P = params_for_age(age, self.params)
        rows, tot = basket_summary(self.basket, age, P, self.trad, COEFF_PRESET, self.overrides)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([f"H_diet calculator v{APP_VERSION}", f"age group: {age}",
                        f"D_ref = {P['D_ref']:g} Sv", f"M = {P['M']:g} kg/y"])
            w.writerow(["food", "nuclides included", "partial", "H_diet(f=1)", "u(f=1)", "m (kg/y)", "f = m/M",
                        "H_diet(f)", "u(f)"])
            for it, row in zip(self.basket, rows):
                w.writerow([it["name"], " + ".join(ident_order(row["entered"])), "yes" if row["partial"] else "no",
                            f"{row['H1']:.6g}", f"{row['u1']:.3g}", f"{it['m']:.6g}", f"{row['f']:.6g}",
                            f"{row['H']:.6g}", f"{row['u']:.3g}"])
            w.writerow(["TOTAL", "", "yes" if tot["partial"] else "no", "", "", "", f"{tot['sum_f']:.6g}",
                        f"{tot['H']:.6g}", f"{tot['u']:.3g}"])
            w.writerow(["band", tot["band"], "dose (mSv/y)", f"{tot['E_mSv']:.6g}", "ELCR (Eq. 10)",
                        f"{tot['ELCR']:.3g}", "sum f <= 1", "yes" if tot["sum_f"] <= 1 else "no"])
        messagebox.showinfo("Diet basket", f"Saved to\n{path}")

    # ---------------------------------------------------------------
    #  PARAMETERS TAB
    # ---------------------------------------------------------------
    def _build_parameters_tab(self):
        tab = ttk.Frame(self.nb, padding=10)
        self.nb.add(tab, text="  Parameters (database)  ")

        ttk.Label(tab, text="Framework parameters", style="Sect.TLabel").grid(
            row=0, column=0, columnspan=6, sticky="w")
        pr = [("Reference dose  D_ref  (Sv)", "D_ref"),
              ("Annual reference consumption  M  (kg/y)", "M"),
              ("Infant reference consumption  M_inf  (kg/y)", "M_infant"),
              ("Exposure duration  T  (y, for ELCR)", "T"),
              ("Risk coefficient  r  (1/Sv, for ELCR)", "r"),
              ("Default custom fraction  f", "f_custom"),
              ("Default habitual daily portion  (g/d)", "portion_g_d")]
        for i, (lab, key) in enumerate(pr):
            ttk.Label(tab, text=lab).grid(row=1 + i, column=0, sticky="w", pady=1)
            v = tk.StringVar(value=repr(self.params[key]))
            self.param_vars[key] = v
            ttk.Entry(tab, textvariable=v, width=14).grid(row=1 + i, column=1, sticky="w", padx=(6, 4))
            help_icon(tab, HELP[key]).grid(row=1 + i, column=2, sticky="w")

        r0 = 1 + len(pr)                                 # first row below the parameter entries
        ttk.Separator(tab, orient="horizontal").grid(row=r0, column=0, columnspan=7, sticky="ew", pady=8)
        h2 = ttk.Frame(tab)
        h2.grid(row=r0 + 1, column=0, columnspan=7, sticky="w")
        ttk.Label(h2, text="Ingestion dose coefficients and screening limits  -  age group",
                  style="Sect.TLabel").pack(side="left")
        cb = ttk.Combobox(h2, textvariable=self.age_var, values=AGES, width=14, state="readonly")
        cb.pack(side="left", padx=(6, 0))
        cb.bind("<<ComboboxSelected>>", self._on_age_change)
        help_icon(h2, HELP["coeff"]).pack(side="left", padx=(5, 0))
        heads = ["Nuclide", "Origin", "e_ing (Sv/Bq)", "L, f = 1 (Bq/kg)", "L, f = 0.1 (Bq/kg)",
                 "L, portion (Bq/kg)", "Source"]
        for c, t in enumerate(heads):
            lab = ttk.Label(tab, text=t, style="Sub.TLabel")
            lab.grid(row=r0 + 2, column=c, sticky="w", padx=(0 if c < 2 else 6, 0))
            if c == 5:
                self.portion_head = lab                  # shows the portion in use (Eq. 9)
        rn = r0 + 3                                      # first nuclide row
        for i, n in enumerate(NUCLIDES):
            ttk.Label(tab, text=pretty(n), font=("Segoe UI", 10)).grid(row=rn + i, column=0, sticky="w")
            ttk.Label(tab, text=ORIGIN[n], style="Sub.TLabel").grid(row=rn + i, column=1, sticky="w")
            v = tk.StringVar()
            self.coeff_vars[n] = v
            ttk.Entry(tab, textvariable=v, width=14).grid(row=rn + i, column=2, sticky="w", padx=6)
            l1 = ttk.Label(tab, text="")
            l1.grid(row=rn + i, column=3, sticky="w", padx=6)
            l01 = ttk.Label(tab, text="")
            l01.grid(row=rn + i, column=4, sticky="w", padx=6)
            lp = ttk.Label(tab, text="")
            lp.grid(row=rn + i, column=5, sticky="w", padx=6)
            src = ttk.Label(tab, text="", style="Sub.TLabel")
            src.grid(row=rn + i, column=6, sticky="w", padx=6)
            self.limit_labels[n] = (l1, l01, lp, src)
        rb = rn + len(NUCLIDES)                          # first row below the coefficient table
        ttk.Label(tab, text="Editing a coefficient overrides it for the age group shown only (press Apply changes); "
                            "the limits follow Eq. (7) with the applied D_ref and M (M_inf for Infant (Codex)) "
                            "and Eq. (9) for the default habitual portion.",
                  style="Sub.TLabel").grid(row=rb, column=0, columnspan=7, sticky="w", pady=(2, 0))

        ttk.Separator(tab, orient="horizontal").grid(row=rb + 1, column=0, columnspan=7, sticky="ew", pady=8)
        h3 = ttk.Frame(tab)
        h3.grid(row=rb + 2, column=0, columnspan=7, sticky="w")
        ttk.Label(h3, text="Building-material reference values (comparison indices)",
                  style="Sect.TLabel").pack(side="left")
        help_icon(h3, HELP["trad"]).pack(side="left", padx=(5, 0))
        tr = [("H_ex / Ra_eq: Ra divisor", "Ra_ex"), ("Th divisor", "Th_ex"),
              ("K divisor", "K_ex"), ("H_in: Ra divisor", "Ra_in"),
              ("Ra_eq: Th factor", "raeq_Th"), ("Ra_eq: K factor", "raeq_K")]
        for i, (lab, key) in enumerate(tr):
            rr = rb + 3 + i // 2
            cc = (i % 2) * 2
            ttk.Label(tab, text=lab).grid(row=rr, column=cc, sticky="w", pady=1)
            v = tk.StringVar(value=repr(self.trad[key]))
            self.trad_vars[key] = v
            ttk.Entry(tab, textvariable=v, width=12).grid(row=rr, column=cc + 1, sticky="w", padx=(6, 18))

        bar = ttk.Frame(tab)
        bar.grid(row=rb + 7, column=0, columnspan=7, sticky="w", pady=(12, 0))
        ttk.Button(bar, text="Apply changes", style="Accent.TButton",
                   command=self.apply_params).pack(side="left", padx=(0, 6))
        ttk.Button(bar, text="Restore defaults", command=self.restore_defaults).pack(side="left", padx=3)
        ttk.Button(bar, text="Save database...", command=self.save_config).pack(side="left", padx=3)
        ttk.Button(bar, text="Load database...", command=lambda: self._load_config()).pack(side="left", padx=3)

    def _build_help_tab(self):
        tab = ttk.Frame(self.nb, padding=10)
        self.nb.add(tab, text="  Help  ")
        txt = scrolledtext.ScrolledText(tab, wrap="word", font=("Consolas", 10), background="#FCFCFD",
                                        padx=8, pady=6)
        txt.pack(fill="both", expand=True)
        txt.insert("1.0", HELP_TEXT)
        txt.configure(state="disabled")

    # ---------------------------------------------------------------
    #  helpers / actions
    # ---------------------------------------------------------------
    def _refresh_coeff_table(self):
        age = self.age_var.get()
        self._table_age = age
        D_ref, M = self.params["D_ref"], ref_consumption(age, self.params)
        portion = self.params["portion_g_d"]
        m_portion = portion * DAYS_PER_YEAR / 1000.0              # kg/y
        self.portion_head.configure(text=f"L, {portion:g} g/d (Bq/kg)")
        for n in NUCLIDES:
            e = eff_coeff(n, age, COEFF_PRESET, self.overrides)
            shown = "%.3g" % e
            self.coeff_vars[n].set(shown)
            self.coeff_shown[n] = shown
            l1, l01, lp, src = self.limit_labels[n]
            l1.configure(text=lim_fmt(screening_limit(e, D_ref, M, 1.0)))
            l01.configure(text=lim_fmt(screening_limit(e, D_ref, M, 0.1)))
            lp.configure(text=lim_fmt(limit_per_intake(e, D_ref, m_portion)) if m_portion > 0 else "-")
            if (n, age) in self.overrides:
                src.configure(text="edited", foreground="#C0392B")
            else:
                src.configure(text="ICRP 72/119", foreground="#555")

    def _on_age_change(self, _=None):
        self._sync_overrides_from_table(self._table_age)    # keep edits typed for the previous age
        self._refresh_coeff_table()
        self._refresh_basket()
        self._recalculate_if_shown()

    @staticmethod
    def _num_or_none(s, what="value"):
        s = (s or "").strip()
        if s == "":
            return None
        try:
            return float(s.replace(",", "."))
        except ValueError:
            raise ValueError(f"{what}: '{s}' is not a valid number")

    def _read_inputs(self):
        acts, uncs = {}, {}
        for n in NUCLIDES:
            c = self._num_or_none(self.act_vars[n].get(), n)
            u = self._num_or_none(self.unc_vars[n].get(), f"u({n})")
            if c is None:
                if u is not None:
                    raise ValueError(f"{n}: an uncertainty was entered without an activity")
                continue
            if c < 0 or (u is not None and u < 0):
                raise ValueError(f"{n}: activities and uncertainties cannot be negative")
            acts[n] = c
            uncs[n] = u or 0.0
        k40 = self._num_or_none(self.act_vars["K-40"].get(), "K-40")
        if k40 is not None and k40 < 0:
            raise ValueError("K-40: the activity cannot be negative")
        M = ref_consumption(self.age_var.get(), self.params)
        m = self._num_or_none(self.m_var.get(), "per-capita consumption m")
        if m is not None and not (0 <= m <= M):
            raise ValueError(f"per-capita consumption m must lie between 0 and M = {M:g} kg/y")
        portion = self._num_or_none(self.portion_var.get(), "habitual daily portion")
        if portion is not None and not (0 <= portion * DAYS_PER_YEAR / 1000.0 <= M):
            raise ValueError(f"the habitual portion must lie between 0 and {M * 1000.0 / DAYS_PER_YEAR:.0f} g/d "
                             f"(M = {M:g} kg/y)")
        fc = self._num_or_none(self.fc_var.get(), "custom f")
        if fc is None:
            fc = self.params["f_custom"]
        if not (0 < fc <= 1):
            raise ValueError("custom f must be between 0 and 1")
        return {"name": self.sample_var.get().strip() or "(unnamed)", "age": self.age_var.get(),
                "basis": self.basis_var.get(), "activities": acts, "unc": uncs, "k40": k40,
                "m_percap": m or None, "portion": portion or None, "f_custom": fc}

    def load_example(self):
        for n in NUCLIDES + ["K-40"]:
            self.act_vars[n].set("")
        for n in NUCLIDES:
            self.unc_vars[n].set("")
        for n, (c, u) in EXAMPLE["activities"].items():
            self.act_vars[n].set(f"{c:g}")
            self.unc_vars[n].set(f"{u:g}")
        self.act_vars["K-40"].set(f"{EXAMPLE['K-40']:g}")
        self.sample_var.set(EXAMPLE["name"])
        self.basis_var.set(EXAMPLE["basis"])
        self.m_var.set(f"{EXAMPLE['m_percap']:g}")
        self.portion_var.set(f"{self.params['portion_g_d']:g}")
        self.fc_var.set(f"{self.params['f_custom']:g}")
        if self.age_var.get() != "Adult":
            self.age_var.set("Adult")
            self._on_age_change()
        self.on_calculate()

    def on_clear(self):
        for n in NUCLIDES + ["K-40"]:
            self.act_vars[n].set("")
        for n in NUCLIDES:
            self.unc_vars[n].set("")
        self.sample_var.set("")
        self.m_var.set("")
        self._banner()

    def apply_params(self):
        try:
            new_p, new_t = {}, {}
            for key, v in self.param_vars.items():
                new_p[key] = self._num_or_none(v.get(), key)
            for key, v in self.trad_vars.items():
                new_t[key] = self._num_or_none(v.get(), key)
            if any(x is None for x in list(new_p.values()) + list(new_t.values())):
                raise ValueError("every parameter needs a value")
            if new_p["D_ref"] <= 0 or new_p["M"] <= 0 or new_p["M_infant"] <= 0:
                raise ValueError("D_ref, M and M_inf must be positive")
            if new_p["T"] < 0 or new_p["r"] < 0:
                raise ValueError("T and r cannot be negative")
            if not (0 < new_p["f_custom"] <= 1):
                raise ValueError("the default custom f must be between 0 and 1")
            if not (0 <= new_p["portion_g_d"] * DAYS_PER_YEAR / 1000.0 <= new_p["M"]):
                raise ValueError("the default habitual portion must lie between 0 and "
                                 f"{new_p['M'] * 1000.0 / DAYS_PER_YEAR:.0f} g/d")
            if any(new_t[k] <= 0 for k in ("Ra_ex", "Th_ex", "K_ex", "Ra_in")):
                raise ValueError("the divisors of the comparison indices must be positive")
            self._check_coeff_entries()
        except ValueError as e:
            messagebox.showerror("Invalid value", str(e))
            return
        self.params.update(new_p)
        self.trad.update(new_t)
        self._sync_overrides_from_table()
        self.fc_var.set(f"{self.params['f_custom']:g}")
        self.portion_var.set(f"{self.params['portion_g_d']:g}")
        self._refresh_coeff_table()
        self._refresh_basket()
        messagebox.showinfo("Parameters", "Changes applied to the working database.")
        self._recalculate_if_shown()

    def restore_defaults(self):
        self.params = dict(DEFAULT_PARAMS)
        self.trad = dict(DEFAULT_TRAD)
        self.overrides = {}
        for key, v in self.param_vars.items():
            v.set(repr(self.params[key]))
        for key, v in self.trad_vars.items():
            v.set(repr(self.trad[key]))
        self.fc_var.set(f"{self.params['f_custom']:g}")
        self.portion_var.set(f"{self.params['portion_g_d']:g}")
        self._refresh_coeff_table()
        self._refresh_basket()
        messagebox.showinfo("Parameters", "Defaults restored.")
        self._recalculate_if_shown()

    def save_config(self):
        try:
            self._check_coeff_entries()
        except ValueError as e:
            messagebox.showerror("Invalid value", str(e))
            return
        path = filedialog.asksaveasfilename(defaultextension=".json", initialfile=CONFIG_FILE,
                                            filetypes=[("JSON", "*.json")])
        if not path:
            return
        self._sync_overrides_from_table()
        self._refresh_coeff_table()
        data = {"version": APP_VERSION, "params": self.params, "trad": self.trad,
                "overrides": {f"{k[0]}|{k[1]}": val for k, val in self.overrides.items()}}
        with open(path, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2)
        messagebox.showinfo("Database", f"Saved to\n{path}")

    def _load_config(self, path=None, silent=False):
        if path is None:
            path = filedialog.askopenfilename(filetypes=[("JSON", "*.json")])
            if not path:
                return
        try:
            with open(path, encoding="utf-8") as f:
                data = json.load(f)
            # files saved by v1.1/v1.2 lack the newer keys; the defaults fill them in
            self.params.update({k: float(v) for k, v in data.get("params", {}).items() if k in DEFAULT_PARAMS})
            self.trad.update({k: float(v) for k, v in data.get("trad", {}).items() if k in DEFAULT_TRAD})
            self.overrides = {}
            for k, val in data.get("overrides", {}).items():
                n, age = k.split("|")
                self.overrides[(n, age)] = float(val)
            for key, v in self.param_vars.items():
                v.set(repr(self.params[key]))
            for key, v in self.trad_vars.items():
                v.set(repr(self.trad[key]))
            self.fc_var.set(f"{self.params['f_custom']:g}")
            self.portion_var.set(f"{self.params['portion_g_d']:g}")
            self._refresh_coeff_table()
            self._refresh_basket()
            if not silent:
                messagebox.showinfo("Database", f"Loaded from\n{path}")
                self._recalculate_if_shown()
        except Exception as e:
            if not silent:
                messagebox.showerror("Load error", str(e))

    def _check_coeff_entries(self):
        """Raise ValueError if a coefficient typed in the Parameters tab is not a positive number."""
        bad = []
        for n, v in self.coeff_vars.items():
            try:
                val = float(v.get().strip().replace(",", "."))
                if not (val > 0 and math.isfinite(val)):
                    bad.append(n)
            except ValueError:
                bad.append(n)
        if bad:
            raise ValueError("Parameters tab: the ingestion coefficient of " + ", ".join(bad)
                             + " must be a positive number (Sv/Bq)")

    def _sync_overrides_from_table(self, age=None):
        """Store the coefficients typed in the Parameters tab as overrides for the age shown there."""
        age = age or self._table_age
        for n, v in self.coeff_vars.items():
            txt = v.get().strip()
            if txt == self.coeff_shown.get(n):
                continue                                     # unchanged since it was displayed
            try:
                val = float(txt.replace(",", "."))
            except ValueError:
                continue
            if not (val > 0 and math.isfinite(val)):
                continue
            base = eff_coeff(n, age, COEFF_PRESET, {})
            if abs(val - base) > 1e-4 * abs(base):
                self.overrides[(n, age)] = val
            else:
                self.overrides.pop((n, age), None)           # preset value typed back: no override
            self.coeff_shown[n] = txt

    def on_calculate(self):
        try:
            inp = self._read_inputs()
            self._check_coeff_entries()
        except ValueError as e:
            messagebox.showerror("Invalid input", str(e))
            return
        self._sync_overrides_from_table()
        self._refresh_coeff_table()
        P = params_for_age(inp["age"], self.params)              # M_inf for Infant (Codex)
        sc = scenario_list(P, inp["m_percap"], inp["portion"], inp["f_custom"])
        res = compute(inp["activities"], inp["unc"], inp["age"], P, self.trad,
                      COEFF_PRESET, self.overrides, sc, inp["k40"])
        self._render_report(inp, res)

    def _recalculate_if_shown(self):
        """Keep the results panel in step with the age group and the parameters."""
        if self._has_result:
            self.on_calculate()

    def add_to_basket(self):
        try:
            inp = self._read_inputs()
            self._check_coeff_entries()
        except ValueError as e:
            messagebox.showerror("Invalid input", str(e))
            return
        if not inp["activities"]:
            messagebox.showwarning("Diet basket", "Enter at least one of the eight H_diet radionuclides first.")
            return
        if inp["m_percap"]:
            m, src = inp["m_percap"], "per-capita consumption"
        elif inp["portion"]:
            m, src = inp["portion"] * DAYS_PER_YEAR / 1000.0, "habitual portion"
        else:
            m, src = inp["f_custom"] * ref_consumption(inp["age"], self.params), "custom f"
        self._sync_overrides_from_table()
        self._refresh_coeff_table()
        self.basket.append({"name": inp["name"], "activities": dict(inp["activities"]),
                            "unc": dict(inp["unc"]), "m": m})
        self._refresh_basket()
        messagebox.showinfo("Diet basket", f"'{inp['name']}' added with m = {m:.3g} kg/y ({src}).\n"
                                           "Open the Diet basket tab to review the total or change m.")

    # ---------------------------------------------------------------
    #  RESULTS RENDERING  (coloured, with pretty notation)
    # ---------------------------------------------------------------
    def _render_report(self, inp, res):
        o = self.out
        o.configure(state="normal")
        o.delete("1.0", "end")
        P = params_for_age(inp["age"], self.params)              # M is M_inf for Infant (Codex)
        sub_idx, partial = index_subscript(res["entered"])
        plain = []                                       # plain-text copy for "Save report..."

        def ins(t, *tags):
            o.insert("end", t, tags)
            if "sect" in tags and plain and plain[-1].endswith("\n"):
                plain.append("\n")                       # blank line before each section in the file
            if "sub" in tags:
                plain.append("_" + t)                    # H_diet,Ra in the text file
            elif "sup" in tags:
                plain.append("".join(_SUP.get(c, c) for c in t))
            elif "ghost" in tags:
                plain.append(" " * len(t))
            else:
                plain.append(t)

        @contextmanager
        def block(tag):                                  # apply a line-level tag (indent, tab stops)
            start = o.index("end-1c")
            yield
            o.tag_add(tag, start, "end-1c")

        def hd(*tags):
            ins("H", *tags)
            ins(sub_idx, "sub", *tags)

        def nuc(n, *tags):
            el, mass = n.split("-")
            ins(mass, "sup", *tags)
            ins(el, *tags)

        def nuc_list(names, sep, *tags):
            for k, n in enumerate(names):
                if k:
                    ins(sep, *tags)
                nuc(n, *tags)

        def sub_word(base, sub, *tags):
            ins(base, *tags)
            ins(sub, "sub", *tags)

        ins(inp["name"] + "\n", "title")
        ins(f"age group: {inp['age']}    D_ref = {P['D_ref']:.3g} Sv    M = {P['M']:g} kg/y\n"
            f"mass basis: {inp['basis']}\n", "dim")

        if not res["entered"]:
            ins("\nNo H_diet radionuclide was entered, so only the traditional indices are shown.\n", "warn")
        else:
            # ---- which index is this? ----
            with block("hangidx"):
                ins("\nIndex  ", "key")
                hd("key")
                if partial:
                    ins("   partial index over ", "mono")
                    nuc_list(ident_order(res["entered"]), " + ", "mono")
                    ins(", a lower bound of the complete index\n", "mono")
                else:
                    ins("   complete index (all eight radionuclides entered)\n", "mono")
            if partial:
                with block("hangidx"):
                    ins("       not entered (not measured): ", "dim")
                    nuc_list(ident_order([n for n in NUCLIDES if n not in res["entered"]]), ", ", "dim")
                    ins("\n", "dim")

            # ---- summary card: the concentration screen ----
            s1 = res["scen"][0]
            b = s1["band"]
            ins("Concentration screen  (f = 1)\n", "sect")
            ins("   ", "mono")
            hd("mono")
            ins("  =  ", "mono")
            ins(fmt_value(s1["H"], s1["u"]), "big" + b)
            ins("   ● ", "dot" + b)
            ins(f"Band {b}\n", "b" + b)
            with block("hang3"):
                ins("   " + band_desc(s1["H"], P["D_ref"]) + "\n", "dim")
                ins(f"   dose = {s1['E_mSv']:.3g} mSv/y     ELCR ~ {s1['ELCR']:.1e} (nominal indicator, Eq. 10)\n",
                    "dim")
                if s1["H"] <= 1.0:
                    ins("   Below the reference dose even if this food were the whole diet"
                        + (" (for the nuclides entered).\n" if partial else ".\n"), "okay")
                else:
                    ins("   Flagged at f = 1: re-evaluate with realistic intake (scenarios below). "
                        "A flag is not a finding of non-compliance.\n", "warn")

            # ---- all intake scenarios (tab-aligned table) ----
            ins("Intake scenarios  (Section 2.12)\n", "sect")
            with block("scen"):
                ins("   ", "head")
                ins("● ", "ghost")
                ins("f\t", "head")
                hd("head")
                ins(" ± u\tband\tscenario\n", "head")
            for s in res["scen"]:
                bb = s["band"]
                with block("scen"):
                    ins("   ", "mono")
                    ins("● ", "dot" + bb)
                    ins(f"{s['f']:.3g}\t", "mono")
                    ins(fmt_value(s["H"], s["u"]) + "\t", "b" + bb)
                    ins(bb + "\t", "b" + bb)
                    ins(s["note"] + "\n", "dim")

            # ---- critical daily intakes (Section 2.12) ----
            ins("Critical daily intakes  (Section 2.12)\n", "sect")
            reach = {0.1: "upper limit of Band I", 1.0: "reference dose", 10.0: "upper limit of Band III"}
            for c in res["crit"]:
                ins("   ", "mono")
                hd("mono")
                ins(f" = {c['H']:<5g} ", "mono")
                if math.isfinite(c["g_d"]):
                    ins("at ", "mono")
                    ins(f"{fmt_value(c['g_d'], c['u']) + ' g/d':<20}", "key")
                else:
                    ins(f"{'not reached':<23}", "dim")
                ins(f"  {reach.get(c['H'], '')}\n", "dim")

            # ---- per-radionuclide breakdown (tab-aligned table) ----
            ins("Per-radionuclide breakdown  (f = 1;  ", "sect")
            nuc("K-40", "sect")
            ins(" excluded)\n", "sect")
            with block("tbl"):
                ins("   nuclide\tC ± u (Bq/kg)\t", "head")
                sub_word("e", "ing", "head")
                ins(" (Sv/Bq)\tL (Bq/kg)\tC / L\tshare\n", "head")
            for p in res["per"]:
                with block("tbl"):
                    ins("   ", "mono")
                    nuc(p["nuclide"], "mono")
                    cu = f"{p['C']:.3g}" + (f" ± {p['u']:.2g}" if p["u"] > 0 else "")
                    ins(f"\t{cu}\t{p['e']:.2e}\t{lim_fmt(p['L_f1'])}\t", "mono")
                    ins(f"{p['contrib_f1']:.3g}", "key")
                    share = "<1 %" if 0 < p["share"] < 0.5 else f"{p['share']:.0f} %"
                    ins(f"\t{share}\n", "mono")
            ins("   ", "key")
            hd("key")
            ins(" (f = 1)  =  ", "key")
            ins(f"{fmt_value(res['H1'], res['u1'])}\n", "b" + res["scen"][0]["band"])

        # ---- traditional indices ----
        tr = res["trad"]
        ins("Traditional building-material indices  (comparison only; include ", "sect")
        nuc("K-40", "sect")
        ins(")\n", "sect")
        ins("   ", "mono")
        sub_word("Ra", "eq", "mono")
        ins(f" = {tr['Raeq']:.1f} Bq/kg", "mono")
        if inp["k40"] is not None and tr["Raeq"] > 0:
            ins(f"   ({tr['Kpct']:.0f}% of it from ", "dim")
            nuc("K-40", "dim")
            ins(")", "dim")
        ins("\n   ", "mono")
        sub_word("H", "ex", "mono")
        ins(f" = {tr['Hex']:.3f}      ", "mono")
        sub_word("H", "in", "mono")
        ins(f" = {tr['Hin']:.3f}\n", "mono")
        if tr["Th_source"]:
            ins("   (C", "dim")
            ins("Th", "sub", "dim")
            ins(" taken as the measured ", "dim")
            nuc(tr["Th_source"], "dim")
            ins(" activity)\n", "dim")
        missing = [key for key, absent in (("Ra", "Ra-226" not in inp["activities"]),
                                           ("Th", tr["Th_source"] is None),
                                           ("K", inp["k40"] is None)) if absent]
        if missing:
            with block("hang3"):
                ins("   (not entered, so their terms are omitted: ", "dim")
                for k, key in enumerate(missing):
                    if k:
                        ins("; ", "dim")
                    if key == "Ra":
                        nuc("Ra-226", "dim")
                    elif key == "Th":
                        ins("thorium series, ", "dim")
                        nuc_list(["Ra-228", "Th-232"], " or ", "dim")
                    else:
                        nuc("K-40", "dim")
                ins(")\n", "dim")

        # ---- notes ----
        ins("Notes\n", "sect")

        def note(*pieces):                               # text pieces, or callables that insert notation
            with block("note"):
                ins(" - ", "dim")
                for pc in pieces:
                    if callable(pc):
                        pc()
                    else:
                        ins(pc, "dim")
                ins("\n", "dim")

        if res["entered"]:
            txt = f"f = 1 treats this food as the whole {P['M']:g} kg/y diet."
            if inp["basis"] == BASES[0]:
                txt += (f" For a dry or dehydrated product it means {P['M']:g} kg of that product per year: a "
                        "hypothetical extreme, not the Codex reference diet (food as consumed).")
            note(txt)
            note("A value > 1 is a prompt for an intake-based assessment, not a finding of non-compliance.")
            note("D_ref is a reference dose for an existing exposure situation, not a food-safety limit. The bands "
                 "are provisional categories for prioritisation, not validated risk classes; the boundary at 10 is "
                 "an order-of-magnitude step without independent regulatory basis.")
            note("ELCR, the nominal lifetime risk indicator of Eq. (10), uses the ICRP nominal risk coefficient and "
                 "is an order-of-magnitude indicator only, not an individual probability of cancer.")
        note(lambda: nuc("K-40", "dim"), " is excluded from ", lambda: hd("dim"),
             " by design; its small, fixed dose must be added separately for a complete dose accounting.")
        if res["entered"] and partial:
            note("Nuclides left blank are treated as not measured, so the index is partial: the index and every "
                 "band assignment are lower bounds, and the critical intakes are upper bounds.")
        if any(p["u"] > 0 for p in res["per"]):
            note("± values: combined standard uncertainty propagated from the entered u (uncorrelated nuclides).")
        if res["entered"] and inp["age"] == INFANT:
            note(f"Infant (Codex): coefficients for intake during the first year of life (ICRP age group 3 months) "
                 f"with M_inf = {P['M']:g} kg/y, as in the Codex derivation (Table S10a); applied to a full year of "
                 "intake they give an upper estimate. IAEA-TECDOC-2011 pairs the same consumption with the 1-year "
                 "coefficients (age group 1 yr), so the two conventions bracket an infant screen.")
        elif res["entered"] and inp["age"] != "Adult":
            note(f"Age group {inp['age']}: M is kept at {P['M']:g} kg/y, so the result isolates the effect of the "
                 "age-specific coefficients.")

        o.configure(state="disabled")

        def expand(line):                                # tab-aligned tables -> fixed columns in the file
            cells = line.split("\t")
            if len(cells) == 4:
                widths = [5 + self.SCEN_COLS[0]] + list(self.SCEN_COLS[1:])
            elif len(cells) == 6:
                widths = [3 + self.TABLE_COLS[0]] + list(self.TABLE_COLS[1:])
            else:
                return line.replace("\t", "  ")
            return "".join(c.ljust(w) for c, w in zip(cells, widths)) + cells[-1]

        self.last_report = "\n".join(expand(ln) for ln in "".join(plain).split("\n"))
        self._has_result = True

    def save_report(self):
        rep = self.last_report
        if not rep or not rep.strip():
            messagebox.showwarning("Save report", "Nothing to save yet - press Calculate first.")
            return
        safe = re.sub(r'[\\/:*?"<>|]+', "_", self.sample_var.get().strip()) or "sample"
        path = filedialog.asksaveasfilename(defaultextension=".txt", initialfile=f"Hdiet_{safe}.txt",
                                            filetypes=[("Text", "*.txt")])
        if not path:
            return
        with open(path, "w", encoding="utf-8") as f:
            f.write(f"Dietary Hazard Index report  -  calculator v{APP_VERSION}  -  "
                    f"{datetime.datetime.now():%Y-%m-%d %H:%M}\n\n" + rep)
        messagebox.showinfo("Save report", f"Saved to\n{path}")


HELP_TEXT = """WHAT THIS PROGRAM DOES
----------------------
It computes the Dietary Hazard Index (H_diet), a food-specific radiological screening
index, from the measured activity concentrations of a food sample.  You only enter the
data; the program computes every intake scenario.  Press Calculate (or Enter in any input
field); the results follow later changes of the age group and of the parameters
automatically.  Hover the (i) icons for field-by-field help.

THE INDEX  (Eqs. 6-10 of the manuscript)
---------
   E_i    = C_i * f * M * e_ing,i              (committed effective dose, Sv/y; Eq. 6)
   L_i    = D_ref / (f * M * e_ing,i)          (per-nuclide screening limit, Bq/kg; Eq. 7)
   H_diet = sum_i  C_i / L_i   =  E / D_ref     (dimensionless dose fraction; Eq. 8)
   L_i    = D_ref / (m * e_ing,i)              (limit for a stated intake m, Bq/kg; Eq. 9)
   ELCR   = H_diet * D_ref * T * r             (nominal lifetime risk indicator; Eq. 10)

   C_i     : measured activity concentration of nuclide i (Bq/kg)
   e_ing,i : ingestion dose coefficient, ICRP Publication 72 as compiled in Publication 119 (Sv/Bq)
   D_ref   : reference dose (default 1 mSv/y = 1e-3 Sv)
   M       : annual reference consumption (default 550 kg/y, Codex adult reference;
             M_inf = 200 kg/y for the age group Infant (Codex))
   m       : annual intake of the food (kg/y)
   f       : dietary fraction, f = m / M (share of the diet this food represents)

H_diet <= 1 means the annual committed effective dose is at or below D_ref.

INTAKE SCENARIOS  (Section 2.12)
----------------
Because the effect of f is linear, the same measurements are read under several intake
assumptions, all computed at once:
   f = 1     concentration screen: this food as the whole diet (a theoretical upper
             bound, consumption-independent)
   f = 0.1   the fraction used in the derivation of the Codex guideline levels
   f = m/M   population average, from the per-capita consumption m (kg/y); national
             averages include non-consumers
   habitual  a hypothetical regular consumer eating a fixed daily portion
             (default 20 g/d = 7.3 kg/y, f = 0.0133)
   custom f  any other share you set

Critical daily intakes: the report also gives the intakes at which the index reaches 0.1,
1 and 10, m_d* = H x D_ref / (0.365 x sum_i C_i e_ing,i) in g/d, with their propagated
uncertainty (Table 7 and Table S12a).  For a partial index they are upper bounds.

MASS BASIS
----------
Activities and consumption must be on the same mass basis.  For dry or dehydrated
products (e.g. flours as marketed), f = 1 means M kilograms of that dry product per year:
a hypothetical extreme that should not be equated with the Codex reference diet, which
refers to food as consumed.

PARTIAL INDICES  (Section 2.10)
---------------
The sum runs over the nuclides that were measured.  Leave a field blank for a nuclide that
was not measured: the result is then a partial index, identified by the nuclides it
includes (for example H_diet,Ra for 226-Ra + 228-Ra), and a lower bound of the complete
index.  Enter 0 only for a nuclide actually measured as zero.

UNCERTAINTY
-----------
Enter the combined standard uncertainty u of each activity (optional).  It is propagated
as u_H = sqrt( sum_i (u_i / L_i)^2 ), treating the nuclides as uncorrelated, and scales
with f like the index itself.

INTERPRETATION BANDS  (Section 2.11; colours in the results)
--------------------
   I    H_diet <= 0.1   below the screening level (0.1 mSv/y for
                        D_ref = 1 mSv/y; WHO drinking-water criterion)       (green)
   II   0.1 - 1         below the reference dose but above the screening level;
                        record and monitor                                   (amber)
   III  1 - 10          exceeds the reference dose under the assumed intake;
                        re-evaluate with realistic intake data               (orange)
   IV   > 10            priority for detailed assessment                     (red)
The 0.1 and 1 boundaries are anchored in the screening level and in D_ref; the boundary
at 10 is an order-of-magnitude step without independent regulatory basis.  The dose ranges
shown in the results scale with the D_ref in use.  The bands are provisional categories
for prioritising further assessment, not validated risk classes, and for a partial index
every band assignment is a lower bound.

REFERENCE DOSE AND LIFETIME RISK
--------------------------------
D_ref = 1 mSv/y is the dose criterion behind the Codex guideline levels, the IAEA
reference level for commodities and the ICRP public dose limit for planned exposures.  It
should not be read as a food-safety limit: natural radionuclides in food are an existing
exposure situation.  The nominal lifetime risk indicator ELCR = H_diet x D_ref x T x r
(Eq. 10) uses the ICRP nominal risk coefficient, a detriment-adjusted, population-averaged
quantity, so it is reported only as an order-of-magnitude indicator (Table S14).  It should
not be read against the 1e-6 to 1e-4 range of excess lifetime risk that the US EPA uses to
set remediation goals at contaminated sites, which belongs to a different framework.

DIET BASKET  (additivity across foods, Section 2.10)
-----------
Each food k of a diet or monitoring basket gets its own fraction f_k = m_k / M.  The sum of
H_diet,k(f_k) is the total committed effective dose from the basket as a fraction of D_ref,
and the condition sum f_k <= 1 is a built-in plausibility check on the consumption data.
Use "Add to basket" on the Calculator tab; the food enters with its per-capita consumption
m (or, if blank, the habitual portion or the custom f), which can be edited in the basket.

WHY 40-K IS EXCLUDED
--------------------
Body potassium is held constant by homeostasis, so the 40-K dose does not vary with
intake.  Including it in an intake-based index would be meaningless.  40-K is therefore
excluded from H_diet and used only in the traditional comparison indices; its small, fixed
dose must be added separately where a complete dose accounting is required.

PARAMETERS (DATABASE) TAB
-------------------------
All coefficients and parameters are editable and can be saved to / loaded from a JSON
file (files saved by earlier versions still load).  Age-specific ingestion coefficients
(Infant (Codex), 1 yr, 5 yr, 10 yr, 15 yr, Adult) are preset for all eight radionuclides
from ICRP Publication 72, as compiled in ICRP Publication 119 (Supplementary Table S10a).
For the selected age group the table also shows the screening limits at f = 1 and f = 0.1
(Eq. 7) and the limits for the default habitual portion (Eq. 9), so Table 6 and Table S10a
can be regenerated for any D_ref, M or coefficient set, including the revised ICRP-158
coefficients as they are published.  An edited coefficient applies to the age group shown
only and is marked "edited" in the Source column; typing back the preset value removes the
edit.

The reference consumption M is the adult value (550 kg/y) for every age group except
Infant (Codex), which uses M_inf (200 kg/y): the Codex infant construction, i.e. the
coefficients for intake during the first year of life (ICRP age group 3 months) with the
infant consumption of the Codex derivation.  For 1 yr to 15 yr, keeping the adult M
isolates the effect of the coefficient.  IAEA-TECDOC-2011 pairs 200 kg/y with the 1-year
coefficients instead: to reproduce it, select 1 yr (the intake-based results do not depend
on M) and, for the f-based results and limits, set M = 200 kg/y.  Neither convention
replaces a complete age-specific dietary assessment.

TRADITIONAL INDICES (COMPARISON ONLY)
-------------------------------------
Ra_eq, H_ex and H_in are computed only to show how they differ from H_diet.  Their
thorium-series term uses the measured 228-Ra when entered (C_Th = A(228-Ra), the usual
practice in food studies) and 232-Th otherwise; the report states which one was used.

Sources: ICRP Publication 72 (1996) and 119 (2012) (dose coefficients); ICRP Publication
103 (2007) (nominal risk coefficient); ICRP Publication 158 (2024) for the revised
coefficients now being published; FAO/WHO Codex Alimentarius (1995) (reference
consumption, dietary fraction and infant construction); IAEA-TECDOC-2011 (2022) (infant
convention); Faria da Silva et al., Food Chemistry 520 (2026) 149707
(example data).  This tool is a screening aid, not a substitute for a full dietary dose
assessment.
"""


def main():
    root = tk.Tk()
    HdietApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
