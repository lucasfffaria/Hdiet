pub const NUC: [&str; 8] = [
    "Po-210", "Pb-210", "Ra-228", "Ra-226", "Th-232", "U-238", "Sr-90", "Cs-137",
];
pub const AGE: [&str; 6] = ["Infant (Codex)", "1 yr", "5 yr", "10 yr", "15 yr", "Adult"];
pub const ORIGIN: [&str; 8] = [
    "U-238 series",
    "U-238 series",
    "Th-232 series",
    "U-238 series",
    "Th-232 series",
    "U-238 series",
    "Anthropogenic",
    "Anthropogenic",
];
pub const BASIS: [&str; 2] = ["dry product, as marketed", "food as consumed"];
pub const KEYS: [&str; 13] = [
    "D_ref",
    "M",
    "M_infant",
    "T",
    "r",
    "f_custom",
    "portion_g_d",
    "Ra_ex",
    "Th_ex",
    "K_ex",
    "Ra_in",
    "raeq_Th",
    "raeq_K",
];
pub const BASE: [[f64; 6]; 8] = [
    [2.6e-05, 8.8e-06, 4.4e-06, 2.6e-06, 1.6e-06, 1.2e-06],
    [8.4e-06, 3.6e-06, 2.2e-06, 1.9e-06, 1.9e-06, 6.9e-07],
    [3e-05, 5.7e-06, 3.4e-06, 3.9e-06, 5.3e-06, 6.9e-07],
    [4.7e-06, 9.6e-07, 6.2e-07, 8e-07, 1.5e-06, 2.8e-07],
    [4.6e-06, 4.5e-07, 3.5e-07, 2.9e-07, 2.5e-07, 2.3e-07],
    [3.4e-07, 1.2e-07, 8e-08, 6.8e-08, 6.7e-08, 4.5e-08],
    [2.3e-07, 7.3e-08, 4.7e-08, 6e-08, 8e-08, 2.8e-08],
    [2.1e-08, 1.2e-08, 9.6e-09, 1e-08, 1.3e-08, 1.3e-08],
];
pub fn hint(id: &str) -> &'static str {
    match id {
"sample"=>"A name or label for this food sample. Used in the report header and in the diet basket.",
"age"=>"Age group whose ICRP-72/119 ingestion dose coefficients are used. Age-specific values are preset for all eight radionuclides (Supplementary Table S10a); children usually have higher coefficients, so the screening limits are tighter - except for 137-Cs, which is nearly age-independent.\n\n1 yr to 15 yr: the reference consumption M stays at the adult value unless you change it in the Parameters tab, so the results isolate the effect of the coefficient (Section 2.12).\n\nInfant (Codex): the Codex infant construction - coefficients for intake during the first year of life (ICRP age group 3 months) with the infant reference consumption M_inf (default 200 kg/y). IAEA-TECDOC-2011 pairs the same 200 kg/y with the 1-year coefficients: select 1 yr (and set M = 200 kg/y for the f-based results). Intake-based results do not depend on M.\n\nNeither approach replaces a complete age-specific dietary assessment.",
"basis"=>"Mass basis of the activity concentrations and of the consumption m; both must refer to the same basis (Section 2.10). For a dry or dehydrated product (e.g. a flour as marketed), f = 1 means M kilograms of that dry product per year: a hypothetical extreme that should not be equated with the Codex reference diet, which refers to food as consumed. The choice only changes the notes of the report.",
"scenarios"=>"The same measurements are read under several intake assumptions (Section 2.12). H_diet scales linearly with the dietary fraction f = m/M, so every scenario is computed at once:\n\n  f = 1     concentration screen (the food as the whole diet; a theoretical upper bound)\n  f = 0.1   Codex assumption (fraction used in the Codex derivation)\n  f = m/M   population average, from the per-capita consumption m\n  habitual consumer, from a daily portion (default 20 g/d = 7.3 kg/y)\n  custom f, any other value you set\n\nThe report also gives the critical daily intakes at which the index reaches 0.1, 1 and 10 (Table 7, Table S12a).",
"m_percap"=>"Per-capita consumption m of this food (kg/y, same mass basis as the activities), e.g. a national average from household budget surveys. It gives the population-average scenario f = m/M. National averages include non-consumers, so they are not the intake of a regular consumer. Leave blank to skip this scenario.",
"portion"=>"Daily portion eaten by a hypothetical habitual consumer (g/d). It is converted to m = portion x 365 / 1000 kg/y and to f = m/M (20 g/d = 7.3 kg/y, f = 0.0133 at M = 550 kg/y). The default comes from the Parameters tab. Leave blank to skip this scenario.",
"f"=>"Custom dietary fraction f = m/M (0 < f <= 1): the share of the whole diet that this food represents. It is shown as an extra scenario whenever it differs from 1 and 0.1.",
"activities"=>"Measured activity concentration C of each radionuclide (Bq/kg) and, optionally, its combined standard uncertainty u (same units), e.g. from gamma spectrometry.\n\nLeave C blank for a nuclide that was NOT measured: the index is then a partial index, named by the nuclides it includes (e.g. H_diet,Ra for 226-Ra + 228-Ra) and a lower bound of the complete index. Enter 0 only for a nuclide measured as zero.\n\nUncertainties are propagated as u_H = sqrt(sum (u_i / L_i)^2), nuclides uncorrelated.",
"k40"=>"40-K is EXCLUDED from H_diet on purpose: body potassium is held constant by homeostasis, so the 40-K dose does not change with how much you eat. This value feeds ONLY the traditional comparison indices (Ra_eq, H_ex, H_in). The small, fixed 40-K dose must be added separately where a complete dose accounting is required.",
"D_ref"=>"Reference dose (Sv/y) against which the committed effective dose is compared: H_diet = E / D_ref. Default 1 mSv/y = 1e-3 Sv, the individual dose criterion behind the Codex guideline levels, the IAEA reference level for commodities and the ICRP public dose limit for planned exposures. It is a reference dose, not a food-safety limit: natural radionuclides in food are an existing exposure situation. The dose ranges of the bands scale with D_ref: with D_ref = 1e-4 Sv, for example, H_diet = 1 corresponds to the 0.1 mSv/y screening level of Band I.",
"M"=>"Annual reference food consumption for an adult (kg/y). Default 550 kg/y (Codex Alimentarius adult reference). Every scenario uses f = m/M. M applies to every age group except Infant (Codex), which uses M_inf.",
"M_infant"=>"Annual reference food consumption for infants, M_inf (kg/y), used only with the age group Infant (Codex). Default 200 kg/y, the infant consumption of the Codex derivation (Codex infant construction, Table S10a).",
"T"=>"Exposure duration (y) used in the nominal lifetime risk indicator ELCR = H_diet x D_ref x T x r (Eq. 10). Default 70 years.",
"r"=>"Nominal risk coefficient (1/Sv) used in the ELCR. Default 0.057 per Sv (ICRP 103, whole population). The ICRP coefficient is detriment-adjusted and population-averaged, so the ELCR is an order-of-magnitude indicator, not an individual probability of cancer.",
"f_custom"=>"The custom dietary fraction f loaded by default on the Calculator tab.",
"portion_g_d"=>"The daily portion (g/d) of the habitual-consumer scenario loaded by default on the Calculator tab. The manuscript uses 20 g/d (7.3 kg/y).",
"coeff"=>"ICRP-72/119 ingestion dose coefficient e_ing (Sv/Bq) for the selected age group (this selector and the one on the Calculator tab are linked): the committed effective dose delivered per becquerel ingested. Editing a value overrides it for that age group only, e.g. to enter the revised ICRP-158 coefficients as they are published; the Source column then shows 'edited'. Typing back the preset value removes the override.\n\nThe limit columns give L_i = D_ref / (f M e_ing,i) (Eq. 7) at f = 1 and f = 0.1 for the applied D_ref and M (M_inf for Infant (Codex)), and L_i = D_ref / (m e_ing,i) (Eq. 9) for the default habitual portion: Table 6 (adults) and Table S10a (other ages and infants) regenerated for the current settings.",
"trad"=>"Reference values used by the traditional building-material indices (H_ex, H_in, Ra_eq), shown for comparison only. The thorium-series term uses the measured 228-Ra when it is positive or 232-Th is absent (the usual practice in food studies, C_Th = A(228-Ra)) and 232-Th otherwise. Change the reference values only to match a particular standard.",
"basket"=>"H_diet is additive across foods (Section 2.10): with f_k = m_k / M for each food k, the sum of H_diet,k(f_k) is the total committed effective dose from the basket as a fraction of D_ref, and the condition sum f_k <= 1 is a built-in plausibility check on the consumption data.\n\nFoods are added from the Calculator tab with the per-capita consumption m (or, if it is blank, the habitual portion or the custom f). Edit m in the row. All foods are recomputed with the age group, parameters and coefficients currently in use.",
_=>""}
}
