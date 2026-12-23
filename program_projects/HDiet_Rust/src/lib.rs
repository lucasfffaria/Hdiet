//! Numerical model and data exchange for HDiet v1.4. All doses in Sv unless labelled.
pub mod data;
pub mod output;
use data::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

pub type Check<T> = Result<T, String>;
pub fn require(ok: bool, why: &str) -> Check<()> {
    if ok {
        Ok(())
    } else {
        Err(why.into())
    }
}
pub fn number(s: &str, name: &str) -> Check<f64> {
    s.trim()
        .replace(',', ".")
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite() && *v >= 0.)
        .ok_or_else(|| format!("{name} requires a finite, nonnegative number."))
}
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(default)]
pub struct Config {
    pub version: String,
    pub params: BTreeMap<String, f64>,
    pub trad: BTreeMap<String, f64>,
    pub overrides: BTreeMap<String, f64>,
}
impl Default for Config {
    fn default() -> Self {
        let values = [
            1e-3, 550., 200., 70., 0.057, 0.1, 20., 370., 259., 4810., 185., 1.43, 0.077,
        ];
        let map = |r: std::ops::Range<usize>| r.map(|i| (KEYS[i].to_owned(), values[i])).collect();
        Self {
            version: "1.4".into(),
            params: map(0..7),
            trad: map(7..13),
            overrides: BTreeMap::new(),
        }
    }
}
pub fn key(i: usize, a: usize) -> String {
    format!("{}|{}", NUC[i], AGE[a])
}
impl Config {
    pub fn load(s: &str) -> Check<Self> {
        let raw: serde_json::Value =
            serde_json::from_str(s.trim_start_matches('\u{feff}')).map_err(|e| e.to_string())?;
        require(
            raw.is_object()
                && ["params", "trad", "overrides"]
                    .iter()
                    .any(|k| raw.get(k).is_some()),
            "Expected an HDiet configuration.",
        )?;
        let mut c = Self::default();
        for (k, map) in [
            ("params", &mut c.params),
            ("trad", &mut c.trad),
            ("overrides", &mut c.overrides),
        ] {
            if let Some(obj) = raw.get(k) {
                for (name, v) in obj.as_object().ok_or(format!("Invalid {k}"))? {
                    if k == "overrides" {
                        require(
                            (0..8).any(|i| (0..6).any(|a| key(i, a) == *name)),
                            "Unknown coefficient or age in JSON.",
                        )?;
                    } else if !map.contains_key(name) {
                        continue;
                    }
                    let x = match v.as_f64() {
                        Some(val) => val,
                        None => number(v.as_str().unwrap_or(""), name)?,
                    };
                    map.insert(name.clone(), x);
                }
            }
        }
        c.validate()?;
        Ok(c)
    }
    pub fn validate(&self) -> Check<()> {
        for k in KEYS {
            let x = self.get(k);
            require(x.is_finite() && x >= 0., &format!("Invalid {k}"))?;
            if !matches!(k, "T" | "r" | "portion_g_d" | "raeq_K" | "raeq_Th") {
                require(x > 0., &format!("{k} must be positive."))?;
            }
        }
        require(self.get("f_custom") <= 1., "Custom f must be at most 1.")?;
        require(
            annual(self.get("portion_g_d")) <= self.get("M"),
            "Default annual portion exceeds M.",
        )?;
        require(
            self.overrides.values().all(|v| v.is_finite() && *v > 0.),
            "Ingestion coefficients must be positive.",
        )?;
        Ok(())
    }
    pub fn get(&self, name: &str) -> f64 {
        self.params
            .get(name)
            .copied()
            .unwrap_or_else(|| self.trad[name])
    }
    pub fn mass(&self, a: usize) -> f64 {
        self.get(if a == 0 { "M_infant" } else { "M" })
    }
    pub fn coeff(&self, i: usize, a: usize) -> f64 {
        *self.overrides.get(&key(i, a)).unwrap_or(&BASE[i][a])
    }
    pub fn limit(&self, i: usize, a: usize, f: f64) -> f64 {
        self.get("D_ref") / (f * self.mass(a) * self.coeff(i, a))
    }
    pub fn daily_limit(&self, i: usize, a: usize) -> Option<f64> {
        let m = annual(self.get("portion_g_d"));
        (m > 0.).then(|| self.get("D_ref") / (m * self.coeff(i, a)))
    }
}
pub fn annual(g: f64) -> f64 {
    g * 365. / 1000.
}
pub fn band(h: f64) -> &'static str {
    if h <= 0.1 {
        "I"
    } else if h <= 1. {
        "II"
    } else if h <= 10. {
        "III"
    } else {
        "IV"
    }
}

#[derive(Default, Clone, Debug, Serialize, Deserialize)]
pub struct Food {
    pub name: String,
    pub basis: usize,
    pub act: [Option<f64>; 8],
    pub unc: [f64; 8],
    pub k: Option<f64>,
    pub m: f64,
    pub portion: f64,
    pub custom: f64,
}
impl Food {
    pub fn measured(&self) -> usize {
        self.act.iter().flatten().count()
    }
    pub fn index(&self) -> &'static str {
        if self.measured() == 2 && self.act[2].is_some() && self.act[3].is_some() {
            "H_diet,Ra"
        } else {
            "H_diet"
        }
    }
    pub fn names(&self, entered: bool) -> String {
        [0, 1, 3, 2, 4, 5, 6, 7]
            .into_iter()
            .filter(|&i| self.act[i].is_some() == entered)
            .map(|i| NUC[i])
            .collect::<Vec<_>>()
            .join(" + ")
    }
    pub fn intake(&self, mass: f64) -> f64 {
        if self.m > 0. {
            self.m
        } else if self.portion > 0. {
            annual(self.portion)
        } else {
            self.custom * mass
        }
    }
    pub fn validate(&self, mass: f64) -> Check<()> {
        require(
            self.m >= 0. && self.m <= mass,
            &format!("Per-capita intake must be between 0 and {mass} kg/y."),
        )?;
        require(
            self.portion >= 0. && annual(self.portion) <= mass,
            &format!(
                "Daily portion must be between 0 and {:.3} g/d.",
                mass * 1000. / 365.
            ),
        )?;
        require(
            self.custom > 0. && self.custom <= 1.,
            "Custom f must be above 0 and at most 1.",
        )?;
        require(
            self.k.unwrap_or_default() >= 0. && self.k.unwrap_or_default().is_finite(),
            "Invalid K-40.",
        )?;
        for (i, x) in self.act.iter().enumerate() {
            require(
                x.is_some() || self.unc[i] == 0.,
                &format!("{} requires an activity.", NUC[i]),
            )?;
            require(
                x.unwrap_or(0.).is_finite()
                    && x.unwrap_or(0.) >= 0.
                    && self.unc[i].is_finite()
                    && self.unc[i] >= 0.,
                "Invalid activity or uncertainty.",
            )?;
        }
        Ok(())
    }
}
#[derive(Debug)]
pub struct Term {
    pub i: usize,
    pub c: f64,
    pub u: f64,
    pub e: f64,
    pub limit: f64,
    pub q: f64,
    pub share: f64,
}
#[derive(Debug)]
pub struct Scenario {
    pub note: String,
    pub f: f64,
    pub h: f64,
    pub u: f64,
    pub dose: f64,
    pub elcr: f64,
}
impl Scenario {
    fn new(note: String, f: f64, h: f64, u: f64, c: &Config) -> Self {
        let sv = h * c.get("D_ref");
        Self {
            note,
            f,
            h,
            u,
            dose: sv * 1000.,
            elcr: sv * c.get("T") * c.get("r"),
        }
    }
    fn valid(&self) -> bool {
        [self.f, self.h, self.u, self.dose, self.elcr]
            .iter()
            .all(|v| v.is_finite())
    }
}
#[derive(Debug)]
pub struct Comparison {
    pub raeq: f64,
    pub hex: f64,
    pub hin: f64,
    pub kpct: f64,
    pub source: Option<usize>,
}
fn comparison(food: &Food, t: &BTreeMap<String, f64>) -> Comparison {
    let ra = food.act[3].unwrap_or_default();
    let k = food.k.unwrap_or_default();
    // Preserve the v1.4 zero-Ra-228 fallback when Th-232 was also entered.
    let source = match (food.act[2], food.act[4]) {
        (Some(x), y) if x > 0. || y.is_none() => Some(2),
        (_, Some(_)) => Some(4),
        _ => None,
    };
    let th = source.and_then(|i| food.act[i]).unwrap_or_default();
    let raeq = ra + t["raeq_Th"] * th + t["raeq_K"] * k;
    let hazard = |d: f64| ra / d + th / t["Th_ex"] + k / t["K_ex"];
    Comparison {
        raeq,
        hex: hazard(t["Ra_ex"]),
        hin: hazard(t["Ra_in"]),
        kpct: if raeq > 0. {
            t["raeq_K"] * k / raeq * 100.
        } else {
            0.
        },
        source,
    }
}
#[derive(Debug)]
pub struct ResultSet {
    pub terms: Vec<Term>,
    pub scenarios: Vec<Scenario>,
    pub critical: [Option<(f64, f64)>; 3],
    pub comp: Comparison,
}
pub const TARGETS: [f64; 3] = [0.1, 1., 10.];
fn screen(food: &Food, c: &Config, a: usize) -> Check<(Vec<Term>, f64, f64)> {
    let (mut h, mut var) = (0., 0.);
    let mut terms = vec![];
    for (i, &v) in food.act.iter().enumerate() {
        if let Some(x) = v {
            let limit = c.limit(i, a, 1.);
            let u = food.unc[i];
            let q = x / limit;
            require(
                limit > 0. && limit.is_finite(),
                "Screening limit outside numeric range.",
            )?;
            h += q;
            var += (u / limit).powi(2);
            terms.push(Term {
                i,
                c: x,
                u,
                e: c.coeff(i, a),
                limit,
                q,
                share: 0.,
            });
        }
    }
    require(
        h.is_finite() && var.is_finite(),
        "Index or uncertainty outside numeric range.",
    )?;
    if h > 0. {
        for t in &mut terms {
            t.share = t.q / h * 100.;
        }
    }
    Ok((terms, h, var.sqrt()))
}
pub fn compute(food: &Food, c: &Config, a: usize) -> Check<ResultSet> {
    c.validate()?;
    let mass = c.mass(a);
    food.validate(mass)?;
    let (terms, h, u) = screen(food, c, a)?;
    let mut scenarios = vec![];
    let mut add = |note: String, f: f64| scenarios.push(Scenario::new(note, f, f * h, f * u, c));
    add("Concentration screen".into(), 1.);
    add("Codex assumption".into(), 0.1);
    if food.m > 0. {
        add(
            format!("Population average ({} kg/y)", food.m),
            food.m / mass,
        );
    }
    if food.portion > 0. {
        let m = annual(food.portion);
        add(format!("Habitual ({} g/d)", food.portion), m / mass);
    }
    if (food.custom - 1.).abs() > 1e-12 && (food.custom - 0.1).abs() > 1e-12 {
        add("Custom fraction".into(), food.custom);
    }
    let critical = TARGETS.map(|t| {
        (h > 0.).then(|| {
            let g = t * mass / h * 1000. / 365.;
            (g, g * u / h)
        })
    });
    let comp = comparison(food, &c.trad);
    require(
        scenarios.iter().all(Scenario::valid)
            && critical
                .iter()
                .flatten()
                .all(|(g, u)| g.is_finite() && u.is_finite())
            && [comp.raeq, comp.hex, comp.hin, comp.kpct]
                .iter()
                .all(|v| v.is_finite()),
        "Result outside numeric range.",
    )?;
    Ok(ResultSet {
        terms,
        scenarios,
        critical,
        comp,
    })
}
pub struct Row {
    pub h1: f64,
    pub u1: f64,
    pub f: f64,
    pub h: f64,
    pub u: f64,
}
pub struct Basket {
    pub rows: Vec<Row>,
    pub total: Scenario,
    pub partial: bool,
}
pub fn basket(items: &[(Food, f64)], c: &Config, a: usize) -> Check<Basket> {
    c.validate()?;
    let mut rows = vec![];
    let (mut sum, mut h, mut var) = (0., 0., 0.);
    for (food, m) in items {
        require(
            food.measured() > 0 && m.is_finite() && *m > 0.,
            "Each food needs at least one measurement and a positive intake.",
        )?;
        let (_, h1, u1) = screen(food, c, a)?;
        let f = m / c.mass(a);
        sum += f;
        h += f * h1;
        var += (f * u1).powi(2);
        rows.push(Row {
            h1,
            u1,
            f,
            h: f * h1,
            u: f * u1,
        });
    }
    let total = Scenario::new("Basket".into(), sum, h, var.sqrt(), c);
    require(total.valid(), "Basket outside numeric range.")?;
    Ok(Basket {
        rows,
        total,
        partial: items.iter().any(|(food, _)| food.measured() < 8),
    })
}
