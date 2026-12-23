//! Common report, CSV and UI formatters. Model values are never rounded before calculation.
use super::*;
use std::fmt::Write;
pub fn sig(x: f64, n: usize) -> String {
    if x == 0. {
        return "0".into();
    }
    if !x.is_finite() {
        return "out of range".into();
    }
    let scientific = format!("{:.*e}", n - 1, x);
    let exp = scientific
        .split_once('e')
        .unwrap()
        .1
        .parse::<i32>()
        .unwrap();
    if exp < -4 || exp >= n as i32 {
        return scientific;
    }
    let s = format!("{:.*}", (n as i32 - 1 - exp) as usize, x);
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        s
    }
}
pub fn value(x: f64, u: f64) -> String {
    if u > 0. {
        if x.abs() < 0.01 || u < 1e-6 || u >= 100. || x >= 1e7 {
            return format!("{} ± {}", sig(x, 5), sig(u, 2));
        }
        let rounded = format!("{u:.1e}").parse::<f64>().unwrap();
        let decimals = (1 - rounded.log10().floor() as i32).clamp(0, 7) as usize;
        format!("{x:.decimals$} ± {rounded:.decimals$}")
    } else {
        sig(x, 5)
    }
}
pub fn interpretation(h: f64, c: &Config) -> String {
    let d = c.get("D_ref") * 1000.;
    let (lo, mid, hi) = (sig(d * 0.1, 5), sig(d, 5), sig(10. * d, 5));
    match band(h){
 "I"=>format!("At or below the screening level (≤ {lo} mSv/y)."),
 "II"=>format!("Above screening and at or below the reference dose ({lo} to {mid} mSv/y). Record and monitor."),
 "III"=>format!("Above the reference dose ({mid} to {hi} mSv/y). Reassess using realistic intake data."),
 _=>format!("Priority for detailed assessment (> {hi} mSv/y).")
 }
}
pub fn notes(f: &Food, c: &Config, a: usize) -> Vec<String> {
    let mut v = vec![];
    if f.measured() > 0 {
        v.push(format!(
            "At f = 1 this food accounts for the full {} kg/y diet. {}",
            c.mass(a),
            if f.basis == 0 {
                "For dry products this is a hypothetical extreme. Codex refers to food as consumed."
            } else {
                "Use the same mass basis for intake and concentration."
            }
        ));
        if f.measured() < 8 {
            v.push("Partial index. The index and band are lower bounds. Critical intakes are upper bounds.".into());
        }
        if f.unc.iter().any(|&x| x > 0.) {
            v.push("Combined standard uncertainties assume uncorrelated radionuclides.".into());
        }
        if a == 0 {
            v.push("Infant (Codex) uses 3-month coefficients for the first year, an upper estimate. For the IAEA-TECDOC-2011 convention use 1 yr with M = 200 kg/y.".into());
        } else if a != 5 {
            v.push(format!("{} uses the adult reference mass to isolate the effect of age-specific coefficients.",AGE[a]));
        }
        v.push("D_ref is a reference dose. Exceeding it prompts further assessment and does not establish non-compliance. Bands are provisional. The boundary at 10 has no independent regulatory basis.".into());
        v.push("ELCR is a nominal lifetime indicator for order-of-magnitude comparisons. It does not estimate an individual's cancer probability.".into());
    }
    v.push(
        "K-40 is excluded from H_diet. Account for its dose separately in a full assessment."
            .into(),
    );
    v
}
pub fn comparison_lines(f: &Food, t: &Comparison) -> String {
    let mut s = format!(
        "Ra_eq = {} Bq/kg    H_ex = {}    H_in = {}",
        sig(t.raeq, 6),
        sig(t.hex, 5),
        sig(t.hin, 5)
    );
    if f.k.is_some() && t.raeq > 0. {
        write!(s, "    K-40 share = {}%", sig(t.kpct, 4)).unwrap();
    }
    let mut absent = vec![];
    if f.act[3].is_none() {
        absent.push("Ra-226");
    }
    if let Some(i) = t.source {
        write!(s, "\nThorium-series term from {}.", NUC[i]).unwrap();
    } else {
        absent.push("Ra-228 or Th-232");
    }
    if f.k.is_none() {
        absent.push("K-40");
    }
    if !absent.is_empty() {
        write!(s, "\nOmitted terms include {}.", absent.join(", ")).unwrap();
    }
    s
}
pub fn report(f: &Food, c: &Config, a: usize, r: &ResultSet) -> String {
    let mut s=format!("HDiet 1.4  |  Dietary Hazard Index\n{}\n{}   |   {}   |   M = {} kg/y   |   D_ref = {} Sv/y\nT = {} y    r = {} /Sv\n",f.name,AGE[a],BASIS[f.basis],c.mass(a),c.get("D_ref"),c.get("T"),c.get("r"));
    if f.measured() > 0 {
        writeln!(s, "\n{}   {}", f.index(), f.names(true)).unwrap();
        if f.measured() < 8 {
            writeln!(s, "Unmeasured    {}", f.names(false)).unwrap();
        }
        writeln!(
            s,
            "\nINTAKE SCENARIOS\n{:<13}{:<26}{:<8}{:<15}{:<15}Scenario",
            "f", "Index ± u", "Band", "Dose (mSv/y)", "ELCR"
        )
        .unwrap();
        for x in &r.scenarios {
            writeln!(
                s,
                "{:<13}{:<26}{:<8}{:<15}{:<15}{}",
                sig(x.f, 6),
                value(x.h, x.u),
                band(x.h),
                sig(x.dose, 6),
                sig(x.elcr, 4),
                x.note
            )
            .unwrap();
        }
        writeln!(
            s,
            "Screen at f = 1    {}\n\nCRITICAL DAILY INTAKES (g/d)",
            interpretation(r.scenarios[0].h, c)
        )
        .unwrap();
        for (target, g) in TARGETS.iter().zip(r.critical) {
            writeln!(
                s,
                "H = {target:<6}   {}",
                g.map(|(x, u)| value(x, u)).unwrap_or("Not reached".into())
            )
            .unwrap();
        }
        writeln!(
            s,
            "\nRADIONUCLIDES AT f = 1\n{:<11}{:<25}{:<16}{:<15}{:<14}Share (%)",
            "Nuclide", "C ± u (Bq/kg)", "e_ing (Sv/Bq)", "L (Bq/kg)", "C / L"
        )
        .unwrap();
        for t in &r.terms {
            writeln!(
                s,
                "{:<11}{:<25}{:<16}{:<15}{:<14}{}",
                NUC[t.i],
                value(t.c, t.u),
                t.e.to_string(),
                sig(t.limit, 6),
                sig(t.q, 6),
                sig(t.share, 4)
            )
            .unwrap();
        }
    } else {
        s.push_str("\nNo H_diet radionuclides entered. Comparison only.\n");
    }
    writeln!(
        s,
        "\nTRADITIONAL INDICES FOR COMPARISON\n{}\n\nNOTES",
        comparison_lines(f, &r.comp)
    )
    .unwrap();
    for note in notes(f, c, a) {
        writeln!(s, "- {note}").unwrap();
    }
    s
}
fn cell(s: &str) -> String {
    let mut t = s.to_string();
    if s.trim_start().starts_with(['=', '+', '-', '@']) {
        t.insert(0, '\'');
    }
    format!("\"{}\"", t.replace('"', "\"\""))
}
pub fn csv(items: &[(Food, f64)], b: &Basket, c: &Config, a: usize) -> String {
    let mut out=format!("H_diet calculator v1.4,age group: {},D_ref = {} Sv,M = {} kg/y\r\nfood,nuclides included,partial,H_diet(f=1),u(f=1),m (kg/y),f = m/M,H_diet(f),u(f)\r\n",AGE[a],c.get("D_ref"),c.mass(a));
    let yes = |v| if v { "yes" } else { "no" };
    for ((f, m), r) in items.iter().zip(&b.rows) {
        write!(
            out,
            "{},{},{},{},{},{},{},{},{}\r\n",
            cell(&f.name),
            f.names(true),
            yes(f.measured() < 8),
            r.h1,
            r.u1,
            m,
            r.f,
            r.h,
            r.u
        )
        .unwrap();
    }
    let t = &b.total;
    write!(
        out,
        "TOTAL,,{},,,,{},{},{}\r\nband,{},dose (mSv/y),{},ELCR (Eq. 10),{},sum f <= 1,{}\r\n",
        yes(b.partial),
        t.f,
        t.h,
        t.u,
        band(t.h),
        t.dose,
        t.elcr,
        yes(t.f <= 1.)
    )
    .unwrap();
    out
}
