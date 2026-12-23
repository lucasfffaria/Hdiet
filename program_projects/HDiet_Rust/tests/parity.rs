use hdiet::{data::*, output::*, *};
use serde_json::Value;
fn close(x: f64, y: &Value) {
    let y = y.as_f64().unwrap();
    assert!((x - y).abs() <= 1e-12 * y.abs().max(1e-300), "{x} vs {y}");
}
fn same(x: &Scenario, y: &Value) {
    for (k, v) in [("H", x.h), ("u", x.u), ("E_mSv", x.dose), ("ELCR", x.elcr)] {
        close(v, &y[k]);
    }
    assert_eq!(band(x.h), y["band"]);
}
#[test]
fn python_14() {
    let cases: Value = serde_json::from_str(include_str!("reference.json")).unwrap();
    assert_eq!(cases.as_array().unwrap().len(), 120);
    for case in cases.as_array().unwrap() {
        let a = case["age"].as_u64().unwrap() as usize;
        let c = Config::load(&case["config"].to_string()).unwrap();
        let mut foods = vec![];
        for item in case["foods"].as_array().unwrap() {
            let f: Food = serde_json::from_value(item["input"].clone()).unwrap();
            let actual = compute(&f, &c, a).unwrap();
            let y = &item["result"];
            let t = &actual.comp;
            for (k, v) in [
                ("Raeq", t.raeq),
                ("Hex", t.hex),
                ("Hin", t.hin),
                ("Kpct", t.kpct),
            ] {
                close(v, &y["trad"][k]);
            }
            assert_eq!(t.source.map(|i| NUC[i]), y["trad"]["Th_source"].as_str());
            assert_eq!(actual.scenarios.len(), y["scen"].as_array().unwrap().len());
            for (i, x) in actual.scenarios.iter().enumerate() {
                same(x, &y["scen"][i]);
                close(x.f, &y["scen"][i]["f"]);
            }
            assert_eq!(actual.terms.len(), y["per"].as_array().unwrap().len());
            for (i, x) in actual.terms.iter().enumerate() {
                let t = &y["per"][i];
                assert_eq!(NUC[x.i], t["nuclide"]);
                for (k, v) in [
                    ("L_f1", x.limit),
                    ("share", x.share),
                    ("contrib_f1", x.q),
                    ("e", x.e),
                ] {
                    close(v, &t[k]);
                }
            }
            for (i, g) in actual.critical.iter().enumerate() {
                let t = &y["crit"][i];
                if let Some((x, u)) = g {
                    close(*x, &t["g_d"]);
                    close(*u, &t["u"]);
                } else {
                    assert!(t["g_d"].is_null());
                }
            }
            assert!(report(&f, &c, a, &actual).contains("TRADITIONAL"));
            foods.push((f.clone(), f.m));
        }
        let b = basket(&foods, &c, a).unwrap();
        same(&b.total, &case["total"]);
        close(b.total.f, &case["total"]["sum_f"]);
        assert_eq!(b.partial, case["total"]["partial"]);
        for (i, row) in b.rows.iter().enumerate() {
            close(row.h, &case["rows"][i]["H"]);
            close(row.u, &case["rows"][i]["u"]);
        }
    }
}
#[test]
fn boundaries_and_validation() {
    assert_eq!(
        [0., 0.1, 0.10001, 1., 1.01, 10., 10.001].map(band),
        ["I", "I", "II", "II", "III", "III", "IV"]
    );
    assert_eq!(number(" 0,002 ", "x").unwrap(), 0.002);
    for s in ["NaN", "-1", "inf", "abc"] {
        assert!(number(s, "x").is_err());
    }
    let c = Config::default();
    let mut f = Food {
        custom: 0.1,
        k: Some(125.),
        ..Food::default()
    };
    assert!(compute(&f, &c, 5).unwrap().terms.is_empty());
    f.unc[0] = 1.;
    assert!(compute(&f, &c, 5).is_err());
    f.act[0] = Some(0.);
    assert_eq!(compute(&f, &c, 5).unwrap().terms.len(), 1);
    f.m = 201.;
    assert!(compute(&f, &c, 0).is_err());
    assert!(
        basket(&[(f.clone(), 150.), (f, 150.)], &c, 0)
            .unwrap()
            .total
            .f
            > 1.
    );
}
#[test]
fn config_round_trip() {
    let c = Config::load(r#"{"params":{"M":500},"overrides":{"Ra-226|1 yr":0.000008}}"#).unwrap();
    assert_eq!(c.mass(0), 200.);
    assert_eq!(c.coeff(3, 1), 8e-6);
    assert_eq!(
        Config::load(&serde_json::to_string(&c).unwrap()).unwrap(),
        c
    );
    assert!(Config::load(r#"{"params":{"M":0}}"#).is_err());
}

#[test]
fn export_and_intake() {
    let c = Config::default();
    let mut f = Food {
        name: "Brazil nut, \"flour\"".into(),
        custom: 0.1,
        portion: 20.,
        ..Food::default()
    };
    f.act[3] = Some(33.);
    f.act[2] = Some(23.5);
    f.unc[3] = 1.;
    f.unc[2] = 0.8;
    assert_eq!(f.intake(550.), 7.3);
    f.m = 0.05;
    assert_eq!(f.intake(550.), 0.05);
    let r = compute(&f, &c, 5).unwrap();
    let text = report(&f, &c, 5, &r);
    assert!(text.contains("14.00 ± 0.34") && text.contains("Partial index"));
    let items = vec![(f, 0.05)];
    let b = basket(&items, &c, 5).unwrap();
    let out = csv(&items, &b, &c, 5);
    assert!(out.contains("\"Brazil nut, \"\"flour\"\"\",Ra-226 + Ra-228,yes,"));
    assert!(out.contains("TOTAL,,yes,,,,"));
}
