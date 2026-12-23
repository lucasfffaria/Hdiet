#![cfg_attr(target_os = "windows", windows_subsystem = "windows")]
use eframe::egui::*;
use hdiet::{data::*, output::*, *};
use rfd::FileDialog;
use std::{fs, path::PathBuf};
const GREEN: Color32 = Color32::from_rgb(19, 92, 67);
const INK: Color32 = Color32::from_rgb(22, 54, 43);
const SOFT: Color32 = Color32::from_rgb(232, 243, 235);
const RED: Color32 = Color32::from_rgb(167, 43, 36);
const CONFIG: &str = "hdiet_params.json";
fn tint(h: f64) -> Color32 {
    match band(h) {
        "I" => GREEN,
        "II" => Color32::from_rgb(141, 94, 1),
        "III" => Color32::from_rgb(181, 72, 3),
        _ => RED,
    }
}
fn heading(ui: &mut Ui, text: &str, id: &str) {
    ui.add_space(6.);
    let label = ui.label(RichText::new(text).size(16.).strong().color(GREEN));
    if !id.is_empty() {
        label.on_hover_text(hint(id));
    }
}
fn head(ui: &mut Ui, names: &[&str]) {
    for t in names {
        ui.label(RichText::new(*t).color(GREEN).strong());
    }
    ui.end_row();
}
fn edit(ui: &mut Ui, t: &mut String, w: f32) -> Response {
    ui.add(
        TextEdit::singleline(t)
            .desired_width(w)
            .min_size(vec2(w, 23.))
            .margin(Margin::symmetric(6, 4)),
    )
}
fn primary(ui: &mut Ui, s: &str) -> bool {
    ui.add(Button::new(RichText::new(s).strong().color(Color32::WHITE)).fill(GREEN))
        .clicked()
}
fn optional(s: &str, n: &str) -> Check<Option<f64>> {
    if s.trim().is_empty() {
        Ok(None)
    } else {
        number(s, n).map(Some)
    }
}
fn save(name: &str, ext: &str, body: &str) -> Check<String> {
    let Some(mut path) = FileDialog::new()
        .add_filter(ext, &[ext])
        .set_file_name(name)
        .save_file()
    else {
        return Ok("Save cancelled.".into());
    };
    if path.extension().is_none() {
        path.set_extension(ext);
    }
    fs::write(&path, body).map_err(|e| e.to_string())?;
    Ok(format!("Saved {}", path.display()))
}
fn read(p: PathBuf) -> Check<Config> {
    Config::load(&fs::read_to_string(&p).map_err(|e| e.to_string())?)
}
#[derive(Default, Clone, PartialEq)]
struct Form {
    name: String,
    basis: usize,
    m: String,
    portion: String,
    custom: String,
    activity: [String; 8],
    unc: [String; 8],
    k: String,
}
impl Form {
    fn reset_defaults(&mut self, c: &Config) {
        self.custom = c.get("f_custom").to_string();
        self.portion = c.get("portion_g_d").to_string();
    }
    fn example(c: &Config) -> Self {
        let mut t = Self {
            name: "Brazil nut flour".into(),
            m: "0.05".into(),
            k: "180".into(),
            ..Self::default()
        };
        t.reset_defaults(c);
        t.activity[2] = "23.5".into();
        t.unc[2] = "0.8".into();
        t.activity[3] = "33".into();
        t.unc[3] = "1".into();
        t
    }
    fn parse(&self, c: &Config, a: usize) -> Check<Food> {
        let mut f = Food {
            name: if self.name.trim().is_empty() {
                "(unnamed)".into()
            } else {
                self.name.trim().into()
            },
            basis: self.basis,
            m: optional(&self.m, "Per-capita intake")?.unwrap_or_default(),
            portion: optional(&self.portion, "Portion")?.unwrap_or_default(),
            custom: optional(&self.custom, "Custom f")?.unwrap_or(c.get("f_custom")),
            k: optional(&self.k, "K-40")?,
            ..Food::default()
        };
        for (i, n) in NUC.iter().enumerate() {
            f.act[i] = optional(&self.activity[i], n)?;
            let u = optional(&self.unc[i], &format!("u({n})"))?;
            require(
                f.act[i].is_some() || u.is_none(),
                &format!("Enter an activity for {n} before adding its uncertainty."),
            )?;
            f.unc[i] = u.unwrap_or_default();
        }
        f.validate(c.mass(a))?;
        Ok(f)
    }
    fn inputs(&mut self, ui: &mut Ui) {
        heading(ui, "Sample", "sample");
        ui.label("Sample name").on_hover_text(hint("sample"));
        edit(ui, &mut self.name, 294.);
        ui.label("Mass basis").on_hover_text(hint("basis"));
        ComboBox::from_id_salt("basis")
            .width(306.)
            .show_index(ui, &mut self.basis, 2, |i| BASIS[i]);
        heading(ui, "Intake scenarios", "scenarios");
        Grid::new("intake").spacing([12., 4.]).show(ui, |ui| {
            for (s, id, v) in [
                ("Per capita  (kg/y)", "m_percap", &mut self.m),
                ("Habitual portion  (g/d)", "portion", &mut self.portion),
                ("Custom fraction  f", "f", &mut self.custom),
            ] {
                ui.label(s).on_hover_text(hint(id));
                edit(ui, v, 124.);
                ui.end_row();
            }
        });
        heading(ui, "Activities  (Bq/kg)", "activities");
        Grid::new("act")
            .striped(true)
            .spacing([12., 3.])
            .show(ui, |ui| {
                head(ui, &["Nuclide", "C", "± u"]);
                for (i, n) in NUC.iter().enumerate() {
                    ui.label(*n).on_hover_text(ORIGIN[i]);
                    edit(ui, &mut self.activity[i], 92.);
                    edit(ui, &mut self.unc[i], 92.);
                    ui.end_row();
                }
                ui.label("K-40").on_hover_text(hint("k40"));
                edit(ui, &mut self.k, 92.);
                ui.small("Comparison");
                ui.end_row();
            });
        ui.small("Leave unmeasured activities blank. Enter 0 only for a measured zero. Uncertainties are optional.");
    }
}
struct Draft {
    values: [String; 13],
    coeff: [[String; 8]; 6],
}
impl Draft {
    fn new(c: &Config) -> Self {
        Self {
            values: KEYS.map(|k| c.get(k).to_string()),
            coeff: std::array::from_fn(|a| std::array::from_fn(|i| format!("{:e}", c.coeff(i, a)))),
        }
    }
    fn parse(&self) -> Check<Config> {
        let mut c = Config::default();
        for (i, k) in KEYS.iter().enumerate() {
            let v = number(&self.values[i], k)?;
            if i < 7 {
                c.params.insert(k.to_string(), v);
            } else {
                c.trad.insert(k.to_string(), v);
            }
        }
        for a in 0..6 {
            for i in 0..8 {
                let v = number(&self.coeff[a][i], &key(i, a))?;
                require(v > 0., &format!("{} must be positive.", key(i, a)))?;
                if v != BASE[i][a] {
                    c.overrides.insert(key(i, a), v);
                }
            }
        }
        c.validate()?;
        Ok(c)
    }
}
struct App {
    tab: usize,
    age: usize,
    form: Form,
    cfg: Config,
    draft: Draft,
    dirty: bool,
    show: bool,
    items: Vec<(Food, f64)>,
    masses: Vec<String>,
    confirm: bool,
    msg: Check<String>,
}
impl App {
    fn new() -> Self {
        let path = PathBuf::from(CONFIG);
        let (cfg, msg) = if path.exists() {
            match read(path) {
                Ok(c) => (c, Ok("Loaded hdiet_params.json".into())),
                Err(e) => (
                    Config::default(),
                    Err(format!("Using defaults. Configuration error — {e}")),
                ),
            }
        } else {
            (Config::default(), Ok(String::new()))
        };
        let mut form = Form::default();
        form.reset_defaults(&cfg);
        Self {
            tab: 0,
            age: 5,
            form,
            draft: Draft::new(&cfg),
            cfg,
            dirty: false,
            show: false,
            items: vec![],
            masses: vec![],
            confirm: false,
            msg,
        }
    }
    fn set(&mut self, c: Config) {
        self.form.reset_defaults(&c);
        self.draft = Draft::new(&c);
        self.cfg = c;
        self.dirty = false;
    }
    fn add(&mut self) -> Check<String> {
        let f = self.form.parse(&self.cfg, self.age)?;
        require(f.measured() > 0, "Enter at least one H_diet radionuclide.")?;
        compute(&f, &self.cfg, self.age)?;
        let m = f.intake(self.cfg.mass(self.age));
        let status = format!("Added {} at {} kg/y.", f.name, sig(m, 6));
        self.items.push((f, m));
        self.masses.push(m.to_string());
        Ok(status)
    }
    fn inputs(&mut self, ui: &mut Ui) {
        let old = self.form.clone();
        self.form.inputs(ui);
        if old != self.form {
            self.msg = Ok(String::new());
        }
        ui.add_space(7.);
        ui.horizontal(|ui| {
            if primary(ui, "Calculate") || ui.input(|i| i.key_pressed(Key::Enter)) {
                self.show = true;
                self.msg = Ok(String::new());
            }
            if ui.button("Add to basket").clicked() {
                self.msg = self.add();
                self.show = true;
            }
        });
        ui.horizontal(|ui| {
            if ui.button("Load example").clicked() {
                self.form = Form::example(&self.cfg);
                self.age = 5;
                self.show = true;
                self.msg = Ok("Example loaded with the current parameters.".into());
            }
            if ui.button("Clear").clicked() {
                self.form = Form {
                    basis: self.form.basis,
                    portion: self.form.portion.clone(),
                    custom: self.form.custom.clone(),
                    ..Form::default()
                };
                self.show = false;
                self.msg = Ok(String::new());
            }
        });
    }
    fn results(&mut self, ui: &mut Ui) {
        if !self.show {
            ui.add_space(24.);
            ui.heading("Calculate the dietary hazard index");
            ui.add_space(8.);
            ui.label("Enter an activity concentration for each measured radionuclide. Use the same mass basis for the sample and its intake.");
            ui.label("Select Calculate or press Enter. Results then update as you edit.");
            ui.add_space(12.);
            Frame::new().inner_margin(18).fill(SOFT).corner_radius(9).show(ui,|ui|{
 ui.strong("Try the Brazil nut flour example");
 ui.label("Compare a whole-diet screen with per-capita intake and a habitual portion. The example uses the adult age group.");
 ui.add_space(5.);
 if primary(ui,"Load example"){self.form=Form::example(&self.cfg);self.age=5;self.show=true;self.msg=Ok("Example loaded with the current parameters.".into());}
 });
            ui.add_space(16.);
            ui.strong("Interpretation bands");
            for (h, t) in [
                (0.1, "H ≤ 0.1"),
                (1., "0.1 < H ≤ 1"),
                (10., "1 < H ≤ 10"),
                (11., "H > 10"),
            ] {
                ui.horizontal(|ui| {
                    ui.colored_label(tint(h), format!("Band {:<4}", band(h)));
                    ui.label(t);
                });
            }
            ui.label(
                "Use the bands to prioritise further assessment. A partial index is a lower bound.",
            );
            return;
        }
        let c = &self.cfg;
        let a = self.age;
        let (f, r) = match self
            .form
            .parse(c, a)
            .and_then(|f| compute(&f, c, a).map(|r| (f, r)))
        {
            Ok(v) => v,
            Err(e) => {
                ui.colored_label(RED, e);
                return;
            }
        };
        ui.horizontal_wrapped(|ui| {
            ui.heading(&f.name);
            if ui.button("Save report…").clicked() {
                let safe: String = f
                    .name
                    .chars()
                    .take(85)
                    .map(|x| {
                        if x.is_alphanumeric() || " -_".contains(x) {
                            x
                        } else {
                            '_'
                        }
                    })
                    .collect();
                self.msg = save(&format!("Hdiet_{safe}.txt"), "txt", &report(&f, c, a, &r));
            }
        });
        ui.label(format!(
            "{}   /   {}   /   D_ref = {} Sv/y   /   M = {} kg/y",
            AGE[a],
            BASIS[f.basis],
            c.get("D_ref"),
            c.mass(a)
        ));
        if f.measured() > 0 {
            let s = &r.scenarios[0];
            ui.add_space(5.);
            Frame::new()
                .fill(SOFT)
                .inner_margin(13)
                .corner_radius(8)
                .show(ui, |ui| {
                    ui.set_min_width((ui.available_width() - 1.).max(0.));
                    ui.strong("Concentration screen   /   f = 1");
                    ui.label(
                        RichText::new(format!(
                            "{} = {}     Band {}",
                            f.index(),
                            value(s.h, s.u),
                            band(s.h)
                        ))
                        .size(23.)
                        .strong()
                        .color(tint(s.h)),
                    );
                    ui.label(format!(
                        "Dose  {} mSv/y      ELCR  {}",
                        sig(s.dose, 6),
                        sig(s.elcr, 4)
                    ));
                    ui.label(interpretation(s.h, c));
                });
            if f.measured() < 8 {
                ui.colored_label(
                    INK,
                    format!("Partial index   /   {}   /   Lower bound", f.names(true)),
                );
                ui.small(format!("Unmeasured    {}", f.names(false)));
            } else {
                ui.label("Complete index with all eight radionuclides.");
            }
            heading(ui, "Intake scenarios", "scenarios");
            Grid::new("scenarios")
                .striped(true)
                .spacing([14., 6.])
                .show(ui, |ui| {
                    head(ui, &["Scenario", "f", "Index ± u", "Band", "mSv/y", "ELCR"]);
                    for x in &r.scenarios {
                        ui.label(&x.note);
                        ui.label(sig(x.f, 4));
                        ui.colored_label(tint(x.h), value(x.h, x.u));
                        ui.colored_label(tint(x.h), band(x.h));
                        ui.label(sig(x.dose, 4));
                        ui.label(sig(x.elcr, 3));
                        ui.end_row();
                    }
                });
            heading(ui, "Critical daily intakes  (g/d)", "scenarios");
            Grid::new("critical").spacing([28., 4.]).show(ui, |ui| {
                head(ui, &["H = 0.1", "H = 1", "H = 10"]);
                for g in r.critical {
                    ui.label(g.map(|(x, u)| value(x, u)).unwrap_or("Not reached".into()));
                }
                ui.end_row();
            });
            heading(ui, "Radionuclide contributions at f = 1", "activities");
            Grid::new("terms")
                .striped(true)
                .spacing([16., 6.])
                .show(ui, |ui| {
                    head(
                        ui,
                        &[
                            "Nuclide",
                            "C ± u (Bq/kg)",
                            "e_ing (Sv/Bq)",
                            "L (Bq/kg)",
                            "C / L",
                            "Share",
                        ],
                    );
                    for t in &r.terms {
                        ui.label(NUC[t.i]);
                        ui.label(value(t.c, t.u));
                        ui.label(format!("{:.3e}", t.e));
                        ui.label(sig(t.limit, 5));
                        ui.label(sig(t.q, 5));
                        ui.label(format!("{}%", sig(t.share, 3)));
                        ui.end_row();
                    }
                });
        } else {
            ui.colored_label(
                RED,
                "No H_diet radionuclides entered. Only comparison indices are shown.",
            );
        }
        heading(ui, "Traditional indices for comparison", "trad");
        ui.label(comparison_lines(&f, &r.comp));
        ui.add_space(6.);
        ui.separator();
        for n in notes(&f, c, a) {
            ui.label(n);
        }
    }
    fn basket_ui(&mut self, ui: &mut Ui) {
        heading(ui, "Diet basket", "basket");
        if self.items.is_empty() {
            ui.label("Use Add to basket on the Calculator tab to include a food.");
            return;
        }
        ui.label("Edit annual intake directly in the table. Totals update with the selected age group and applied parameters.");
        let mut remove = None;
        let mass = self.cfg.mass(self.age);
        let mut problem = None;
        for (i, s) in self.masses.iter().enumerate() {
            if s == &self.items[i].1.to_string() {
                continue;
            }
            match number(s, "Annual intake") {
                Ok(v) if v > 0. && v <= mass => self.items[i].1 = v,
                _ => {
                    problem = Some(format!(
                        "Row {} needs an intake above 0 and at most {mass} kg/y.",
                        i + 1
                    ))
                }
            }
        }
        let b = match basket(&self.items, &self.cfg, self.age) {
            Ok(b) => b,
            Err(e) => {
                ui.colored_label(RED, e);
                if ui.button("Clear basket").clicked() {
                    self.items.clear();
                    self.masses.clear();
                }
                return;
            }
        };
        Grid::new("foods")
            .striped(true)
            .spacing([16., 8.])
            .show(ui, |ui| {
                head(
                    ui,
                    &[
                        "Food",
                        "Index",
                        "Screen ± u",
                        "m (kg/y)",
                        "f",
                        "Index at f ± u",
                        "",
                    ],
                );
                for (i, ((food, _), row)) in self.items.iter().zip(&b.rows).enumerate() {
                    ui.label(&food.name).on_hover_text(BASIS[food.basis]);
                    ui.label(if food.measured() < 8 {
                        format!("{} (partial)", food.index())
                    } else {
                        "H_diet (full)".into()
                    })
                    .on_hover_text(food.names(true));
                    ui.label(value(row.h1, row.u1));
                    if edit(ui, &mut self.masses[i], 85.).changed() {
                        problem = Some("Updating intake…".into());
                        ui.ctx().request_repaint();
                    }
                    ui.label(sig(row.f, 5));
                    ui.label(value(row.h, row.u));
                    if ui.button("Remove").clicked() {
                        remove = Some(i);
                    }
                    ui.end_row();
                }
            });
        if let Some(i) = remove {
            self.items.remove(i);
            self.masses.remove(i);
            self.confirm = false;
            return;
        }
        ui.add_space(12.);
        if let Some(e) = problem {
            ui.colored_label(RED, e);
        } else {
            let t = &b.total;
            ui.label(
                RichText::new(format!(
                    "H_diet = {}     Band {}",
                    value(t.h, t.u),
                    band(t.h)
                ))
                .size(22.)
                .strong()
                .color(tint(t.h)),
            );
            ui.label(format!(
                "Dose  {} mSv/y     ELCR  {}      Sum f = {}   (M = {} kg/y)",
                sig(t.dose, 6),
                sig(t.elcr, 4),
                sig(t.f, 6),
                mass
            ));
            if t.f > 1. {
                ui.colored_label(RED,"Sum f exceeds 1. Check the consumption data against the annual reference mass.");
            } else {
                ui.colored_label(GREEN, "The sum of the dietary fractions is at most 1.");
            }
            ui.label(interpretation(t.h, &self.cfg));
            if b.partial {
                ui.strong("Partial indices included. The total is a lower bound.");
            }
            if primary(ui, "Export CSV…") {
                self.msg = save(
                    "Hdiet_basket.csv",
                    "csv",
                    &csv(&self.items, &b, &self.cfg, self.age),
                );
            }
        }
        if self.confirm {
            ui.horizontal(|ui| {
                ui.label("Remove all foods?");
                if ui.button("Remove all").clicked() {
                    self.items.clear();
                    self.masses.clear();
                    self.confirm = false;
                }
                if ui.button("Cancel").clicked() {
                    self.confirm = false;
                }
            });
        } else if ui.button("Clear basket").clicked() {
            self.confirm = true;
        }
    }
    fn parameters(&mut self, ui: &mut Ui) {
        let a = self.age;
        ui.horizontal_wrapped(|ui| {
            if primary(ui, "Apply changes") {
                self.msg = self.draft.parse().map(|c| {
                    self.set(c);
                    "Parameters applied.".into()
                });
            }
            if ui.button("Save JSON…").clicked() {
                self.msg = self.draft.parse().and_then(|c| {
                    let text = serde_json::to_string_pretty(&c).map_err(|e| e.to_string())?;
                    save(CONFIG, "json", &text)
                });
            }
            if ui.button("Load JSON…").clicked() {
                if let Some(p) = FileDialog::new().add_filter("HDiet", &["json"]).pick_file() {
                    self.msg = read(p).map(|c| {
                        self.set(c);
                        "Configuration loaded and applied.".into()
                    });
                }
            }
            if ui.button("Restore defaults").clicked() {
                self.set(Config::default());
                self.msg = Ok("Default values restored.".into());
            }
        });
        ui.label("Apply changes to update the calculator and basket. Save JSON exports the values shown here.");
        heading(ui, "Reference parameters and comparison indices", "trad");
        let labels = [
            "D_ref  (Sv/y)",
            "M  (kg/y)",
            "M_infant  (kg/y)",
            "T  (years)",
            "r  (1/Sv)",
            "Default f",
            "Portion  (g/d)",
            "Ra_ex",
            "Th_ex",
            "K_ex",
            "Ra_in",
            "Ra_eq factor for Th",
            "Ra_eq factor for K",
        ];
        Grid::new("params").spacing([20., 4.]).show(ui, |ui| {
            for i in 0..7 {
                for j in [i, i + 7] {
                    if j < 13 {
                        ui.label(labels[j]).on_hover_text(hint(if j < 7 {
                            KEYS[j]
                        } else {
                            "trad"
                        }));
                        self.dirty |= edit(ui, &mut self.draft.values[j], 140.).changed();
                    }
                }
                ui.end_row();
            }
        });
        heading(
            ui,
            &format!("Ingestion coefficients   /   {}", AGE[a]),
            "coeff",
        );
        ui.label("Limits in Bq/kg are a preview for the selected age and current entries. The daily column uses the default portion.");
        let preview = self.draft.parse();
        if let Err(e) = &preview {
            ui.colored_label(RED, e);
        }
        Grid::new("coeff")
            .striped(true)
            .spacing([22., 6.])
            .show(ui, |ui| {
                head(
                    ui,
                    &[
                        "Nuclide",
                        "Origin",
                        "e_ing (Sv/Bq)",
                        "L at f = 1",
                        "L at f = 0.1",
                        "L daily",
                        "Source",
                    ],
                );
                for (i, n) in NUC.iter().enumerate() {
                    ui.label(*n);
                    ui.label(ORIGIN[i]);
                    self.dirty |= edit(ui, &mut self.draft.coeff[a][i], 125.).changed();
                    if let Ok(c) = &preview {
                        for f in [1., 0.1] {
                            ui.label(sig(c.limit(i, a, f), 5));
                        }
                        ui.label(c.daily_limit(i, a).map(|x| sig(x, 5)).unwrap_or("—".into()));
                        if c.overrides.contains_key(&key(i, a)) {
                            if ui.button("Edited · reset").clicked() {
                                self.draft.coeff[a][i] = format!("{:e}", BASE[i][a]);
                                self.dirty = true;
                            }
                        } else {
                            ui.label("ICRP 72/119");
                        }
                    } else {
                        for _ in 0..4 {
                            ui.label("—");
                        }
                    }
                    ui.end_row();
                }
            });
    }
    fn screen(&mut self, ctx: &Context) {
        let old_age = self.age;
        TopBottomPanel::top("header")
            .frame(
                Frame::new()
                    .fill(INK)
                    .inner_margin(Margin::symmetric(18, 12)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new("HDiet")
                            .size(25.)
                            .strong()
                            .color(Color32::WHITE),
                    );
                    ui.label(
                        RichText::new("Dietary Hazard Index   /   1.4")
                            .color(SOFT)
                            .size(15.),
                    );
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        ComboBox::from_id_salt("age").width(139.).show_index(
                            ui,
                            &mut self.age,
                            AGE.len(),
                            |i| AGE[i],
                        );
                        ui.colored_label(SOFT, "Age group")
                            .on_hover_text(hint("age"));
                    });
                });
            });
        if self.age != old_age {
            self.msg = Ok(String::new());
        }
        TopBottomPanel::top("tabs")
            .frame(
                Frame::new()
                    .fill(SOFT)
                    .inner_margin(Margin::symmetric(14, 6)),
            )
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for (i, t) in [
                        "Calculator".to_string(),
                        format!("Diet basket  ({})", self.items.len()),
                        "Parameters".into(),
                        "Help".into(),
                    ]
                    .into_iter()
                    .enumerate()
                    {
                        if ui
                            .selectable_value(&mut self.tab, i, RichText::new(t).strong())
                            .clicked()
                        {
                            self.msg = Ok(String::new());
                            self.confirm = false;
                        }
                    }
                    if self.dirty {
                        ui.colored_label(RED, "Unapplied parameters");
                    }
                });
            });
        TopBottomPanel::bottom("feedback").frame(Frame::new().fill(SOFT).inner_margin(8)).show(ctx,|ui|{
 match &self.msg{Err(e)=>{ui.colored_label(RED,e);},Ok(s)if !s.is_empty()=>{ui.colored_label(GREEN,s);},_=>{ui.colored_label(INK,"Screening aid   /   Hover over a field label for help. Use Ctrl + or Ctrl - to zoom.");}}
 });
        if self.tab == 0 {
            SidePanel::left("entry")
                .resizable(false)
                .exact_width(355.)
                .frame(
                    Frame::new()
                        .inner_margin(15)
                        .fill(Color32::from_rgb(247, 249, 246)),
                )
                .show(ctx, |ui| {
                    ScrollArea::vertical()
                        .id_salt("input")
                        .show(ui, |ui| self.inputs(ui));
                });
        }
        CentralPanel::default()
            .frame(Frame::new().inner_margin(18).fill(Color32::WHITE))
            .show(ctx, |ui| {
                ScrollArea::both()
                    .id_salt(("body", self.tab))
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        let width = ui.available_width().max(690.);
                        ui.set_max_width(width);
                        match self.tab {
                            0 => self.results(ui),
                            1 => self.basket_ui(ui),
                            2 => self.parameters(ui),
                            _ => {
                                for block in include_str!("guide.txt").split("\n\n") {
                                    let lines: Vec<_> = block.lines().collect();
                                    if lines.len() > 1 && lines[1].starts_with("---") {
                                        heading(ui, lines[0], "");
                                        ui.label(lines[2..].join("\n"));
                                    } else {
                                        ui.label(block);
                                    }
                                    ui.add_space(7.);
                                }
                            }
                        }
                    });
            });
    }
}
fn theme(ctx: &Context) {
    let mut v = Visuals::light();
    v.override_text_color = Some(INK);
    v.selection.bg_fill = Color32::from_rgb(186, 222, 202);
    v.selection.stroke = Stroke::new(1., GREEN);
    v.widgets.inactive.bg_fill = Color32::from_rgb(235, 240, 235);
    v.widgets.hovered.bg_fill = Color32::from_rgb(211, 232, 216);
    ctx.set_visuals(v);
    ctx.style_mut(|s| {
        s.spacing.item_spacing = vec2(10., 6.);
        s.spacing.button_padding = vec2(11., 6.);
        s.text_styles
            .insert(TextStyle::Body, FontId::proportional(14.));
        s.text_styles
            .insert(TextStyle::Button, FontId::proportional(14.));
    });
}
impl eframe::App for App {
    fn update(&mut self, ctx: &Context, _: &mut eframe::Frame) {
        self.screen(ctx);
    }
}
fn main() -> eframe::Result<()> {
    let opts = eframe::NativeOptions {
        viewport: ViewportBuilder::default()
            .with_inner_size([1200., 850.])
            .with_min_inner_size([800., 540.]),
        ..Default::default()
    };
    eframe::run_native(
        "HDiet 1.4  |  Dietary Hazard Index",
        opts,
        Box::new(|cc| {
            theme(&cc.egui_ctx);
            Ok(Box::new(App::new()))
        }),
    )
}

#[cfg(test)]
mod ui_tests {
    use super::*;
    fn draw(app: &mut App, ctx: &Context, events: Vec<Event>) -> Vec<(String, Rect)> {
        let out = ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1200., 850.))),
                events,
                ..Default::default()
            },
            |ctx| app.screen(ctx),
        );
        out.shapes
            .into_iter()
            .filter_map(|s| {
                if let Shape::Text(t) = s.shape {
                    Some((t.galley.text().to_string(), t.visual_bounding_rect()))
                } else {
                    None
                }
            })
            .collect()
    }
    fn click(app: &mut App, ctx: &Context, label: &str) {
        for _ in 0..3 {
            draw(app, ctx, vec![]);
        }
        let labels = draw(app, ctx, vec![]);
        let pos = labels
            .iter()
            .find(|(s, _)| s == label)
            .unwrap_or_else(|| panic!("Missing {label} in {labels:?}"))
            .1
            .center();
        let event = |pressed| Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Modifiers::NONE,
        };
        draw(app, ctx, vec![Event::PointerMoved(pos), event(true)]);
        draw(app, ctx, vec![event(false)]);
    }
    #[test]
    fn desktop_flow() {
        let mut app = App::new();
        app.set(Config::default());
        let ctx = Context::default();
        theme(&ctx);
        click(&mut app, &ctx, "Load example");
        assert!(app.show);
        for _ in 0..3 {
            draw(&mut app, &ctx, vec![]);
        }
        let labels = draw(&mut app, &ctx, vec![]);
        assert!(labels.iter().any(|(s, r)| s == "0.8" && r.min.x > 164.));
        assert!(labels.iter().any(|(s, _)| s.contains("Band IV")));
        click(&mut app, &ctx, "Add to basket");
        assert_eq!(app.items.len(), 1);
        click(&mut app, &ctx, "Diet basket  (1)");
        assert_eq!(app.tab, 1);
        click(&mut app, &ctx, "Remove");
        assert!(app.items.is_empty());
        click(&mut app, &ctx, "Parameters");
        assert_eq!(app.tab, 2);
        app.draft.coeff[5][0] = "1.5e-6".into();
        click(&mut app, &ctx, "Apply changes");
        assert_eq!(app.cfg.coeff(0, 5), 1.5e-6);
        click(&mut app, &ctx, "Help");
        assert_eq!(app.tab, 3);
        assert!(draw(&mut app, &ctx, vec![])
            .iter()
            .any(|(s, _)| s.contains("WHAT THIS PROGRAM DOES")));
    }
}
