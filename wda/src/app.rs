use crate::physics::{ModelInput, Solver, GRID_SPACING, WALL_CUTOFF};
use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Stroke, Vec2};
use std::time::Duration;

const REFERENCE_TEMPERATURE: f64 = 1.2;
const REFERENCE_DENSITY: f64 = 0.035;
const SWEEP_INCREMENT: f64 = 0.1;
const SLOW_HISTORY_LIMIT: usize = 20;
/// Default top of the slow-mode density axis; covers the ρ* ≈ 2.33 wall peak
/// of the reference state (T*=1.2, ρ*=0.035, h=3).
const SLOW_DENSITY_AXIS_MAX: f64 = 2.5;
const COLORS: [Color32; 8] = [
    Color32::from_rgb(28, 112, 128),
    Color32::from_rgb(218, 117, 59),
    Color32::from_rgb(120, 91, 163),
    Color32::from_rgb(70, 135, 87),
    Color32::from_rgb(190, 77, 91),
    Color32::from_rgb(97, 111, 129),
    Color32::from_rgb(179, 145, 44),
    Color32::from_rgb(57, 140, 143),
];
const BARKER_COLORS: [Color32; 8] = [
    Color32::from_rgb(191, 51, 146),
    Color32::from_rgb(45, 96, 196),
    Color32::from_rgb(204, 143, 25),
    Color32::from_rgb(161, 55, 59),
    Color32::from_rgb(29, 146, 167),
    Color32::from_rgb(151, 94, 32),
    Color32::from_rgb(109, 71, 163),
    Color32::from_rgb(185, 71, 104),
];

#[derive(Clone)]
struct CurvePoint {
    separation: f64,
    free_energy: f64,
    barker_force: f64,
    adsorption: f64,
    density: Vec<f64>,
    coarse_density: Vec<f64>,
    converged: bool,
    iterations: usize,
}

struct PlotSeries {
    points: Vec<[f64; 2]>,
    color: Color32,
    dashed: bool,
}

struct BranchCurve {
    label: String,
    bulk_density: f64,
    color: Color32,
    points: Vec<CurvePoint>,
}

struct SweepJob {
    curve_index: usize,
    input: ModelInput,
    end: f64,
    increment: f64,
    next_h: f64,
    previous_profile: Option<(Vec<f64>, f64)>,
    solver: Option<Solver>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Page {
    Sweep,
    Slow,
}

pub struct ColloidApp {
    page: Page,
    start_separation: f64,
    end_separation: f64,
    slow_separation: f64,
    temperature: f64,
    bulk_density: f64,
    mixing: f64,
    curves: Vec<BranchCurve>,
    sweep: Option<SweepJob>,
    slow_solver: Option<Solver>,
    slow_history: Vec<Vec<f64>>,
    slow_playing: bool,
    iterations_per_frame: usize,
    slow_density_axis_max: f64,
    selected_curve: usize,
    selected_point: usize,
    status: String,
}

impl Default for ColloidApp {
    fn default() -> Self {
        Self {
            page: Page::Sweep,
            start_separation: 3.0,
            end_separation: 8.0,
            slow_separation: 4.0,
            temperature: REFERENCE_TEMPERATURE,
            bulk_density: REFERENCE_DENSITY,
            mixing: 0.7,
            curves: Vec::new(),
            sweep: None,
            slow_solver: None,
            slow_history: Vec::new(),
            slow_playing: false,
            iterations_per_frame: 1,
            slow_density_axis_max: SLOW_DENSITY_AXIS_MAX,
            selected_curve: 0,
            selected_point: 0,
            status: "Ready. Reference preset: T*=1.2, ρ*=0.035.".to_owned(),
        }
    }
}

impl ColloidApp {
    fn model_input(&self, separation: f64) -> ModelInput {
        ModelInput {
            bulk_density: self.bulk_density,
            temperature: self.temperature,
            mixing: self.mixing,
            separation,
        }
    }

    fn start_sweep(&mut self, reference: bool) {
        if self.sweep.is_some() {
            return;
        }
        if reference {
            self.temperature = REFERENCE_TEMPERATURE;
            self.bulk_density = REFERENCE_DENSITY;
        }
        if (self.end_separation - self.start_separation).abs() < 0.05 {
            self.status = "Choose distinct start and end separations.".to_owned();
            return;
        }
        let direction = if self.end_separation > self.start_separation {
            1.0
        } else {
            -1.0
        };
        let first = self.start_separation;
        let last = self.end_separation;
        let label = format!(
            "T*={:.2}, ρ*={:.3}, mix={:.2}, {:.2} → {:.2}",
            self.temperature, self.bulk_density, self.mixing, first, last
        );
        let curve_index = self.curves.len();
        self.curves.push(BranchCurve {
            label,
            bulk_density: self.bulk_density,
            color: COLORS[curve_index % COLORS.len()],
            points: Vec::new(),
        });
        self.selected_curve = curve_index;
        self.selected_point = 0;
        self.sweep = Some(SweepJob {
            curve_index,
            input: self.model_input(first),
            end: last,
            increment: direction * SWEEP_INCREMENT,
            next_h: first,
            previous_profile: None,
            solver: None,
        });
        self.status = "Sweep started. The first separation uses a uniform bulk profile.".to_owned();
    }

    fn start_slow_solver(&mut self, use_saved_profile: bool) {
        let seed = if use_saved_profile {
            self.curves.iter().rev().find_map(|curve| {
                curve
                    .points
                    .last()
                    .map(|point| (point.density.as_slice(), point.separation))
            })
        } else {
            None
        };
        let initialized_from_saved_profile = seed.is_some();
        let result = Solver::new(self.model_input(self.slow_separation), seed);
        match result {
            Ok(solver) => {
                self.slow_history.clear();
                self.record_slow_profile(solver.density());
                self.slow_solver = Some(solver);
                self.slow_playing = false;
                self.status = if initialized_from_saved_profile {
                    "Slow mode initialized from the latest saved profile.".to_owned()
                } else {
                    "Slow mode initialized from a uniform bulk profile.".to_owned()
                };
            }
            Err(error) => self.status = error.to_owned(),
        }
    }

    fn record_slow_profile(&mut self, density: &[f64]) {
        if self.slow_history.len() == SLOW_HISTORY_LIMIT {
            self.slow_history.remove(0);
        }
        self.slow_history.push(density.to_vec());
    }

    fn advance_sweep(&mut self) {
        let mut job = match self.sweep.take() {
            Some(job) => job,
            None => return,
        };
        for _ in 0..4 {
            if job.solver.is_none() {
                let mut input = job.input.clone();
                input.separation = job.next_h;
                let seed = job
                    .previous_profile
                    .as_ref()
                    .map(|(profile, old_h)| (profile.as_slice(), *old_h));
                match Solver::new(input, seed) {
                    Ok(solver) => job.solver = Some(solver),
                    Err(error) => {
                        self.status = error.to_owned();
                        self.sweep = None;
                        return;
                    }
                }
            }
            let done = {
                let solver = job.solver.as_mut().expect("solver initialized above");
                solver.advance();
                solver.report().converged || solver.report().iteration >= 10_000
            };
            if done {
                let solver = job.solver.take().expect("solver initialized above");
                let report = solver.report().clone();
                let profile = solver.density().to_vec();
                let h = solver.input().separation;
                let point = CurvePoint {
                    separation: h,
                    free_energy: report.dimensionless_free_energy,
                    barker_force: solver.barker_force(),
                    adsorption: solver.adsorption_excess(),
                    density: profile.clone(),
                    coarse_density: solver.coarse_density(),
                    converged: report.converged,
                    iterations: report.iteration,
                };
                self.curves[job.curve_index].points.push(point);
                job.previous_profile = Some((profile, h));
                self.selected_curve = job.curve_index;
                self.selected_point = self.curves[job.curve_index].points.len() - 1;
                if (h - job.end).abs() < 1e-8 {
                    self.sweep = None;
                    self.status = format!(
                        "Sweep complete: {} separations saved for this page session.",
                        self.curves[job.curve_index].points.len()
                    );
                    return;
                }
                let next_h = h + job.increment;
                let crossed_end = if job.increment > 0.0 {
                    next_h > job.end
                } else {
                    next_h < job.end
                };
                job.next_h = if crossed_end { job.end } else { next_h };
                job.input.separation = job.next_h;
                self.status = format!(
                    "Computed h={h:.2} in {} iterations{}.",
                    report.iteration,
                    if report.converged {
                        ""
                    } else {
                        " (iteration limit)"
                    }
                );
            }
        }
        self.sweep = Some(job);
    }

    fn current_profile(&self) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>, f64, f64)> {
        if self.page == Page::Slow {
            if let Some(solver) = &self.slow_solver {
                return Some((
                    solver.positions().to_vec(),
                    solver.density().to_vec(),
                    solver.coarse_density(),
                    solver.input().separation,
                    solver.input().bulk_density,
                ));
            }
        }
        if let Some(job) = &self.sweep {
            if let Some(solver) = &job.solver {
                return Some((
                    solver.positions().to_vec(),
                    solver.density().to_vec(),
                    solver.coarse_density(),
                    solver.input().separation,
                    solver.input().bulk_density,
                ));
            }
        }
        self.curves
            .get(self.selected_curve)
            .and_then(|curve| curve.points.get(self.selected_point))
            .map(|point| {
                let z = (0..point.density.len())
                    .map(|i| WALL_CUTOFF + i as f64 * GRID_SPACING)
                    .collect();
                (
                    z,
                    point.density.clone(),
                    point.coarse_density.clone(),
                    point.separation,
                    self.curves[self.selected_curve].bulk_density,
                )
            })
    }

    fn draw_controls(&mut self, ui: &mut egui::Ui) {
        ui.heading("Colloid GvdW Lab · WDA");
        ui.label("Weighted density approximation: fine and coarse density fields.");
        ui.add_space(8.0);
        ui.add_enabled_ui(self.sweep.is_none() && !self.slow_playing, |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut self.page, Page::Sweep, "Separation sweep");
                ui.selectable_value(&mut self.page, Page::Slow, "Slow mode");
            });
        });
        ui.separator();
        ui.label("Thermodynamic state");
        ui.add_enabled_ui(self.sweep.is_none(), |ui| {
            ui.add(egui::Slider::new(&mut self.temperature, 0.65..=3.0).text("T*"));
            ui.add(egui::Slider::new(&mut self.bulk_density, 0.005..=0.25).text("ρ*"));
            ui.add(egui::Slider::new(&mut self.mixing, 0.05..=0.99).text("mixing (old profile)"));
        });
        ui.small("Fixed grid spacing: Δz = 0.01 σ₂₂");
        ui.separator();
        if self.page == Page::Sweep {
            ui.label("Sweep endpoints");
            ui.add_enabled_ui(self.sweep.is_none(), |ui| {
                ui.add(
                    egui::DragValue::new(&mut self.start_separation)
                        .speed(0.05)
                        .range(1.5..=16.0)
                        .prefix("start h = "),
                );
                ui.add(
                    egui::DragValue::new(&mut self.end_separation)
                        .speed(0.05)
                        .range(1.5..=16.0)
                        .prefix("end h = "),
                );
            });
            ui.small(
                "The first profile starts uniform; each later point uses the previous profile.",
            );
            let enabled = self.sweep.is_none();
            ui.add_enabled_ui(enabled, |ui| {
                if ui.button("Run sweep").clicked() {
                    self.start_sweep(false);
                }
                if ui
                    .button("Run reference sweep (T*=1.2, ρ*=0.035)")
                    .clicked()
                {
                    self.start_sweep(true);
                }
            });
            if self.sweep.is_some() && ui.button("Stop sweep").clicked() {
                self.sweep = None;
                self.status = "Sweep stopped. Completed points remain on the plot.".to_owned();
            }
            if !self.curves.is_empty() && ui.button("Erase all curves").clicked() {
                self.curves.clear();
                self.selected_curve = 0;
                self.selected_point = 0;
                self.status = "Curves erased.".to_owned();
            }
        } else {
            ui.label("Single separation");
            ui.add(
                egui::DragValue::new(&mut self.slow_separation)
                    .speed(0.05)
                    .range(1.5..=16.0)
                    .prefix("h = "),
            );
            ui.small("Input changes apply the next time you initialize the solver.");
            let can_seed = self.curves.iter().any(|curve| !curve.points.is_empty());
            ui.horizontal(|ui| {
                if ui.button("Initialize from uniform bulk").clicked() {
                    self.start_slow_solver(false);
                }
                if ui
                    .add_enabled(can_seed, egui::Button::new("Use saved profile"))
                    .clicked()
                {
                    self.start_slow_solver(true);
                }
            });
            ui.horizontal(|ui| {
                let can_advance = self.slow_solver.as_ref().is_some_and(|solver| {
                    !solver.report().converged && solver.report().iteration < 10_000
                });
                if ui
                    .add_enabled(
                        can_advance,
                        egui::Button::new(if self.slow_playing { "Pause" } else { "Play" }),
                    )
                    .clicked()
                {
                    self.slow_playing = !self.slow_playing;
                }
                if ui
                    .add_enabled(can_advance, egui::Button::new("Step once"))
                    .clicked()
                {
                    if let Some(solver) = &mut self.slow_solver {
                        solver.advance();
                        self.slow_history.push(solver.density().to_vec());
                        if self.slow_history.len() > SLOW_HISTORY_LIMIT {
                            self.slow_history.remove(0);
                        }
                    }
                }
            });
            ui.add(
                egui::Slider::new(&mut self.iterations_per_frame, 1..=20).text("steps per frame"),
            );
            ui.add(
                egui::DragValue::new(&mut self.slow_density_axis_max)
                    .speed(0.05)
                    .range(0.1..=5.0)
                    .prefix("density axis max ρ* = "),
            );
            ui.small("The density axis stays fixed while the profile evolves.");
            if let Some(solver) = &self.slow_solver {
                let report = solver.report();
                ui.label(format!("Iteration: {}", report.iteration));
                ui.label(format!(
                    "Largest density change: {:.3e}",
                    report.max_density_change
                ));
                ui.label(format!(
                    "ΔF / (A kBT): {:.6}",
                    report.dimensionless_free_energy
                ));
                ui.label(format!(
                    "State: {}",
                    if report.converged {
                        "converged"
                    } else {
                        "iterating"
                    }
                ));
            }
        }
        ui.separator();
        ui.label(&self.status);
        ui.add_space(6.0);
        ui.small(
            "Curves are kept in memory for this page session and are cleared when the page closes.",
        );
        ui.add_space(8.0);
        egui::CollapsingHeader::new("What the model computes").show(ui, |ui| {
            ui.label("A planar GvdW weighted density approximation for a Lennard-Jones solvent between two walls.");
            ui.label("The fine-grained density ρ(z) is averaged over a sphere of radius σ₂₂ to obtain the coarse-grained weighted density.");
            ui.label("The excluded-volume free-energy term uses the weighted density; the entropy and particle number use ρ(z). The weighted-density variation also contributes a nonlocal convolution to the iteration.");
            ui.label("Different starting profiles can settle into different local minima. A higher free-energy branch is metastable relative to a lower branch found at the same conditions.");
            ui.label("The solver follows the requested initial guess; it does not certify that every possible minimum has been found.");
        });
    }

    fn draw_visuals(&mut self, ui: &mut egui::Ui) {
        if self.page == Page::Slow {
            if let Some(solver) = &self.slow_solver {
                let report = solver.report();
                ui.heading(format!("Slow mode · iteration {}", report.iteration));
                ui.small(
                    "Fine density: dark teal with a faint iteration trail. Coarse weighted density: dashed orange.",
                );
                draw_density(
                    ui,
                    solver.positions(),
                    solver.density(),
                    &solver.coarse_density(),
                    solver.input().separation,
                    solver.input().bulk_density,
                    &self.slow_history,
                    Some(self.slow_density_axis_max),
                    ui.available_height().max(360.0),
                );
            } else {
                ui.heading("Slow mode · density profile");
                ui.label("Initialize the solver to watch the density profile evolve one iteration at a time.");
            }
            return;
        }
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                let series: Vec<PlotSeries> = self
                    .curves
                    .iter()
                    .map(|curve| {
                        PlotSeries {
                            points: curve
                                .points
                                .iter()
                                .map(|point| [point.separation, point.free_energy])
                                .collect(),
                            color: curve.color,
                            dashed: false,
                        }
                    })
                    .collect();
                draw_chart(
                    ui,
                    "Free energy vs plate separation",
                    "h / σ₂₂",
                    "ΔF / (A kBT)",
                    &series,
                );
                ui.add_space(4.0);
                let adsorption: Vec<PlotSeries> = self
                    .curves
                    .iter()
                    .map(|curve| {
                        PlotSeries {
                            points: curve
                                .points
                                .iter()
                                .map(|point| [point.separation, point.adsorption])
                                .collect(),
                            color: curve.color,
                            dashed: false,
                        }
                    })
                    .collect();
                draw_chart(ui, "Excess adsorption", "h / σ₂₂", "Γ*", &adsorption);
                ui.add_space(4.0);
                let mut forces = Vec::new();
                for (curve_index, curve) in self.curves.iter().enumerate() {
                    let slope = curve
                        .points
                        .windows(2)
                        .filter(|pair| pair[0].converged && pair[1].converged)
                        .map(|pair| {
                            let dh = pair[1].separation - pair[0].separation;
                            [
                                0.5 * (pair[1].separation + pair[0].separation),
                                -(pair[1].free_energy - pair[0].free_energy) / dh,
                            ]
                        })
                        .collect();
                    forces.push(PlotSeries {
                        points: slope,
                        color: curve.color,
                        dashed: false,
                    });
                    forces.push(PlotSeries {
                        points: curve
                            .points
                            .iter()
                            .filter(|point| point.converged)
                            .map(|point| [point.separation, point.barker_force])
                            .collect(),
                        color: BARKER_COLORS[curve_index % BARKER_COLORS.len()],
                        dashed: true,
                    });
                }
                draw_chart(
                    ui,
                    "Solvation force: free-energy slope vs Barker",
                    "h / σ₂₂",
                    "β Fₛ / A",
                    &forces,
                );
                ui.horizontal(|ui| {
                    ui.label("Solid: −d(ΔF/A)/dh");
                    ui.label("Dashed, contrasting colors: Barker force from the density profile");
                });
                ui.small("On smooth converged branches, the estimates should agree within discretization error. A gap near an abrupt branch switch can occur when the finite difference spans the transition.");
                for curve in &self.curves {
                    let squared_error: Vec<f64> = curve
                        .points
                        .windows(2)
                        .filter(|pair| pair[0].converged && pair[1].converged)
                        .map(|pair| {
                            let dh = pair[1].separation - pair[0].separation;
                            let slope = -(pair[1].free_energy - pair[0].free_energy) / dh;
                            let barker = 0.5 * (pair[0].barker_force + pair[1].barker_force);
                            (slope - barker).powi(2)
                        })
                        .collect();
                    if !squared_error.is_empty() {
                        let rms = (squared_error.iter().sum::<f64>() / squared_error.len() as f64).sqrt();
                        ui.colored_label(
                            curve.color,
                            format!("{} — overall RMS force difference: {rms:.3e}", curve.label),
                        );
                    }
                }
            });
            ui.separator();
            ui.vertical(|ui| {
                if let Some((z, density, coarse_density, h, bulk_density)) = self.current_profile() {
                    draw_density(
                        ui,
                        &z,
                        &density,
                        &coarse_density,
                        h,
                        bulk_density,
                        &[],
                        None,
                        280.0,
                    );
                } else {
                    ui.heading("Density profile");
                    ui.label("Run a sweep or initialize slow mode to view a profile.");
                    ui.allocate_space(Vec2::new(ui.available_width(), 240.0));
                }
                ui.add_space(8.0);
                ui.heading("Saved runs");
                for index in 0..self.curves.len() {
                    let curve_color = self.curves[index].color;
                    let curve_label = self.curves[index].label.clone();
                    let point_count = self.curves[index].points.len();
                    ui.horizontal(|ui| {
                        ui.colored_label(curve_color, "━━");
                        ui.colored_label(BARKER_COLORS[index % BARKER_COLORS.len()], "┄┄");
                        ui.selectable_value(&mut self.selected_curve, index, curve_label);
                    });
                    if self.selected_curve == index && point_count > 0 {
                        self.selected_point = self.selected_point.min(point_count - 1);
                        ui.add(
                            egui::Slider::new(&mut self.selected_point, 0..=point_count - 1)
                                .text("profile h"),
                        );
                        let point = &self.curves[index].points[self.selected_point];
                        ui.small(format!(
                            "h={:.2}; {} iterations; {}",
                            point.separation,
                            point.iterations,
                            if point.converged {
                                "converged"
                            } else {
                                "iteration limit"
                            }
                        ));
                    }
                }
                if self.curves.is_empty() {
                    ui.small("Run the reference state first to create a baseline curve.");
                }
            });
        });
    }
}

impl eframe::App for ColloidApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        if self.sweep.is_some() {
            self.advance_sweep();
        }
        if self.slow_playing {
            if let Some(solver) = &mut self.slow_solver {
                for _ in 0..self.iterations_per_frame {
                    if solver.report().converged || solver.report().iteration >= 10_000 {
                        break;
                    }
                    solver.advance();
                    self.slow_history.push(solver.density().to_vec());
                    if self.slow_history.len() > SLOW_HISTORY_LIMIT {
                        self.slow_history.remove(0);
                    }
                }
                if solver.report().converged || solver.report().iteration >= 10_000 {
                    self.slow_playing = false;
                }
            } else {
                self.slow_playing = false;
            }
        }
        if self.sweep.is_some() || self.slow_playing {
            ctx.request_repaint_after(Duration::from_millis(16));
        }

        egui::SidePanel::left("controls")
            .resizable(true)
            .default_width(310.0)
            .show(ctx, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| self.draw_controls(ui));
            });
        egui::CentralPanel::default().show(ctx, |ui| {
            egui::ScrollArea::both().show(ui, |ui| self.draw_visuals(ui));
        });
    }
}

fn draw_chart(ui: &mut egui::Ui, title: &str, x_name: &str, y_name: &str, series: &[PlotSeries]) {
    ui.heading(title);
    let width = ui.available_width().max(260.0);
    let (outer, _) = ui.allocate_exact_size(Vec2::new(width, 255.0), Sense::hover());
    let plot = Rect::from_min_max(
        outer.min + Vec2::new(42.0, 8.0),
        outer.max - Vec2::new(12.0, 45.0),
    );
    let painter = ui.painter();
    painter.rect_filled(plot, 3.0, Color32::from_rgb(252, 251, 247));
    painter.rect_stroke(plot, 3.0, Stroke::new(1.0_f32, Color32::from_gray(190)));
    let values: Vec<[f64; 2]> = series
        .iter()
        .flat_map(|item| item.points.iter().copied())
        .collect();
    if values.is_empty() {
        painter.text(
            plot.center(),
            Align2::CENTER_CENTER,
            "No curve yet",
            FontId::proportional(14.0),
            Color32::GRAY,
        );
        painter.text(
            Pos2::new(plot.center().x, outer.max.y - 4.0),
            Align2::CENTER_BOTTOM,
            x_name,
            FontId::proportional(11.0),
            Color32::DARK_GRAY,
        );
        return;
    }
    let (mut xmin, mut xmax) = minmax(values.iter().map(|point| point[0]));
    let (mut ymin, mut ymax) = minmax(values.iter().map(|point| point[1]));
    if (xmax - xmin).abs() < 1e-12 {
        xmin -= 0.5;
        xmax += 0.5;
    }
    if (ymax - ymin).abs() < 1e-12 {
        ymin -= 0.5;
        ymax += 0.5;
    }
    let ypad = (ymax - ymin) * 0.08;
    ymin -= ypad;
    ymax += ypad;
    for tick in 0..=4 {
        let fraction = tick as f32 / 4.0;
        let y = plot.bottom() - fraction * plot.height();
        painter.line_segment(
            [Pos2::new(plot.left(), y), Pos2::new(plot.right(), y)],
            Stroke::new(0.6_f32, Color32::from_gray(222)),
        );
        let value = ymin + (ymax - ymin) * f64::from(fraction);
        painter.text(
            Pos2::new(plot.left() - 5.0, y),
            Align2::RIGHT_CENTER,
            format!("{value:.2}"),
            FontId::proportional(9.0),
            Color32::DARK_GRAY,
        );
    }
    let x_precision = if xmax - xmin < 1.0 {
        2
    } else if xmax - xmin < 10.0 {
        1
    } else {
        0
    };
    for tick in 0..=4 {
        let fraction = tick as f32 / 4.0;
        let x = plot.left() + fraction * plot.width();
        painter.line_segment(
            [Pos2::new(x, plot.top()), Pos2::new(x, plot.bottom())],
            Stroke::new(0.6_f32, Color32::from_gray(222)),
        );
        painter.line_segment(
            [
                Pos2::new(x, plot.bottom()),
                Pos2::new(x, plot.bottom() + 3.0),
            ],
            Stroke::new(1.0_f32, Color32::from_gray(150)),
        );
        let value = xmin + (xmax - xmin) * f64::from(fraction);
        painter.text(
            Pos2::new(x, plot.bottom() + 5.0),
            Align2::CENTER_TOP,
            format!("{value:.x_precision$}"),
            FontId::proportional(9.0),
            Color32::DARK_GRAY,
        );
    }
    for item in series {
        let mapped: Vec<Pos2> = item
            .points
            .iter()
            .map(|point| {
                Pos2::new(
                    plot.left()
                        + ((point[0] - xmin) / (xmax - xmin).max(1e-12)) as f32 * plot.width(),
                    plot.bottom()
                        - ((point[1] - ymin) / (ymax - ymin).max(1e-12)) as f32 * plot.height(),
                )
            })
            .collect();
        for (index, pair) in mapped.windows(2).enumerate() {
            if !item.dashed || index % 2 == 0 {
                painter.line_segment([pair[0], pair[1]], Stroke::new(2.0_f32, item.color));
            }
        }
        if !item.dashed {
            for point in mapped {
                painter.circle_filled(point, 2.5, item.color);
            }
        }
    }
    painter.text(
        Pos2::new(plot.center().x, outer.max.y - 3.0),
        Align2::CENTER_BOTTOM,
        x_name,
        FontId::proportional(11.0),
        Color32::DARK_GRAY,
    );
    painter.text(
        Pos2::new(outer.left() + 4.0, plot.center().y),
        Align2::CENTER_CENTER,
        y_name,
        FontId::proportional(10.0),
        Color32::DARK_GRAY,
    );
}

fn draw_density(
    ui: &mut egui::Ui,
    z: &[f64],
    rho: &[f64],
    coarse_rho: &[f64],
    h: f64,
    bulk_density: f64,
    history: &[Vec<f64>],
    fixed_axis_max: Option<f64>,
    height: f32,
) {
    ui.heading(format!("Density profile at h={h:.2}"));
    ui.horizontal_wrapped(|ui| {
        draw_density_legend_line(ui, COLORS[0], false);
        ui.label("Fine-grained density ρ(z)");
        draw_density_legend_line(ui, Color32::from_rgb(218, 117, 59), true);
        ui.label("Weighted coarse-grained density");
        draw_bar_rho_symbol(ui);
    });
    let width = ui.available_width().max(250.0);
    let (outer, _) = ui.allocate_exact_size(Vec2::new(width, height), Sense::hover());
    let plot = Rect::from_min_max(
        outer.min + Vec2::new(42.0, 8.0),
        outer.max - Vec2::new(12.0, 27.0),
    );
    let painter = ui.painter();
    painter.rect_filled(plot, 3.0, Color32::from_rgb(252, 251, 247));
    painter.rect_stroke(plot, 3.0, Stroke::new(1.0_f32, Color32::from_gray(190)));
    let max_rho = density_axis_max(
        fixed_axis_max,
        history
            .iter()
            .flat_map(|profile| profile.iter().copied())
            .chain(rho.iter().copied())
            .chain(coarse_rho.iter().copied()),
    );
    // Values above a fixed axis maximum are cut off at the plot edge.
    let curve_painter = painter.with_clip_rect(plot);
    for tick in 0..=4 {
        let fraction = tick as f32 / 4.0;
        let y = plot.bottom() - fraction * plot.height();
        painter.line_segment(
            [Pos2::new(plot.left(), y), Pos2::new(plot.right(), y)],
            Stroke::new(0.6_f32, Color32::from_gray(222)),
        );
        painter.text(
            Pos2::new(plot.left() - 5.0, y),
            Align2::RIGHT_CENTER,
            format!("{:.2}", f64::from(fraction) * max_rho),
            FontId::proportional(9.0),
            Color32::DARK_GRAY,
        );
    }
    let map_profile = |profile: &[f64]| -> Vec<Pos2> {
        z.iter()
            .zip(profile)
            .map(|(x, y)| {
                Pos2::new(
                    plot.left()
                        + ((*x - WALL_CUTOFF) / (h - 2.0 * WALL_CUTOFF).max(1e-8)) as f32
                            * plot.width(),
                    plot.bottom() - (*y / max_rho) as f32 * plot.height(),
                )
            })
            .collect()
    };
    let previous_count = history.len().saturating_sub(1);
    for (index, profile) in history.iter().take(previous_count).enumerate() {
        if profile.len() != z.len() {
            continue;
        }
        let alpha = 35 + (index + 1) * 110 / previous_count.max(1);
        let color = Color32::from_rgba_unmultiplied(71, 107, 153, alpha.min(145) as u8);
        for pair in map_profile(profile).windows(2) {
            curve_painter.line_segment([pair[0], pair[1]], Stroke::new(1.5_f32, color));
        }
    }
    for pair in map_profile(rho).windows(2) {
        curve_painter.line_segment([pair[0], pair[1]], Stroke::new(2.6_f32, COLORS[0]));
    }
    for (index, pair) in map_profile(coarse_rho).windows(2).enumerate() {
        if index % 2 == 0 {
            curve_painter.line_segment(
                [pair[0], pair[1]],
                Stroke::new(2.2_f32, Color32::from_rgb(218, 117, 59)),
            );
        }
    }
    let bulk_y = plot.bottom() - (bulk_density / max_rho) as f32 * plot.height();
    curve_painter.line_segment(
        [
            Pos2::new(plot.left(), bulk_y),
            Pos2::new(plot.right(), bulk_y),
        ],
        Stroke::new(1.0_f32, Color32::from_gray(110)),
    );
    painter.text(
        Pos2::new(plot.center().x, outer.max.y - 3.0),
        Align2::CENTER_BOTTOM,
        "z / σ₂₂",
        FontId::proportional(11.0),
        Color32::DARK_GRAY,
    );
    painter.text(
        Pos2::new(outer.left() + 5.0, plot.center().y),
        Align2::CENTER_CENTER,
        "ρ*",
        FontId::proportional(10.0),
        Color32::DARK_GRAY,
    );
}

/// Top of the density axis: the fixed value when one is given, otherwise the
/// largest plotted value plus 10 % headroom (never below 0.055).
fn density_axis_max(fixed: Option<f64>, values: impl Iterator<Item = f64>) -> f64 {
    fixed.unwrap_or_else(|| values.fold(0.0_f64, f64::max).max(0.05) * 1.1)
}

fn draw_density_legend_line(ui: &mut egui::Ui, color: Color32, dashed: bool) {
    let (swatch, _) = ui.allocate_exact_size(Vec2::new(24.0, 12.0), Sense::hover());
    let y = swatch.center().y;
    let painter = ui.painter();
    if dashed {
        for segment in 0..3 {
            let x0 = swatch.left() + 2.0 + segment as f32 * 7.0;
            painter.line_segment(
                [Pos2::new(x0, y), Pos2::new(x0 + 4.0, y)],
                Stroke::new(2.0_f32, color),
            );
        }
    } else {
        painter.line_segment(
            [
                Pos2::new(swatch.left() + 2.0, y),
                Pos2::new(swatch.right() - 2.0, y),
            ],
            Stroke::new(2.0_f32, color),
        );
    }
}

fn draw_bar_rho_symbol(ui: &mut egui::Ui) {
    let (symbol, _) = ui.allocate_exact_size(Vec2::new(27.0, 18.0), Sense::hover());
    let painter = ui.painter();
    painter.text(
        Pos2::new(symbol.left() + 7.0, symbol.center().y + 2.0),
        Align2::CENTER_CENTER,
        "ρ",
        FontId::proportional(14.0),
        Color32::DARK_GRAY,
    );
    painter.line_segment(
        [
            Pos2::new(symbol.left() + 2.0, symbol.center().y - 6.0),
            Pos2::new(symbol.left() + 12.0, symbol.center().y - 6.0),
        ],
        Stroke::new(1.0_f32, Color32::DARK_GRAY),
    );
    painter.text(
        Pos2::new(symbol.left() + 16.0, symbol.center().y + 2.0),
        Align2::LEFT_CENTER,
        "(z)",
        FontId::proportional(12.0),
        Color32::DARK_GRAY,
    );
}

fn minmax(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), value| {
        (min.min(value), max.max(value))
    })
}

#[cfg(test)]
mod tests {
    use super::density_axis_max;

    #[test]
    fn fixed_density_axis_ignores_the_profile_values() {
        let early = [0.035, 0.04, 0.05];
        let late = [0.035, 1.8, 2.3];
        assert_eq!(density_axis_max(Some(2.5), early.iter().copied()), 2.5);
        assert_eq!(density_axis_max(Some(2.5), late.iter().copied()), 2.5);
    }

    #[test]
    fn automatic_density_axis_leaves_headroom_above_the_largest_value() {
        let values = [0.1, 2.0, 0.5];
        assert!((density_axis_max(None, values.iter().copied()) - 2.2).abs() < 1e-12);
    }

    #[test]
    fn automatic_density_axis_has_a_floor_for_dilute_profiles() {
        let values = [0.001, 0.002];
        assert!((density_axis_max(None, values.iter().copied()) - 0.055).abs() < 1e-12);
    }
}
