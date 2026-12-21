//! UI-independent planar generalized van der Waals solver.
//!
//! The reduced units and fine-grained functional follow Freasier and Nordholm,
//! J. Chem. Phys. 79, 4431 (1983). The fixed z-grid is 0.01 sigma_22, matching
//! the supplied reference input. A profile seed is deliberately part of the
//! solver API because the fixed-point equation has multiple accessible branches.

pub const GRID_SPACING: f64 = 0.01;
pub const WALL_CUTOFF: f64 = 0.7;
const SIGMA_12: f64 = 1.095_447_870_778_267_3;
const EPSILON_12: f64 = 1.277_555_110_220_440_8;
const SIGMA_11: f64 = 1.192_364_170_337_738_6;
const WALL_NUMBER_DENSITY: f64 = 1.274;
const MAX_ITERATIONS: usize = 10_000;

#[derive(Clone, Debug)]
pub struct ModelInput {
    pub bulk_density: f64,
    pub temperature: f64,
    pub mixing: f64,
    pub separation: f64,
}

impl ModelInput {
    pub fn validate(&self) -> Result<(), &'static str> {
        if !(0.001..=0.30).contains(&self.bulk_density) {
            return Err("Bulk density must be between 0.001 and 0.30.");
        }
        if !(0.65..=3.0).contains(&self.temperature) {
            return Err("Reduced temperature must be between 0.65 and 3.0.");
        }
        if !(0.01..=0.99).contains(&self.mixing) {
            return Err("Mixing must be between 0.01 and 0.99.");
        }
        if self.separation < 2.0 * WALL_CUTOFF + 0.1 {
            return Err("Separation must leave space between the two wall cutoffs.");
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct IterationReport {
    pub iteration: usize,
    pub max_density_change: f64,
    pub dimensionless_free_energy: f64,
    pub converged: bool,
}

#[derive(Clone, Debug)]
pub struct Solver {
    input: ModelInput,
    z: Vec<f64>,
    density: Vec<f64>,
    report: IterationReport,
    chemical_potential: f64,
    beta_pressure: f64,
    attraction_kernel: Vec<f64>,
}

impl Solver {
    pub fn new(input: ModelInput, seed: Option<(&[f64], f64)>) -> Result<Self, &'static str> {
        input.validate()?;
        let cells = ((input.separation - 2.0 * WALL_CUTOFF) / GRID_SPACING).floor() as usize + 1;
        if !(2..=2_000).contains(&cells) {
            return Err("This separation requires an unsupported grid size.");
        }
        let z: Vec<f64> = (0..cells)
            .map(|i| WALL_CUTOFF + i as f64 * GRID_SPACING)
            .collect();
        let density = match seed {
            Some((profile, old_h)) => {
                transfer_profile(profile, old_h, input.separation, &z, input.bulk_density)
            }
            None => vec![input.bulk_density; cells],
        };
        let attraction_kernel = (0..cells)
            .map(|offset| {
                attraction_potential(offset as f64 * GRID_SPACING, input.temperature) * GRID_SPACING
            })
            .collect();
        let (chemical_potential, beta_pressure) = bulk_state(input.bulk_density, input.temperature);
        let mut solver = Self {
            input,
            z,
            density,
            report: IterationReport {
                iteration: 0,
                max_density_change: f64::INFINITY,
                dimensionless_free_energy: 0.0,
                converged: false,
            },
            chemical_potential,
            beta_pressure,
            attraction_kernel,
        };
        solver.report.dimensionless_free_energy = solver.free_energy();
        Ok(solver)
    }

    pub fn input(&self) -> &ModelInput {
        &self.input
    }
    pub fn positions(&self) -> &[f64] {
        &self.z
    }
    pub fn density(&self) -> &[f64] {
        &self.density
    }
    pub fn report(&self) -> &IterationReport {
        &self.report
    }

    /// Advance the Picard iteration once. `mixing` is the fraction of the old
    /// profile retained, matching `dmm` in the supplied Fortran input.
    pub fn advance(&mut self) -> &IterationReport {
        if self.report.converged || self.report.iteration >= MAX_ITERATIONS {
            return &self.report;
        }
        let coarse = self.coarse_density();
        let mut target = vec![0.0; self.density.len()];
        for i in 0..self.density.len() {
            let mut hard_sphere = 0.0;
            let mut attraction = 0.0;
            for j in 0..self.density.len() {
                let offset = i.abs_diff(j);
                attraction += self.density[j] * self.attraction_kernel[offset];
                if offset <= 100 {
                    let distance = offset as f64 * GRID_SPACING;
                    let weight = (1.0 - distance * distance).max(0.0);
                    hard_sphere += self.density[j] / (1.0 - coarse[j]).max(1e-10)
                        * weight
                        * GRID_SPACING
                        * 0.75;
                }
            }
            let wall = wall_potential(self.z[i], self.input.separation, self.input.temperature);
            let exponent = self.chemical_potential - wall - attraction - hard_sphere;
            let value = (1.0 - coarse[i]).max(1e-12) * exponent.clamp(-60.0, 30.0).exp();
            // Only the weighted density is constrained by excluded volume.
            // The fine-grained density may exceed unity near the walls.
            target[i] = value.max(1e-12);
        }
        let mut max_change: f64 = 0.0;
        for (current, proposed) in self.density.iter_mut().zip(target) {
            let next = self.input.mixing * *current + (1.0 - self.input.mixing) * proposed;
            max_change = max_change.max((next - *current).abs());
            *current = next;
        }
        self.report.iteration += 1;
        self.report.max_density_change = max_change;
        self.report.dimensionless_free_energy = self.free_energy();
        self.report.converged = max_change < 1e-7;
        &self.report
    }

    pub fn adsorption_excess(&self) -> f64 {
        trapezoid(&self.z, &self.density) - self.input.bulk_density * self.input.separation
    }

    /// Barker's expression for the dimensionless solvation force β F_s / A.
    /// The external potential is differentiated with respect to the position
    /// of the right wall while holding the optimized density profile fixed.
    pub fn barker_force(&self) -> f64 {
        let amplitude = EPSILON_12 * (WALL_NUMBER_DENSITY / SIGMA_11.powi(3)) * SIGMA_12.powi(3)
            / self.input.temperature;
        let integrand: Vec<f64> = self
            .z
            .iter()
            .zip(&self.density)
            .map(|(z, rho)| rho * amplitude * wall_one_derivative(self.input.separation - z))
            .collect();
        -self.beta_pressure - trapezoid(&self.z, &integrand)
    }

    /// Article's weighted density: a spherical volume average of the
    /// fine-grained density, reduced to the planar kernel 3/4 (1-s²).
    pub fn coarse_density(&self) -> Vec<f64> {
        let mut result = vec![0.0; self.density.len()];
        for (i, value) in result.iter_mut().enumerate() {
            let lo = i.saturating_sub(100);
            let hi = (i + 100).min(self.density.len() - 1);
            let mut sum = 0.0;
            for j in lo..=hi {
                let distance = (i.abs_diff(j) as f64) * GRID_SPACING;
                sum += self.density[j] * (1.0 - distance * distance).max(0.0) * GRID_SPACING;
            }
            *value = (0.75 * sum).clamp(0.0, 0.999_999);
        }
        result
    }

    fn free_energy(&self) -> f64 {
        let coarse = self.coarse_density();
        let mut local = Vec::with_capacity(self.density.len());
        for i in 0..self.density.len() {
            let rho = self.density[i].max(1e-14);
            let mut attraction = 0.0;
            for j in 0..self.density.len() {
                attraction += self.density[j] * self.attraction_kernel[i.abs_diff(j)];
            }
            let wall = wall_potential(self.z[i], self.input.separation, self.input.temperature);
            let local_value = rho * (rho.ln() - 1.0 - (1.0 - coarse[i]).max(1e-12).ln() + wall)
                + 0.5 * rho * attraction
                - self.chemical_potential * rho;
            local.push(local_value);
        }
        trapezoid(&self.z, &local) + self.beta_pressure * self.input.separation
    }
}

pub fn transfer_profile(
    profile: &[f64],
    old_h: f64,
    new_h: f64,
    new_z: &[f64],
    bulk: f64,
) -> Vec<f64> {
    if profile.is_empty() {
        return vec![bulk; new_z.len()];
    }
    let old_half_gap = (old_h - 2.0 * WALL_CUTOFF) * 0.5;
    new_z
        .iter()
        .map(|z| {
            // The two walls remain fixed relative to their own adjacent fluid.
            // On expansion the old mid-plane value fills the newly opened center;
            // on compression, the overlapping wall layers seed the narrower gap.
            let from_nearest_wall = (z - WALL_CUTOFF).min(new_h - WALL_CUTOFF - z);
            let old_position = from_nearest_wall.min(old_half_gap) / GRID_SPACING;
            let index = old_position.clamp(0.0, (profile.len() - 1) as f64);
            let left = index.floor() as usize;
            let right = (left + 1).min(profile.len() - 1);
            let fraction = index - left as f64;
            profile[left] * (1.0 - fraction) + profile[right] * fraction
        })
        .collect()
}

fn bulk_state(rho: f64, temperature: f64) -> (f64, f64) {
    let attraction = -32.0 * std::f64::consts::PI / 9.0;
    let chemical_potential =
        rho.ln() - (1.0 - rho).ln() + rho / (1.0 - rho) + rho * attraction / temperature;
    let beta_pressure = rho + rho * rho / (1.0 - rho) + 0.5 * rho * rho * attraction / temperature;
    (chemical_potential, beta_pressure)
}

fn attraction_potential(distance: f64, temperature: f64) -> f64 {
    if distance <= 1.0 {
        -6.0 * std::f64::consts::PI / (5.0 * temperature)
    } else {
        let ratio = 1.0 / distance;
        4.0 * std::f64::consts::PI / temperature * (0.2 * ratio.powi(10) - 0.5 * ratio.powi(4))
    }
}

fn wall_potential(z: f64, h: f64, temperature: f64) -> f64 {
    let rho_wall = WALL_NUMBER_DENSITY / SIGMA_11.powi(3);
    let amplitude = EPSILON_12 * rho_wall * SIGMA_12.powi(3) / temperature;
    amplitude * (wall_one(z) + wall_one(h - z))
}

fn wall_one(distance: f64) -> f64 {
    let ratio = SIGMA_12 / distance.max(WALL_CUTOFF);
    let ratio3 = ratio.powi(3);
    let ratio9 = ratio3.powi(3);
    4.0 * std::f64::consts::PI * (ratio9 / 45.0 - ratio3 / 6.0)
}

fn wall_one_derivative(distance: f64) -> f64 {
    let distance = distance.max(WALL_CUTOFF);
    let ratio = SIGMA_12 / distance;
    4.0 * std::f64::consts::PI
        * (-ratio.powi(9) / (5.0 * distance) + ratio.powi(3) / (2.0 * distance))
}

fn trapezoid(x: &[f64], y: &[f64]) -> f64 {
    if x.len() < 2 {
        return 0.0;
    }
    (0..x.len() - 1)
        .map(|i| 0.5 * (y[i] + y[i + 1]) * (x[i + 1] - x[i]))
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(h: f64) -> ModelInput {
        ModelInput {
            bulk_density: 0.035,
            temperature: 1.2,
            mixing: 0.7,
            separation: h,
        }
    }

    #[test]
    fn rejects_invalid_physical_inputs() {
        assert!(input(1.4).validate().is_err());
        let mut bad = input(4.0);
        bad.bulk_density = 0.0;
        assert!(bad.validate().is_err());
    }

    #[test]
    fn creates_finite_uniform_seed_and_iteration() {
        let mut solver = Solver::new(input(4.0), None).unwrap();
        assert!(solver.density().iter().all(|value| value.is_finite()));
        solver.advance();
        assert!(solver
            .density()
            .iter()
            .all(|value| value.is_finite() && *value >= 0.0));
        assert_eq!(solver.report().iteration, 1);
    }

    #[test]
    fn weighted_density_is_a_smoothed_field_distinct_from_fine_density() {
        let solver = Solver::new(input(4.0), None).unwrap();
        let coarse = solver.coarse_density();
        let center = coarse.len() / 2;
        assert_eq!(coarse.len(), solver.density().len());
        assert!((coarse[center] - solver.density()[center]).abs() < 1e-4);
        assert!(coarse[0] < solver.density()[0]);
        assert!(coarse.iter().all(|value| value.is_finite()));
    }

    #[test]
    fn reference_wda_profile_allows_fine_density_above_unity() {
        let mut solver = Solver::new(input(3.0), None).unwrap();
        for _ in 0..1_000 {
            if solver.report().converged {
                break;
            }
            solver.advance();
        }
        assert!(solver.report().converged);
        let max_fine = solver.density().iter().copied().fold(0.0_f64, f64::max);
        let max_coarse = solver
            .coarse_density()
            .iter()
            .copied()
            .fold(0.0_f64, f64::max);
        // Golden value from dft1c.lj.qarb.f at T*=1.2, rho*=0.035,
        // h=3.0, mixing=0.7, uniform initial profile (kread=0).
        assert!(
            (max_fine - 2.328_640_70).abs() < 0.002,
            "fine-density maximum {max_fine} differs from the Fortran WDA reference"
        );
        assert!(max_coarse < 1.0, "coarse density reached {max_coarse}");
    }

    #[test]
    fn uniform_seed_at_low_reference_separation_reaches_dense_profile() {
        let mut solver = Solver::new(input(3.0), None).unwrap();
        for _ in 0..1_000 {
            if solver.report().converged {
                break;
            }
            solver.advance();
        }
        assert!(solver.report().converged);
        assert!(solver.density()[solver.density().len() / 2] > 0.2);
    }

    #[test]
    fn opposite_seeded_sweeps_retain_distinct_branches() {
        fn run_path(start: f64, increment: f64) -> (f64, f64) {
            let mut previous: Option<(Vec<f64>, f64)> = None;
            let mut result = None;
            for step in 0..=25 {
                let h = start + increment * step as f64;
                let seed = previous
                    .as_ref()
                    .map(|(profile, old_h)| (profile.as_slice(), *old_h));
                let mut solver = Solver::new(input(h), seed).unwrap();
                for _ in 0..1_000 {
                    if solver.report().converged {
                        break;
                    }
                    solver.advance();
                }
                assert!(solver.report().converged, "did not converge at h={h}");
                if (h - 7.0).abs() < 1e-8 {
                    result = Some((
                        solver.report().dimensionless_free_energy,
                        solver.density()[solver.density().len() / 2],
                    ));
                }
                previous = Some((solver.density().to_vec(), h));
            }
            result.expect("path includes h=7")
        }

        let outward = run_path(3.0, 0.2);
        let inward = run_path(8.0, -0.2);
        assert!((outward.0 - inward.0).abs() > 0.01);
        assert!((outward.1 - inward.1).abs() > 0.3);
    }

    #[test]
    fn profile_transfer_keeps_dimensions_and_finite_values() {
        let old = vec![0.1; 200];
        let new_z = vec![WALL_CUTOFF; 300];
        let mapped = transfer_profile(&old, 2.99, 3.99, &new_z, 0.035);
        assert_eq!(mapped.len(), new_z.len());
        assert!(mapped.iter().all(|value| value.is_finite()));
    }

    #[test]
    fn bulk_equation_returns_finite_state_at_reference_conditions() {
        let (mu, pressure) = bulk_state(0.035, 1.2);
        assert!(mu.is_finite());
        assert!(pressure.is_finite());
        assert!(pressure > 0.0);
    }

    #[test]
    fn barker_force_is_finite_for_a_converged_reference_profile() {
        let mut solver = Solver::new(input(3.0), None).unwrap();
        for _ in 0..1_000 {
            if solver.report().converged {
                break;
            }
            solver.advance();
        }
        assert!(solver.report().converged);
        assert!(solver.barker_force().is_finite());
    }

    #[test]
    fn barker_force_tracks_free_energy_slope_on_a_smooth_branch() {
        let mut previous: Option<(Vec<f64>, f64)> = None;
        let mut points = Vec::new();
        for step in 0..=15 {
            let h = 3.0 + 0.1 * step as f64;
            let seed = previous
                .as_ref()
                .map(|(profile, old_h)| (profile.as_slice(), *old_h));
            let mut solver = Solver::new(input(h), seed).unwrap();
            for _ in 0..1_000 {
                if solver.report().converged {
                    break;
                }
                solver.advance();
            }
            assert!(solver.report().converged, "did not converge at h={h}");
            points.push((
                h,
                solver.report().dimensionless_free_energy,
                solver.barker_force(),
            ));
            previous = Some((solver.density().to_vec(), h));
        }

        let squared_error: Vec<f64> = points
            .windows(2)
            .map(|pair| {
                let slope = -(pair[1].1 - pair[0].1) / (pair[1].0 - pair[0].0);
                let barker = 0.5 * (pair[0].2 + pair[1].2);
                (slope - barker).powi(2)
            })
            .collect();
        let rms = (squared_error.iter().sum::<f64>() / squared_error.len() as f64).sqrt();
        assert!(rms < 0.02, "force estimates differ by RMS {rms}");
    }
}
