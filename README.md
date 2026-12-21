# Colloid GvdW Lab

A student-facing eframe application that solves a planar generalized van der
Waals model in the browser. The model follows B. C. Freasier and S. Nordholm,
“A generalized van der Waals model for solvation forces between solute
particles in a colloidal suspension,” *J. Chem. Phys.* 79, 4431 (1983).

## Student experiments

- Run a separation sweep from a uniform bulk profile at the chosen start
  separation. Each later separation uses the preceding converged profile.
- Reverse the sweep by choosing a larger start separation than end separation.
- Change reduced temperature, bulk density, and Picard mixing (the fraction of
  the old profile retained each iteration). Grid spacing is fixed at
  `Δz = 0.01 σ₂₂`.
- Keep multiple free-energy and adsorption curves overlaid for the current page
  session. Use the reference sweep button for `T*=1.2`, `ρ*=0.035`.
- Use slow mode to inspect each Picard update at a single separation, starting
  from either a uniform profile or the latest saved sweep profile.

The solver reports the branch reached from the selected seed. When branches
overlap in separation, a higher free energy identifies a metastable branch
relative to a lower branch found at those conditions; the calculation does not
claim to enumerate every possible solution.

## Build and run

Install Rust with the `wasm32-unknown-unknown` target and install Trunk, then:

```sh
trunk serve
```

Open `http://127.0.0.1:8080`. A production static site can be built with:

```sh
trunk build --release
```

Solver unit tests are in `src/physics.rs` and can be run with `cargo test`.

