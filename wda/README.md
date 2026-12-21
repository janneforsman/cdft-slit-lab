# Colloid GvdW Lab — WDA

This is a separate WebAssembly app for the weighted density approximation
(WDA). It retains the sweep, metastable branch, solvation-force, and slow-mode
exploration from the main app, and plots the fine-grained density `ρ(z)` beside
the weighted coarse-grained density `ρ̄(z)`.
The fine-grained density can rise above 1; only the coarse weighted packing
density is constrained below 1.

The WDA uses the article's planar reduction of the spherical average,
`ρ̄(z) = 3/4 ∫[1 − (z − z′)²] ρ(z′) dz′` for `|z − z′| ≤ 1`. The excluded-volume
term uses `ρ̄`; the ideal entropy and particle count use `ρ`. Varying the
functional also gives a nonlocal convolution in the density update.

## Build and run

From this directory:

```sh
CARGO_NET_OFFLINE=true trunk serve
```

Trunk serves the app at `http://127.0.0.1:8081`. For a release bundle, run:

```sh
CARGO_NET_OFFLINE=true trunk build --release
```

The generated site is in `dist/`.
