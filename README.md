# Oceananigans in WebAssembly

Two 2D simulations with [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) that run in the browser, each in its own tab.
[WasmTarget.jl](https://github.com/GroupTherapyOrg/WasmTarget.jl) compiles Oceananigans' `time_step!` to WasmGC modules.
No Julia runtime runs in the browser.

Each model is built in ordinary Julia and embedded in its module as constant data.
Each module exports two functions:

- `advance(n)` runs `n` time steps and returns the model time;
- `snapshot()` writes the fields the page draws into the module's linear memory as `Float32`.

## Gravity currents (`web/lock_exchange.jl`)

A lock exchange: a `HydrostaticFreeSurfaceModel` on a 256 × 64 grid with:

- `BuoyancyTracer`;
- WENO advection;
- `ScalarDiffusivity`;
- an `ExplicitFreeSurface`;
- quasi-Adams–Bashforth 2 with Δt = 0.004 s. At 0.006 s it blows up after about 20 s of simulated time; at 0.004 s it runs to 200 s.

The page draws buoyancy, shear ∂u/∂z or speed, together with particles that follow the model's velocity.
It plots the positions of the two fronts against the theoretical speed ½√(g′H).

## 2D turbulence (`web/turbulence.jl`)

Oceananigans' `two_dimensional_turbulence.jl` example: a `NonhydrostaticModel` on a 128 × 128 doubly periodic grid, with:

- `UpwindBiased(order=5)` advection;
- `ScalarDiffusivity(ν=1e-5)`;
- random initial velocities;
- Runge–Kutta 3 with Δt = 0.1. It runs to t = 500 natively.

The page draws vorticity or speed, with particles.
It plots energy and enstrophy on a log scale from t = 50, after the grid-scale noise of the random start has been damped.
From there to t = 700, energy falls by about 10% while enstrophy falls by more than 90%.

## Build

```sh
julia +1.13 --project=web -e 'using Pkg; Pkg.instantiate()'
julia +1.13 --project=web web/build.jl
```

This writes `web/dist/index.html`, `web/dist/lock_exchange.wasm` and `web/dist/turbulence.wasm`.
Serve `web/dist` over HTTP, for example with `python3 -m http.server -d web/dist`, and open it in Chrome or Edge 119+, Firefox 120+ or Safari 18.2+.
Add `#turbulence` to the URL to open the turbulence tab.

The build fails unless Wasm matches native Julia.
For each simulation, a separate module runs 5 steps in Binaryen's interpreter and compares the prognostic fields with a native run.
Each field's largest difference, relative to that field's largest value, must stay below 10⁻⁹.
The results aren't bit-identical because Wasm rounds each `muladd` twice (see below).

## Deployment

`.github/workflows/pages.yml` builds the page on every push and pull request.
It deploys to GitHub Pages from `main`.
In the repository settings, under Pages, set the source to "GitHub Actions".

## What it takes

- KernelAbstractions' CPU backend starts kernels with `Threads.@spawn`, which WasmGC lacks.
  A `WasmTarget.@wasm_overlay` of `KernelAbstractions.__run` runs them serially, only inside the module.
- `time_step!` is called with `callbacks=()`.
  The default `[]` is a `Vector{Any}`, which WasmTarget rejects.
- Wasm has no fused multiply-add instruction.
  WasmTarget computes `muladd` with Base's software `fma`, so that results match native Julia bit for bit, but 83% of the time went there.
  An overlay computes `muladd` as an unfused multiply and add instead, like LLVM's WebAssembly backend.
  That makes a step 9× faster, and Wasm then runs at about 5× native speed in Chrome.
- The nonhydrostatic pressure solver, `FFTBasedPoissonSolver`, executes FFTW plans through `ccall`, and the plans hold host pointers that can't be embedded.
  `turbulence.jl` builds the solver without plans and adds a `solve!` method for it that runs a radix-2 FFT written in Julia.
  The same method runs natively, where it agrees with FFTW to 10⁻¹⁵.
  The FFT works on separate real and imaginary `Float64` arrays: in WasmGC each `ComplexF64` is a heap-allocated struct, and with them a whole step was 2.2× slower.
  WasmTarget's own FFTL extension can't be used here: FFTL requires KernelAbstractions 0.10, while Oceananigans 0.119 uses 0.9.
  Its overlays also only replace plan creation inside the module, while these plans are created natively.
- The implicit free surfaces don't compile yet.
  The FFT solver needs FFTW, as above.
  The conjugate-gradient solver splats arguments dynamically and reduces through `GPUArraysCore.@allowscalar`.
- Split Runge–Kutta 3 passes WasmTarget's type check, but the model can't be embedded.
  Its halo filling deduplicates fields with `objectid`.
  WasmTarget then gives every constant mutable object an identity from its memory address, and rejects one whose address is below 2³¹.
