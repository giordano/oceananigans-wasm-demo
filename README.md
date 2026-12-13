# Oceananigans in WebAssembly

A 2D lock-exchange simulation with [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) that runs in the browser.
[WasmTarget.jl](https://github.com/GroupTherapyOrg/WasmTarget.jl) compiles Oceananigans' `time_step!` to a WasmGC module.
No Julia runtime runs in the browser.

The model is a `HydrostaticFreeSurfaceModel` on a 256 × 64 grid with:

- `BuoyancyTracer`;
- WENO advection;
- `ScalarDiffusivity`;
- an `ExplicitFreeSurface`;
- quasi-Adams–Bashforth 2 with Δt = 0.004 s. At 0.006 s it blows up after about 20 s of simulated time; at 0.004 s it runs to 200 s.

It is built in ordinary Julia and embedded in the module as constant data.
The module exports two functions:

- `advance(n)` runs `n` time steps and returns the model time;
- `snapshot()` writes b, and u and w at cell centres, into the module's linear memory as `Float32`.

The page draws buoyancy, shear ∂u/∂z or speed, together with particles that follow the model's velocity.
It plots the positions of the two fronts against the theoretical speed ½√(g′H).

## Build

```sh
julia +1.13 --project=web -e 'using Pkg; Pkg.instantiate()'
julia +1.13 --project=web web/build.jl
```

This writes `web/dist/index.html` and `web/dist/model.wasm`.
Serve `web/dist` over HTTP, for example with `python3 -m http.server -d web/dist`, and open it in Chrome or Edge 119+, Firefox 120+ or Safari 18.2+.

The build fails unless Wasm matches native Julia.
A second module runs 5 steps in Binaryen's interpreter and compares b, u, w and η with a native run.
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
- The implicit free surfaces don't compile yet.
  The FFT solver executes FFTW plans through `ccall`.
  The conjugate-gradient solver splats arguments dynamically and reduces through `GPUArraysCore.@allowscalar`.
- Split Runge–Kutta 3 passes WasmTarget's type check, but the model can't be embedded.
  Its halo filling deduplicates fields with `objectid`.
  WasmTarget then gives every constant mutable object an identity from its memory address, and rejects one whose address is below 2³¹.
