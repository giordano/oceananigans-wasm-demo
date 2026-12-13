# Oceananigans in WebAssembly

A 2D lock-exchange simulation with [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) that runs in the browser.
[WasmTarget.jl](https://github.com/GroupTherapyOrg/WasmTarget.jl) compiles Oceananigans' `time_step!` to a WasmGC module.
No Julia runtime runs in the browser.

The model is a `HydrostaticFreeSurfaceModel` on a 128 × 32 grid with:

- `BuoyancyTracer`;
- WENO advection;
- `ScalarDiffusivity`;
- an `ExplicitFreeSurface`.

It is built in ordinary Julia and embedded in the module as constant data.
The module exports `step_n(n)`, which runs `n` time steps and returns the model time, and `b_at(i, k)`, which reads the buoyancy.

## Build

```sh
julia +1.13 --project=web -e 'using Pkg; Pkg.instantiate()'
julia +1.13 --project=web web/build.jl
```

This writes `web/dist/index.html` and `web/dist/model.wasm`.
Serve `web/dist` over HTTP, for example with `python3 -m http.server -d web/dist`, and open it in Chrome or Edge 119+, Firefox 120+ or Safari 18.2+.

The build fails unless Wasm matches native Julia.
It runs 20 steps of the module in Binaryen's interpreter and 20 in native Julia, then compares a bitwise fingerprint of u, v, b and η, halos included.

## Deployment

`.github/workflows/pages.yml` builds the page on every push and pull request.
It deploys to GitHub Pages from `main`.
In the repository settings, under Pages, set the source to "GitHub Actions".

## What it takes

- KernelAbstractions' CPU backend starts kernels with `Threads.@spawn`, which WasmGC lacks.
  A `WasmTarget.@wasm_overlay` of `KernelAbstractions.__run` runs them serially, only inside the module.
- `time_step!` is called with `callbacks=()`.
  The default `[]` is a `Vector{Any}`, which WasmTarget rejects.
- The implicit free surfaces don't compile yet.
  The FFT solver executes FFTW plans through `ccall`.
  The conjugate-gradient solver splats arguments dynamically and reduces through `GPUArraysCore.@allowscalar`.
