# Builds the web page into web/dist: julia +1.13 --project=web web/build.jl
using Oceananigans, KernelAbstractions, WasmTarget, Binaryen_jll

const KA = KernelAbstractions
const HERE = @__DIR__
const DIST = joinpath(HERE, "dist")

# Wasm has no threads: run KernelAbstractions' CPU kernels serially in the module only.
WasmTarget.@wasm_overlay function KA.__run(obj, ndrange, iterspace, args, dynamic, static_threads)
    KA.__thread_run(1, length(iterspace), 0, obj, ndrange, iterspace, args, dynamic)
    return nothing
end

# ---- The model, built natively and embedded in the module as constant data ----

const Nx, Nz = 128, 32
const Δt = 0.02

grid = RectilinearGrid(size=(Nx, Nz), x=(0, 2), z=(-0.5, 0), topology=(Bounded, Flat, Bounded))
const MODEL = HydrostaticFreeSurfaceModel(grid; tracers=:b, buoyancy=BuoyancyTracer(),
                                          free_surface=ExplicitFreeSurface(gravitational_acceleration=0.1),
                                          momentum_advection=WENO(), tracer_advection=WENO(),
                                          closure=ScalarDiffusivity(ν=1e-4, κ=1e-4))
set!(MODEL, b = (x, z) -> x < 1 ? -0.01 : 0.01)

# ---- The module's exports ----

# `callbacks=()`: the default `[]` is a Vector{Any}, which is outside WasmTarget's subset.
function step_n(n::Int32)
    for _ in 1:n
        time_step!(MODEL, Δt; callbacks=())
    end
    return MODEL.clock.time
end

b_at(i::Int32, k::Int32) = @inbounds MODEL.tracers.b[i, 1, k]

# Bitwise fingerprint of a field's parent array, halos included
function fingerprint(h, f)
    for (n, x) in enumerate(parent(f))
        h = xor(h, reinterpret(UInt64, x) * UInt64(n))
    end
    return h
end

function verify()
    step_n(Int32(20))
    h = fingerprint(UInt64(0), MODEL.velocities.u)
    h = fingerprint(h, MODEL.velocities.v)
    h = fingerprint(h, MODEL.tracers.b)
    h = fingerprint(h, MODEL.free_surface.displacement)
    return reinterpret(Int64, h)
end

rm(DIST; force=true, recursive=true)
mkpath(DIST)
wasm = joinpath(DIST, "model.wasm")
bytes = WasmTarget.compile([WasmTarget.Entry(step_n, (Int32,)),
                            WasmTarget.Entry(b_at, (Int32, Int32)),
                            WasmTarget.Entry(verify, ())])
write(wasm, bytes)
@info "Compiled $(wasm): $(length(bytes)) bytes"

# ---- Check the module against native Julia ----

# Binaryen's interpreter calls each export with zero arguments, so step_n takes no step
# before verify runs from the initial state.
out = read(`$(wasmopt()) --all-features --fuzz-exec-before $wasm`, String)
m = match(r"verify => (-?\d+)", out)
m === nothing && error("Binaryen did not run verify:\n$out")
wasm_hash = parse(Int64, m[1])
native_hash = verify()  # mutates MODEL, so it runs after compiling
wasm_hash == native_hash || error("Wasm fingerprint $wasm_hash differs from native $native_hash")
@info "Wasm and native fields are bitwise identical after 20 steps" native_hash

# ---- Native timing for the page ----

step_n(Int32(10))
native_ms = (@elapsed step_n(Int32(200))) / 200 * 1000
@info "Native time step" native_ms

page = read(joinpath(HERE, "index.html"), String)
page = replace(page, "{{NATIVE_MS}}" => string(round(native_ms; sigdigits=2)),
                     "{{WASM_KB}}" => string(round(Int, length(bytes) / 1000)))
occursin("{{", page) && error("index.html has a placeholder build.jl does not fill")
write(joinpath(DIST, "index.html"), page)
