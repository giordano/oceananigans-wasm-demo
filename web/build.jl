# Builds the web page into web/dist: julia +1.13 --project=web web/build.jl
using Oceananigans, KernelAbstractions, WasmTarget, Binaryen_jll

const KA = KernelAbstractions
const HERE = @__DIR__
const DIST = joinpath(HERE, "dist")

# ---- Wasm-only method overlays ----

# Wasm has no threads: run KernelAbstractions' CPU kernels serially in the module only.
WasmTarget.@wasm_overlay function KA.__run(obj, ndrange, iterspace, args, dynamic, static_threads)
    KA.__thread_run(1, length(iterspace), 0, obj, ndrange, iterspace, args, dynamic)
    return nothing
end

# Wasm has no fused multiply-add. WasmTarget computes muladd with Base's software fma, to
# match native Julia bit for bit, which makes the model about 9x slower. Compute it as an
# unfused multiply and add instead, as LLVM's WebAssembly backend does.
WasmTarget.@wasm_overlay Base.muladd(x::Float64, y::Float64, z::Float64) = x * y + z
WasmTarget.@wasm_overlay Base.muladd(x::Float32, y::Float32, z::Float32) = x * y + z

# ---- The model, built natively and embedded in the module as constant data ----

const Nx, Nz = 256, 64
const Lx, H = 2.0, 0.5
const Δb = 0.02  # buoyancy difference between the two fluids
const Δt = 0.004  # 0.006 blows up at t ≈ 20 s; 0.004 runs to t = 200 s

function lock_exchange()
    grid = RectilinearGrid(size=(Nx, Nz), x=(0, Lx), z=(-H, 0), topology=(Bounded, Flat, Bounded))
    model = HydrostaticFreeSurfaceModel(grid; tracers=:b, buoyancy=BuoyancyTracer(),
                                        free_surface=ExplicitFreeSurface(gravitational_acceleration=0.1),
                                        momentum_advection=WENO(), tracer_advection=WENO(),
                                        closure=ScalarDiffusivity(ν=2e-5, κ=2e-5))
    set!(model, b = (x, z) -> x < Lx / 2 ? -Δb / 2 : Δb / 2)
    return model
end

const MODEL = lock_exchange()

# ---- The demo module's exports ----

# `callbacks=()`: the default `[]` is a Vector{Any}, which is outside WasmTarget's subset.
function advance(n::Int32)
    for _ in 1:n
        time_step!(MODEL, Δt; callbacks=())
    end
    return MODEL.clock.time
end

# Writes b, and u and w interpolated to cell centres, to linear memory as three Float32
# arrays of Nx × Nz, x fastest, from the bottom up.
function snapshot()
    N = Int32(Nx * Nz)
    WasmTarget.linear_mem_ensure!(Int32(12) * N)
    b, u, w = MODEL.tracers.b, MODEL.velocities.u, MODEL.velocities.w
    n = Int32(0)
    @inbounds for k in 1:Nz, i in 1:Nx
        WasmTarget.linear_mem_store_f32!(Int32(4) * n, Float32(b[i, 1, k]))
        WasmTarget.linear_mem_store_f32!(Int32(4) * (n + N), Float32((u[i, 1, k] + u[i+1, 1, k]) / 2))
        WasmTarget.linear_mem_store_f32!(Int32(4) * (n + Int32(2) * N), Float32((w[i, 1, k] + w[i, 1, k+1]) / 2))
        n += Int32(1)
    end
    return n
end

# ---- The verification module: a few steps compared with native Julia ----

const NVERIFY = 5
# Wasm rounds each muladd twice, where native Julia fuses most of them; a miscompilation
# would differ at order one.
const TOLERANCE = 1e-9

const REFERENCE = let twin = lock_exchange()
    for _ in 1:NVERIFY
        time_step!(twin, Δt; callbacks=())
    end
    (b = copy(parent(twin.tracers.b)), u = copy(parent(twin.velocities.u)),
     w = copy(parent(twin.velocities.w)), η = copy(parent(twin.free_surface.displacement)))
end

# Largest difference from the reference, relative to the reference's largest magnitude
function relative_error(field, reference)
    data = parent(field)
    err, mag = 0.0, 0.0
    for n in 1:length(reference)
        err = max(err, abs(data[n] - reference[n]))
        mag = max(mag, abs(reference[n]))
    end
    return err / mag
end

function verify()
    advance(Int32(NVERIFY))
    return max(relative_error(MODEL.tracers.b, REFERENCE.b),
               relative_error(MODEL.velocities.u, REFERENCE.u),
               relative_error(MODEL.velocities.w, REFERENCE.w),
               relative_error(MODEL.free_surface.displacement, REFERENCE.η))
end

# ---- Compile ----

# WasmTarget's linear memory also works natively: catch exports that always throw
snapshot() == Nx * Nz || error("snapshot wrote $(snapshot()) cells, not $(Nx * Nz)")

rm(DIST; force=true, recursive=true)
mkpath(DIST)
config = WasmTarget.Config(opt_level=:O3)

wasm = joinpath(DIST, "model.wasm")
bytes = WasmTarget.compile([WasmTarget.Entry(advance, (Int32,)), WasmTarget.Entry(snapshot, ())]; config)
write(wasm, bytes)
@info "Compiled $(wasm): $(length(bytes)) bytes"

verify_wasm = joinpath(mktempdir(), "verify.wasm")
write(verify_wasm, WasmTarget.compile([WasmTarget.Entry(verify, ())]; config))

# ---- Check the module against native Julia ----

out = read(`$(wasmopt()) --all-features --fuzz-exec-before $verify_wasm`, String)
m = match(r"verify => (\S+)", out)
m === nothing && error("Binaryen did not run verify:\n$out")
err = parse(Float64, m[1])
err <= TOLERANCE || error("Wasm differs from native Julia by $err relative to the fields' magnitude")
@info "Wasm matches native Julia after $NVERIFY steps" relative_error = err

# ---- Native timing for the page (mutates MODEL, so after compiling) ----

advance(Int32(10))
native_ms = (@elapsed advance(Int32(100))) / 100 * 1000
@info "Native time step" native_ms

page = read(joinpath(HERE, "index.html"), String)
page = replace(page, "{{NATIVE_MS}}" => string(round(native_ms; sigdigits=2)),
                     "{{WASM_KB}}" => string(round(Int, length(bytes) / 1000)),
                     "{{NX}}" => string(Nx), "{{NZ}}" => string(Nz),
                     "{{LX}}" => string(Lx), "{{H}}" => string(H),
                     "{{DB}}" => string(Δb), "{{DT}}" => string(Δt),
                     "{{VERIFY_STEPS}}" => string(NVERIFY), "{{VERIFY_ERR}}" => string(round(err; sigdigits=2)))
occursin("{{", page) && error("index.html has a placeholder build.jl does not fill")
write(joinpath(DIST, "index.html"), page)
