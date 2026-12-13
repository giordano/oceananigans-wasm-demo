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

# Largest difference from a reference array, relative to the reference's largest magnitude
function relative_error(field, reference)
    data = parent(field)
    err, mag = 0.0, 0.0
    for n in 1:length(reference)
        err = max(err, abs(data[n] - reference[n]))
        mag = max(mag, abs(reference[n]))
    end
    return err / mag
end

include(joinpath(HERE, "lock_exchange.jl"))
include(joinpath(HERE, "turbulence.jl"))
include(joinpath(HERE, "highlight.jl"))

# Wasm rounds each muladd twice, where native Julia fuses most of them; a miscompilation
# would differ at order one.
const TOLERANCE = 1e-9

rm(DIST; force=true, recursive=true)
mkpath(DIST)
const CONFIG = WasmTarget.Config(opt_level=:O3)

# Compiles `sim`'s exports into dist/<name>.wasm, checks a few steps of it in Binaryen's
# interpreter against the same steps in native Julia, and times the native step.
function build(sim, name)
    # WasmTarget's linear memory also works natively: catch exports that always throw
    cells = sim.snapshot()
    cells == sim.NCELLS || error("$name: snapshot wrote $cells cells, not $(sim.NCELLS)")

    wasm = joinpath(DIST, name * ".wasm")
    bytes = WasmTarget.compile(sim.EXPORTS; config=CONFIG)
    write(wasm, bytes)
    @info "Compiled $(wasm): $(length(bytes)) bytes"

    verify_wasm = joinpath(mktempdir(), "verify.wasm")
    write(verify_wasm, WasmTarget.compile([WasmTarget.Entry(sim.verify, ())]; config=CONFIG))
    out = read(`$(wasmopt()) --all-features --fuzz-exec-before $verify_wasm`, String)
    m = match(r"verify => (\S+)", out)
    m === nothing && error("$name: Binaryen did not run verify:\n$out")
    err = parse(Float64, m[1])
    err <= TOLERANCE || error("$name: Wasm differs from native Julia by $err relative to the fields' magnitude")
    @info "$name: Wasm matches native Julia after $(sim.NVERIFY) steps" relative_error = err

    # Mutates the model, so after compiling
    sim.advance(Int32(10))
    native_ms = (@elapsed sim.advance(Int32(100))) / 100 * 1000
    @info "$name: native time step" native_ms

    return Pair{String, Any}["NATIVE_MS" => round(native_ms; sigdigits=2), "WASM_KB" => round(Int, length(bytes) / 1000),
            "VERIFY_STEPS" => sim.NVERIFY, "VERIFY_ERR" => round(err; sigdigits=2), sim.PLACEHOLDERS...]
end

# ---- The page ----

page = read(joinpath(HERE, "index.html"), String)
for (sim, name, prefix) in ((LockExchange, "lock_exchange", "LE_"), (Turbulence, "turbulence", "TU_"))
    for (key, value) in build(sim, name)
        global page = replace(page, "{{$prefix$key}}" => string(value))
    end
end
page = highlight_julia_blocks(page)
occursin("{{", page) && error("index.html has a placeholder build.jl does not fill")
write(joinpath(DIST, "index.html"), page)
