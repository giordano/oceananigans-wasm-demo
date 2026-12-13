# Lock exchange: dense and light water released side by side, on a hydrostatic model.
module LockExchange

using Oceananigans
using WasmTarget: WasmTarget
using Main: relative_error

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

# Built natively and embedded in the module as constant data
const MODEL = lock_exchange()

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

const EXPORTS = [WasmTarget.Entry(advance, (Int32,)), WasmTarget.Entry(snapshot, ())]
const NCELLS = Nx * Nz

const NVERIFY = 5
const REFERENCE = let twin = lock_exchange()
    for _ in 1:NVERIFY
        time_step!(twin, Δt; callbacks=())
    end
    (b = copy(parent(twin.tracers.b)), u = copy(parent(twin.velocities.u)),
     w = copy(parent(twin.velocities.w)), η = copy(parent(twin.free_surface.displacement)))
end

function verify()
    advance(Int32(NVERIFY))
    return max(relative_error(MODEL.tracers.b, REFERENCE.b),
               relative_error(MODEL.velocities.u, REFERENCE.u),
               relative_error(MODEL.velocities.w, REFERENCE.w),
               relative_error(MODEL.free_surface.displacement, REFERENCE.η))
end

const PLACEHOLDERS = Pair{String, Any}["NX" => Nx, "NZ" => Nz, "LX" => Lx, "H" => H, "DB" => Δb, "DT" => Δt]

end # module LockExchange
