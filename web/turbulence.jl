# Decaying two-dimensional turbulence, as in Oceananigans' two_dimensional_turbulence.jl
# example, on a nonhydrostatic model.
module Turbulence

using Oceananigans
using Oceananigans.Solvers: Solvers, FFTBasedPoissonSolver
using Random: Random
using WasmTarget: WasmTarget
using Main: relative_error

const N = 128
const L = 2π
const Δt = 0.1  # RK3; runs to t = 500 natively

# ---- Pressure solve without FFTW ----

# FFTW executes its plans through ccall and stores them as host pointers, neither of which a
# Wasm module can hold. The model's FFTBasedPoissonSolver is built without plans, and this
# method transforms with a radix-2 FFT in Julia instead, natively and in Wasm alike. The FFTs
# work on separate real and imaginary arrays: in WasmGC each ComplexF64 is a heap-allocated
# struct, which makes complex arithmetic slow.

const COS = [cospi(2 * k / N) for k in 0:N÷2-1]
const SIN = [-sinpi(2 * k / N) for k in 0:N÷2-1]
const BITREV = Int32[bitreverse(UInt32(i)) >> (32 - trailing_zeros(N)) + 1 for i in 0:N-1]
const RE, IM = zeros(N, N), zeros(N, N)
const RE′, IM′ = zeros(N, N), zeros(N, N)

# FFTs along the second dimension of the N × N matrix (R, I), over all rows at once
function fft_columns!(R, I, inverse)
    @inbounds for j in 1:N
        jr = Int(BITREV[j])
        if jr > j
            for i in 1:N
                R[i, j], R[i, jr] = R[i, jr], R[i, j]
                I[i, j], I[i, jr] = I[i, jr], I[i, j]
            end
        end
    end
    half = 1
    @inbounds while half < N
        step = N ÷ (2half)
        for s in 1:2half:N, k in 0:half-1
            c = COS[k*step+1]
            d = inverse ? -SIN[k*step+1] : SIN[k*step+1]
            ja, jb = s + k, s + k + half
            @simd for i in 1:N
                xr, xi = R[i, ja], I[i, ja]
                yr = c * R[i, jb] - d * I[i, jb]
                yi = c * I[i, jb] + d * R[i, jb]
                R[i, ja], I[i, ja] = xr + yr, xi + yi
                R[i, jb], I[i, jb] = xr - yr, xi - yi
            end
        end
        half <<= 1
    end
    return nothing
end

function transpose_into!(B, A)
    @inbounds for j in 1:N, i in 1:N
        B[j, i] = A[i, j]
    end
    return nothing
end

# 2D FFT of (RE, IM), unnormalised in both directions
function fft2!(inverse)
    fft_columns!(RE, IM, inverse)
    transpose_into!(RE′, RE)
    transpose_into!(IM′, IM)
    fft_columns!(RE′, IM′, inverse)
    transpose_into!(RE, RE′)
    transpose_into!(IM, IM′)
    return nothing
end

const PlanlessSolver = FFTBasedPoissonSolver{<:Any, <:Any, <:Any, <:Any, Nothing}

function Solvers.solve!(ϕ, solver::PlanlessSolver, b, m)
    λx, λy, λz = solver.eigenvalues
    @inbounds for j in 1:N, i in 1:N
        RE[i, j] = real(b[i, j, 1])
        IM[i, j] = imag(b[i, j, 1])
    end
    fft2!(false)
    @inbounds for j in 1:N, i in 1:N
        d = λx[i] + λy[j] + λz[1] - m
        f = ifelse(d == 0, zero(d), -1 / (d * N^2))
        RE[i, j] *= f
        IM[i, j] *= f
    end
    fft2!(true)
    @inbounds for j in 1:N, i in 1:N
        ϕ[i, j, 1] = RE[i, j]
    end
    return ϕ
end

# ---- The model ----

function turbulence()
    Random.seed!(404)
    grid = RectilinearGrid(size=(N, N), extent=(L, L), topology=(Periodic, Periodic, Flat))
    s = FFTBasedPoissonSolver(grid)
    solver = FFTBasedPoissonSolver(s.grid, s.eigenvalues, s.storage, s.buffer, nothing)
    model = NonhydrostaticModel(grid; advection=UpwindBiased(order=5),
                                closure=ScalarDiffusivity(ν=1e-5), pressure_solver=solver)
    uᵢ = rand(size(model.velocities.u)...)
    vᵢ = rand(size(model.velocities.v)...)
    set!(model, u=uᵢ .- sum(uᵢ) / length(uᵢ), v=vᵢ .- sum(vᵢ) / length(vᵢ))
    return model
end

const MODEL = turbulence()

function advance(n::Int32)
    for _ in 1:n
        time_step!(MODEL, Δt; callbacks=())
    end
    return MODEL.clock.time
end

# Writes the vorticity ∂v/∂x - ∂u/∂y at cell corners, then u and v interpolated to cell
# centres, to linear memory as three Float32 arrays of N × N, x fastest.
function snapshot()
    WasmTarget.linear_mem_ensure!(Int32(12 * N * N))
    u, v = MODEL.velocities.u, MODEL.velocities.v
    Δ = L / N
    n, M = Int32(0), Int32(N * N)
    @inbounds for j in 1:N, i in 1:N
        ζ = (v[i, j, 1] - v[i-1, j, 1] - u[i, j, 1] + u[i, j-1, 1]) / Δ
        WasmTarget.linear_mem_store_f32!(Int32(4) * n, Float32(ζ))
        WasmTarget.linear_mem_store_f32!(Int32(4) * (n + M), Float32((u[i, j, 1] + u[i+1, j, 1]) / 2))
        WasmTarget.linear_mem_store_f32!(Int32(4) * (n + Int32(2) * M), Float32((v[i, j, 1] + v[i, j+1, 1]) / 2))
        n += Int32(1)
    end
    return n
end

const EXPORTS = [WasmTarget.Entry(advance, (Int32,)), WasmTarget.Entry(snapshot, ())]
const NCELLS = N * N

const NVERIFY = 5
const REFERENCE = let twin = turbulence()
    for _ in 1:NVERIFY
        time_step!(twin, Δt; callbacks=())
    end
    (u = copy(parent(twin.velocities.u)), v = copy(parent(twin.velocities.v)),
     p = copy(parent(twin.pressures.pNHS)))
end

function verify()
    advance(Int32(NVERIFY))
    return max(relative_error(MODEL.velocities.u, REFERENCE.u),
               relative_error(MODEL.velocities.v, REFERENCE.v),
               relative_error(MODEL.pressures.pNHS, REFERENCE.p))
end

const PLACEHOLDERS = Pair{String, Any}["N" => N, "DT" => Δt]

end # module Turbulence
