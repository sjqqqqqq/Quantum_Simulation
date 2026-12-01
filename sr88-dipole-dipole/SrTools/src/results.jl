"""
    Trajectory

Time evolution of the four computational inputs in one layer.
`states[k][i]` is the state (ket or density matrix) of input `k` at `t[i]`.
Plots read it only through the observer functions of `layer.motion`.
"""
struct Trajectory{L<:Layer}
    layer::L
    protocol::GateProtocol
    t::Vector{Float64}
    states::NTuple{4, Vector}
end

"""
    GateResult

The gate as seen on the computational space, the common output of every layer.

- `M`: 4×4 matrix M̂ = P̂ Û P̂ (`kind = :block`), or a 16×16 superoperator
  (`kind = :channel`, from noise or from tracing out motion).
- `readout`: `:project` (motional excitation counts as error) or `:trace_motion`.
"""
struct GateResult
    layer::Symbol
    M::Matrix{ComplexF64}
    kind::Symbol
    readout::Symbol
    diagnostics::Dict{Symbol, Any}
end

GateResult(M::AbstractMatrix; layer::Symbol = :unnamed, kind::Symbol = :block,
           readout::Symbol = :project, diagnostics = Dict{Symbol,Any}()) =
    GateResult(layer, Matrix{ComplexF64}(M), kind, readout, Dict{Symbol,Any}(diagnostics))

"""
    readout(traj; mode = :project) -> GateResult

`:project` builds M_jk = ⟨j|ψ_k(T)⟩ with the computational embedding, so any
population left in motional excited states or other internal levels is leakage.
`:trace_motion` (to be implemented per rep) traces out motion and returns a channel.
"""
function readout(traj::Trajectory; mode::Symbol = :project)
    rep, layer = traj.layer.motion, traj.layer
    if mode == :project
        M = ComplexF64[amplitude(rep, layer, traj.protocol, traj.states[k][end], traj.t[end], j) for j in 1:4, k in 1:4]
        return GateResult(M; layer = layer.name, kind = :block, readout = :project)
    elseif mode == :trace_motion
        notimplemented(:readout_trace_motion, rep, layer)
    else
        throw(ArgumentError("unknown readout mode $mode"))
    end
end

"""
    simulate(layer, protocol; mode = :project) -> (GateResult, Trajectory)
"""
function simulate(layer::Layer, protocol::GateProtocol; mode::Symbol = :project)
    traj = propagate(layer, protocol)
    return readout(traj; mode), traj
end
