"""
    Layer(internal, motion; env = Closed(), options = Dict(), name)

One level of approximation: a choice of internal levels, motional representation and
environment, plus optional per-piece approximations (`options[PieceType]`).
"""
struct Layer{I<:InternalModel, M<:MotionalRep, E<:Environment}
    internal::I
    motion::M
    env::E
    options::Dict{Type, Any}
    name::Symbol
end

Layer(internal::InternalModel, motion::MotionalRep; env::Environment = Closed(),
      options = Dict{Type,Any}(), name::Symbol = Symbol(nameof(typeof(motion)))) =
    Layer(internal, motion, env, Dict{Type,Any}(options), name)

Base.show(io::IO, l::Layer) =
    print(io, "Layer(", l.name, ": ", nameof(typeof(l.internal)), " × ",
          nameof(typeof(l.motion)), " × ", nameof(typeof(l.env)), ")")

# ---- what each (internal, motion) combination must implement ----

"""
    hilbert_space(layer, protocol)

Description of the layer's Hilbert space (dimensions and labels). Its form is up to
the motional rep; observers and `represent` must agree on it.
"""
hilbert_space(layer::Layer, protocol::GateProtocol) =
    notimplemented(:hilbert_space, layer.internal, layer.motion, protocol)

"""
    represent(layer, protocol, piece, t)

Operator of `piece` at time `t` in the layer's Hilbert space. Dispatch on
`(layer.motion, piece)`; the piece's own functions are evaluated on
`position(layer.motion, ...)`, which is a number or an operator.
"""
represent(layer::Layer, protocol::GateProtocol, piece::AbstractPiece, t) =
    notimplemented(:represent, layer.motion, piece, t)

"""
    hamiltonian(layer, protocol, t)

Ĥ(t) = Σ over pieces of `represent(layer, protocol, piece, t)`. All pieces act at the
same time, so they are summed and propagated together.
"""
hamiltonian(layer::Layer, protocol::GateProtocol, t) =
    sum(represent(layer, protocol, p, t) for p in pieces(protocol))

"""
    computational_embedding(layer, protocol, k)

State in the layer's space for computational input `k ∈ 1:4` (|00⟩, |01⟩, |10⟩, |11⟩):
just |ab⟩ for `ClassicalBO`, |ab⟩ ⊗ |χ_ab(0)⟩ for the quantum reps.
"""
computational_embedding(layer::Layer, protocol::GateProtocol, k::Int) =
    notimplemented(:computational_embedding, layer.motion, protocol, k)

"""
    propagate(layer, protocol) -> Trajectory

Evolve all four computational inputs through the gate and store them at
`protocol.tsave`. Layers may override this (e.g. split-operator for `QuantumGrid`).
"""
propagate(layer::Layer, protocol::GateProtocol) =
    notimplemented(:propagate, layer.motion, layer.env, protocol)
