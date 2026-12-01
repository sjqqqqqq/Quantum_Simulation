"""
    AbstractPiece

One physical ingredient of the gate (trap/transport, entangling laser, interaction,
kinetic energy). A piece holds parameters and time dependence only, no numerics.

Coefficients are written as functions of atom positions `R`, so the same code works
when `R` is a number (classical Born–Oppenheimer) or an operator (quantum motion).

Every piece must also say how it is drawn: see [`draw!`](@ref) and [`zorder`](@ref).
"""
abstract type AbstractPiece end

"""
    GateProtocol(pieces; nsites = 2, T, tsave = range(0, T, 201))

The physics of one gate: which pieces act (all simultaneously), on how many sites,
for how long. Every layer reads the same protocol, so comparisons are like for like.
"""
struct GateProtocol
    nsites::Int
    pieces::Vector{AbstractPiece}
    T::Float64
    tsave::Vector{Float64}
end

function GateProtocol(pieces::AbstractVector; nsites::Int = 2, T::Real,
                      tsave = range(0, T, length = 201))
    nsites == 2 || @warn "Only 2 sites are supported for now; nsites = $nsites"
    GateProtocol(nsites, collect(AbstractPiece, pieces), float(T), collect(Float64, tsave))
end

pieces(p::GateProtocol) = p.pieces
has_piece(p::GateProtocol, ::Type{P}) where {P<:AbstractPiece} = any(x -> x isa P, p.pieces)

"""
    without(protocol, PieceType...)

Copy of `protocol` with every piece of the given type(s) removed, e.g.
`without(p, AbstractLaser)` runs transport only.
"""
without(p::GateProtocol, Ts::Type{<:AbstractPiece}...) =
    GateProtocol(p.nsites, [x for x in p.pieces if !any(T -> x isa T, Ts)], p.T, p.tsave)

"""
    only_pieces(protocol, PieceType...)

Copy of `protocol` keeping only pieces of the given type(s), e.g.
`only_pieces(p, AbstractLaser, AbstractInteraction)` runs the laser with frozen atoms.
"""
only_pieces(p::GateProtocol, Ts::Type{<:AbstractPiece}...) =
    GateProtocol(p.nsites, [x for x in p.pieces if any(T -> x isa T, Ts)], p.T, p.tsave)
