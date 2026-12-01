# A toy model, NOT the Sr physics: it only shows how concrete pieces plug into the
# interfaces. Atom 1's |1⟩ well and atom 2's |0⟩ well move towards each other and back,
# and a 1/r³ interaction acts only in the configuration |10⟩.
using SrTools

const L0, L1 = Symbol("0"), Symbol("1")

struct ToyTrap <: AbstractTrap
    V0::Float64       # depth
    shift::Float64    # max displacement of the moving wells
    T::Float64
end
_d(tr::ToyTrap, t) = tr.shift * sin(π * t / tr.T)
function SrTools.minima(tr::ToyTrap, m::Symbol, site::Int, t)
    site == 1 && m == L1 && return 1.0 + _d(tr, t)
    site == 2 && m == L0 && return 2.0 - _d(tr, t)
    return float(site)
end
# sinusoidal lattice per level, wells at the minima of each site
function SrTools.potential(tr::ToyTrap, m::Symbol, R, t)
    c = minima(tr, m, round(Int, clamp(R, 1, 2)), t)
    return -tr.V0 * cos(π * (R - c))^2
end

struct ToyDD <: AbstractInteraction
    C3::Float64
end
SrTools.interacting_levels(::ToyDD) = [(L1, L0)]
SrTools.interaction_energy(dd::ToyDD, ::Tuple{Symbol,Symbol}, R1, R2) = dd.C3 / abs(R2 - R1)^3

toy_protocol(; C3 = 0.05, T = 10.0, shift = 0.35) =
    GateProtocol([ToyTrap(1.0, shift, T), ToyDD(C3), KineticEnergy(1.0)]; T,
                 tsave = range(0, T, length = 101))
