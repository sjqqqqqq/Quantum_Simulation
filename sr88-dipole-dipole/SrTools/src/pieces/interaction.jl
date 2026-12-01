"""
    AbstractInteraction <: AbstractPiece

Two-body interaction that produces the conditional phase (dipole–dipole for this gate).

Required:
- `interaction_energy(int, levels::Tuple{Symbol,Symbol}, R₁, R₂)`: V(R₁ − R₂) when
  atom 1 is in `levels[1]` and atom 2 in `levels[2]`. Positive means repulsive.
- `interacting_levels(int)`: vector of level pairs for which the interaction is on.
"""
abstract type AbstractInteraction <: AbstractPiece end

interaction_energy(int::AbstractInteraction, levels::Tuple{Symbol,Symbol}, R₁, R₂) =
    notimplemented(:interaction_energy, int, levels, R₁, R₂)
interacting_levels(int::AbstractInteraction) = notimplemented(:interacting_levels, int)
