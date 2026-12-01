# Drawing the system at time t. Every piece defines how it is drawn (`draw!`), so
# `draw_scene` never needs to know which pieces exist. The plotting itself lives in the
# Makie extension (`ext/SrToolsMakieExt.jl`), loaded automatically by `using CairoMakie`
# (or GLMakie / WGLMakie) next to `using SrTools`.

"""
    SceneContext

What every piece is told when it draws itself at time `t`, independent of the layer:

- `positions[(site, level)]`: R_m(t) (classical) or ⟨R̂⟩ (quantum).
- `populations`: two-atom internal populations, e.g. `"01" => 0.5`.
- `densities[(site, level)]`: |χ(x)|² on `xs` for quantum reps, `nothing` for classical.
"""
struct SceneContext
    t::Float64
    input::Int
    positions::Dict{Tuple{Int,Symbol}, Float64}
    populations::Dict{String, Float64}
    densities::Union{Nothing, Dict{Tuple{Int,Symbol}, Vector{Float64}}}
    xs::Vector{Float64}
    protocol::GateProtocol
end

_scene_levels(p::GateProtocol, layer::Layer) = begin
    traps = [x for x in pieces(p) if x isa AbstractTrap]
    isempty(traps) ? levels(layer.internal) : unique(vcat(trap_levels.(traps)...))
end

"""
    scene_context(traj, t; input = 1, xs = nothing, npoints = 400)

Build the `SceneContext` for computational input `input ∈ 1:4` at the saved time
closest to `t`, using only the observer functions of the layer's motional rep.
"""
function scene_context(traj::Trajectory, t::Real; input::Int = 1, xs = nothing, npoints::Int = 400)
    i = argmin(abs.(traj.t .- t))
    layer, rep, p = traj.layer, traj.layer.motion, traj.protocol
    ψ = traj.states[input][i]
    lv = _scene_levels(p, layer)
    pos = Dict{Tuple{Int,Symbol},Float64}((s, m) => mean_position(rep, layer, p, ψ, traj.t[i], s, m)
                                          for s in 1:p.nsites for m in lv)
    if xs === nothing
        lo, hi = extrema(values(pos))
        pad = max(hi - lo, 1.0) * 0.5
        xs = range(lo - pad, hi + pad, length = npoints)
    end
    xs = collect(Float64, xs)
    dens = rep isa ClassicalBO ? nothing :
        Dict{Tuple{Int,Symbol},Vector{Float64}}((s, m) => motional_density(rep, layer, p, ψ, traj.t[i], s, m, xs)
                                                for s in 1:p.nsites for m in lv)
    pops = internal_populations(rep, layer, p, ψ, traj.t[i])
    return SceneContext(traj.t[i], input, pos, pops, dens, xs, p)
end

"""
    site_population(ctx, site, level)

Population of `site` being in `level`, summed over the other atom. Assumes level
labels are single characters, so a two-atom configuration is a 2-character string.
"""
function site_population(ctx::SceneContext, site::Int, level::Symbol)
    s = string(level)
    return sum((v for (k, v) in ctx.populations if string(k[site]) == s); init = 0.0)
end

"""
    draw!(ax, piece, ctx::SceneContext)

Draw `piece` into a Makie axis. Part of the `AbstractPiece` interface: every new piece
type should define it. Defaults (Makie extension): trap → potential curves per level,
laser → beam with opacity ∝ |Ω(t)|, interaction → arrows (apart = repulsive,
together = attractive), kinetic energy → nothing. Without a method a warning is shown.
"""
function draw! end

"Stacking order in a scene (lower is drawn first)."
zorder(::AbstractPiece) = 0
zorder(::AbstractLaser) = -10
zorder(::AbstractTrap) = 0
zorder(::AbstractInteraction) = 10

"""
    draw_scene(traj, t; input = :all) -> Figure

Snapshot of the system at time `t`: the atoms (drawn by the motional rep) plus every
piece's own `draw!`. `input = :all` gives a 2×2 grid over |00⟩, |01⟩, |10⟩, |11⟩.
Needs a Makie backend loaded.
"""
function draw_scene end

"`animate_scene(traj, filename; input = :all, fps = 30)`: `draw_scene` over all saved times."
function animate_scene end

"`plot_populations(traj or [trajs...])`: 2×2 panels, internal populations vs t per input, plus leakage."
function plot_populations end

"`plot_phases(traj or [trajs...])`: arg⟨ab|ψ_ab(t)⟩ per input and the running conditional phase φ_c(t)."
function plot_phases end

"`plot_motion(traj; input = 1)`: x–t picture of each branch (paths for classical, density heatmap for quantum)."
function plot_motion end

"`plot_map(result)`: heatmaps of |M_jk| and arg M_jk next to ideal CZ."
function plot_map end
