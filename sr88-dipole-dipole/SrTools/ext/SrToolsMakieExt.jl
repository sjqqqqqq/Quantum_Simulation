module SrToolsMakieExt

# Plotting for SrTools. Loaded automatically when a Makie backend (CairoMakie, GLMakie,
# WGLMakie) is loaded together with SrTools. Everything here reads a Trajectory through
# the observer interface only, so it works for every layer and every Hamiltonian.

using SrTools
using SrTools: site_population, _scene_levels
using Makie
using LinearAlgebra

const COLORS = Makie.wong_colors()
_color(i) = COLORS[mod1(i, length(COLORS))]

# Scene layout (schematic, arbitrary units on y):
#   y ∈ [0, 1]  trap potentials, normalised
#   y ≈ 0.08    atoms (dots or wavepackets)
#   y ≈ 1.25    interaction arrows
const Y_ATOM = 0.08
const Y_ARROW = 1.25

# ---------------------------------------------------------------- pieces draw themselves

function SrTools.draw!(ax, piece::AbstractPiece, ctx::SceneContext)
    @warn "no draw! method for $(typeof(piece)); it is left out of the scene" maxlog = 1
end

SrTools.draw!(ax, ::KineticEnergy, ctx::SceneContext) = nothing

"Trap: potential V_m(x, t) for each level as a curve (sinusoidal for lin-θ-lin), minima marked."
function SrTools.draw!(ax, trap::AbstractTrap, ctx::SceneContext)
    xs = ctx.xs
    curves = [[real(potential(trap, m, x, ctx.t)) for x in xs] for m in trap_levels(trap)]
    lo = minimum(minimum.(curves)); hi = maximum(maximum.(curves))
    scale = hi > lo ? hi - lo : 1.0
    for (i, (m, V)) in enumerate(zip(trap_levels(trap), curves))
        lines!(ax, xs, (V .- lo) ./ scale; color = _color(i), linewidth = 2,
               label = "V_$(m)")
        for s in 1:ctx.protocol.nsites
            x0 = minima(trap, m, s, ctx.t)
            vlines!(ax, [x0]; color = (_color(i), 0.25), linestyle = :dash)
        end
    end
end

"Laser: a beam across the atoms, opacity ∝ |Ω₀(t)|/max|Ω₀|, arrow along k, Δ in the label."
function SrTools.draw!(ax, laser::AbstractLaser, ctx::SceneContext)
    Ωmax = maximum(abs(rabi(laser, t)) for t in ctx.protocol.tsave)
    a = Ωmax > 0 ? abs(rabi(laser, ctx.t)) / Ωmax : 0.0
    a > 1e-3 || return nothing
    xs = ctx.xs
    band!(ax, xs, fill(0.0, length(xs)), fill(1.0, length(xs)); color = (:purple, 0.25a))
    k = wavevector(laser)
    if k != 0
        x0 = xs[1] + 0.05 * (xs[end] - xs[1]); dx = 0.1 * (xs[end] - xs[1]) * sign(k)
        arrows!(ax, [x0], [0.9], [dx], [0.0]; color = (:purple, max(a, 0.3)))
    end
    text!(ax, xs[1], 1.02; text = "Ω/Ωmax = $(round(a, digits = 2)), Δ = $(round(detuning(laser, ctx.t), sigdigits = 3))",
          fontsize = 10, color = :purple)
end

"Interaction: arrows on each atom, apart for repulsion (V > 0), together for attraction."
function SrTools.draw!(ax, int::AbstractInteraction, ctx::SceneContext)
    for (a, b) in interacting_levels(int)
        p = get(ctx.populations, string(a, b), 0.0)
        p > 1e-3 || continue
        R1 = ctx.positions[(1, a)]; R2 = ctx.positions[(2, b)]
        V = real(interaction_energy(int, (a, b), R1, R2))
        d = sign(R2 - R1) * 0.15 * abs(R2 - R1 + eps())
        outward = V > 0
        u1 = outward ? -d : d
        arrows!(ax, [R1, R2], [Y_ARROW, Y_ARROW], [u1, -u1], [0.0, 0.0];
                color = (:red, p), linewidth = 1 + 3p)
        text!(ax, (R1 + R2) / 2, Y_ARROW + 0.08; text = "V_dd = $(round(V, sigdigits = 3))",
              align = (:center, :bottom), fontsize = 10, color = (:red, max(p, 0.3)))
    end
end

# ---------------------------------------------------------------- atoms (drawn by the rep)

function _draw_atoms!(ax, ctx::SceneContext, lv)
    for (i, m) in enumerate(lv), s in 1:ctx.protocol.nsites
        p = site_population(ctx, s, m)
        p > 1e-3 || continue
        if ctx.densities === nothing
            scatter!(ax, [ctx.positions[(s, m)]], [Y_ATOM]; color = (_color(i), p),
                     markersize = 10 + 14p, strokewidth = 1, strokecolor = _color(i))
        else
            ρ = ctx.densities[(s, m)]
            mx = maximum(ρ); mx > 0 || continue
            band!(ax, ctx.xs, fill(0.0, length(ρ)), 0.3 .* p .* ρ ./ mx; color = (_color(i), 0.5))
        end
    end
end

function _draw_scene!(ax, traj::Trajectory, t, input)
    ctx = scene_context(traj, t; input)
    lv = _scene_levels(traj.protocol, traj.layer)
    for pc in sort(pieces(traj.protocol); by = zorder)
        SrTools.draw!(ax, pc, ctx)
    end
    _draw_atoms!(ax, ctx, lv)
    ylims!(ax, -0.1, 1.5)
    ax.title = "|$(COMPUTATIONAL_INPUTS[input])⟩  t = $(round(ctx.t, sigdigits = 4))"
    return ctx
end

_inputs(input) = input === :all ? (1:4) : (input:input)

function SrTools.draw_scene(traj::Trajectory, t::Real; input = :all)
    ins = _inputs(input)
    fig = Figure(size = length(ins) == 4 ? (1000, 700) : (600, 380))
    for (j, k) in enumerate(ins)
        ax = Axis(fig[fldmod1(j, 2)...]; xlabel = "x", yticksvisible = false,
                  yticklabelsvisible = false)
        _draw_scene!(ax, traj, t, k)
    end
    return fig
end

function SrTools.animate_scene(traj::Trajectory, filename::AbstractString; input = :all, fps = 30)
    ins = _inputs(input)
    fig = Figure(size = length(ins) == 4 ? (1000, 700) : (600, 380))
    axs = [Axis(fig[fldmod1(j, 2)...]; xlabel = "x", yticksvisible = false,
                yticklabelsvisible = false) for j in eachindex(ins)]
    record(fig, filename, traj.t; framerate = fps) do t
        for (ax, k) in zip(axs, ins)
            empty!(ax)
            _draw_scene!(ax, traj, t, k)
        end
    end
    return filename
end

# ---------------------------------------------------------------- time traces

_aslist(x::Trajectory) = [x]
_aslist(x::AbstractVector) = x
const STYLES = [:solid, :dash, :dot, :dashdot]

function SrTools.plot_populations(trajs)
    trajs = _aslist(trajs)
    fig = Figure(size = (1000, 700))
    for k in 1:4
        ax = Axis(fig[fldmod1(k, 2)...]; title = "input |$(COMPUTATIONAL_INPUTS[k])⟩",
                  xlabel = "t", ylabel = "population")
        for (j, tr) in enumerate(trajs)
            rep, layer = tr.layer.motion, tr.layer
            pops = [internal_populations(rep, layer, tr.protocol, ψ, t) for (ψ, t) in zip(tr.states[k], tr.t)]
            labels = sort(unique(vcat(collect.(keys.(pops))...)))
            for (i, lab) in enumerate(labels)
                lines!(ax, tr.t, [get(p, lab, 0.0) for p in pops]; color = _color(i),
                       linestyle = STYLES[mod1(j, 4)], label = "$(lab) ($(layer.name))")
            end
            leak = [1 - sum(abs2(amplitude(rep, layer, tr.protocol, ψ, t, q)) for q in 1:4) for (ψ, t) in zip(tr.states[k], tr.t)]
            lines!(ax, tr.t, leak; color = :black, linestyle = STYLES[mod1(j, 4)],
                   label = "leakage ($(layer.name))")
        end
        k == 2 && axislegend(ax; position = :rt, labelsize = 9)
    end
    return fig
end

function SrTools.plot_phases(trajs)
    trajs = _aslist(trajs)
    fig = Figure(size = (900, 650))
    ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "arg⟨ab|ψ_ab(t)⟩")
    ax2 = Axis(fig[2, 1]; xlabel = "t", ylabel = "φ_c(t)")
    for (j, tr) in enumerate(trajs)
        rep, layer = tr.layer.motion, tr.layer
        φ = [_unwrap([angle(amplitude(rep, layer, tr.protocol, ψ, t, k)) for (ψ, t) in zip(tr.states[k], tr.t)]) for k in 1:4]
        for k in 1:4
            lines!(ax1, tr.t, φ[k]; color = _color(k), linestyle = STYLES[mod1(j, 4)],
                   label = "|$(COMPUTATIONAL_INPUTS[k])⟩ ($(layer.name))")
        end
        lines!(ax2, tr.t, φ[1] .- φ[2] .- φ[3] .+ φ[4]; linestyle = STYLES[mod1(j, 4)],
               label = string(layer.name))
    end
    hlines!(ax2, [π]; color = :gray, linestyle = :dash)
    axislegend(ax1; labelsize = 9); axislegend(ax2; labelsize = 9)
    return fig
end

function _unwrap(φ)
    out = copy(φ)
    for i in 2:length(out)
        d = out[i] - out[i-1]
        out[i] -= 2π * round(d / 2π)
    end
    return out
end

function SrTools.plot_motion(tr::Trajectory; input::Int = 1, xs = nothing)
    rep, layer, p = tr.layer.motion, tr.layer, tr.protocol
    lv = _scene_levels(p, layer)
    fig = Figure(size = (800, 450))
    ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "t", title = "motion, input |$(COMPUTATIONAL_INPUTS[input])⟩")
    if rep isa ClassicalBO
        for (i, m) in enumerate(lv), s in 1:p.nsites
            lines!(ax, [mean_position(rep, layer, p, ψ, t, s, m) for (ψ, t) in zip(tr.states[input], tr.t)], tr.t;
                   color = _color(i), label = "site $s, $m")
        end
        axislegend(ax; labelsize = 9)
    else
        ctx0 = scene_context(tr, tr.t[1]; input, xs)
        X = ctx0.xs
        ρ = [sum(motional_density(rep, layer, p, ψ, t, s, m, X) for s in 1:p.nsites for m in lv)
             for (ψ, t) in zip(tr.states[input], tr.t)]
        heatmap!(ax, X, tr.t, reduce(hcat, ρ))
    end
    traps = [x for x in pieces(p) if x isa AbstractTrap]
    for trap in traps, (i, m) in enumerate(trap_levels(trap)), s in 1:p.nsites
        lines!(ax, [minima(trap, m, s, t) for t in tr.t], tr.t; color = (_color(i), 0.4),
               linestyle = :dash)
    end
    return fig
end

function SrTools.plot_map(r::GateResult)
    r.kind == :block || error("plot_map needs a 4×4 block result")
    fig = Figure(size = (1100, 360))
    labs = (1:4, collect(COMPUTATIONAL_INPUTS))
    for (j, (data, title, cr)) in enumerate(((abs.(r.M), "|M_jk|  ($(r.layer))", (0, 1)),
                                             (angle.(r.M), "arg M_jk", (-π, π)),
                                             (angle.(CZ), "arg CZ (ideal)", (-π, π))))
        ax = Axis(fig[1, 2j-1]; title, xticks = labs, yticks = labs, yreversed = true,
                  xlabel = "input", ylabel = "output")
        hm = heatmap!(ax, 1:4, 1:4, permutedims(data); colorrange = cr,
                      colormap = j == 1 ? :viridis : :twilight)
        Colorbar(fig[1, 2j], hm)
    end
    return fig
end

end # module
