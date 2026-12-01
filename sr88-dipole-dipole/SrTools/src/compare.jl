"Summary of one GateResult as a NamedTuple (one row of a comparison table)."
summarize(r::GateResult) = (layer = r.layer, fidelity = fidelity(r),
                            conditional_phase = conditional_phase(r), leakage = leakage(r))

"""
    compare(layers, protocol; mode = :project) -> (table, results, trajectories)

Run every layer on the same protocol. `table` is a vector of NamedTuples
`(layer, fidelity, conditional_phase, leakage)`, one per layer.
"""
function compare(layers::AbstractVector{<:Layer}, protocol::GateProtocol; mode::Symbol = :project)
    runs = [simulate(l, protocol; mode) for l in layers]
    results = first.(runs)
    return summarize.(results), results, last.(runs)
end

"""
    sweep(layers, make_protocol, values; mode = :project) -> Dict(layer name => rows)

For each `v in values`, build `make_protocol(v)` and run every layer on it. Each row is
`(value = v, fidelity, conditional_phase, leakage)`, so you can see where layer n stops
agreeing with layer n+1.
"""
function sweep(layers::AbstractVector{<:Layer}, make_protocol, values; mode::Symbol = :project)
    out = Dict{Symbol, Vector{Any}}(l.name => Any[] for l in layers)
    for v in values
        p = make_protocol(v)
        for l in layers
            s = summarize(first(simulate(l, p; mode)))
            push!(out[l.name], (value = v, fidelity = s.fidelity,
                                conditional_phase = s.conditional_phase, leakage = s.leakage))
        end
    end
    return out
end
