"""
    InternalModel

Which internal levels of each atom are kept. The first two levels are always the
qubit, `:0` = ³P₂ m = −2 and `:1` = ³P₂ m = +2.
"""
abstract type InternalModel end

"Qubit levels only: `[:0, :1]`."
struct QubitOnly <: InternalModel end

"Qubit plus extra levels, e.g. `InternalLevels([:0, :1, :e])`."
struct InternalLevels <: InternalModel
    labels::Vector{Symbol}
    function InternalLevels(labels::Vector{Symbol})
        labels[1:2] == [Symbol("0"), Symbol("1")] ||
            throw(ArgumentError("the first two levels must be :0 and :1"))
        new(labels)
    end
end

levels(::QubitOnly) = [Symbol("0"), Symbol("1")]
levels(m::InternalLevels) = m.labels
nlevels(m::InternalModel) = length(levels(m))

"Labels of the four computational inputs, in the order |00⟩, |01⟩, |10⟩, |11⟩."
computational_labels() = ["00", "01", "10", "11"]
