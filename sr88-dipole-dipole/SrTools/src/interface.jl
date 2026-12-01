"""
    NotImplemented(f, args...)

Thrown by an interface function that a concrete type has not implemented yet.
The message names the function and the argument types, so it is clear what to write.
"""
struct NotImplemented <: Exception
    f::Symbol
    types::Vector{Any}
end

function Base.showerror(io::IO, e::NotImplemented)
    print(io, "SrTools interface `", e.f, "` is not implemented for (",
          join(string.(e.types), ", "), ")")
end

notimplemented(f::Symbol, args...) = throw(NotImplemented(f, Any[typeof(a) for a in args]))
