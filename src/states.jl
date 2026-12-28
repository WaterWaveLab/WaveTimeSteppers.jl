# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    components(u)

Return the arrays that hold the state `u`, as a tuple. An array is its own
single component, and a tuple or a named tuple of arrays has one component
per array. For a state type of your own, define two methods:

    WaveTimeSteppers.components(u::Sea) = (u.eta, u.psi)
    Base.similar(u::Sea) = Sea(similar(u.eta), similar(u.psi))

# Example

A standing wave of unit frequency, half a period later:

```jldoctest
julia> using WaveTimeSteppers

julia> struct Sea
           eta::Vector{Float64}
           psi::Vector{Float64}
       end

julia> WaveTimeSteppers.components(u::Sea) = (u.eta, u.psi)

julia> Base.similar(u::Sea) = Sea(similar(u.eta), similar(u.psi))

julia> swing!(rate, u, t) = (rate.eta .= u.psi; rate.psi .= -u.eta);

julia> wave = SemilinearProblem(swing!);

julia> u = Sea([1.0], [0.0]);

julia> evolve!(u, wave, π; rtol = 1e-9, atol = 1e-11);

julia> isapprox(u.eta, [-1]; atol = 1e-7), abs(u.psi[1]) < 1e-7
(true, true)
```
"""
components(u::AbstractArray{<:Number}) = (u,)
components(u::Tuple) = u
components(u::NamedTuple) = values(u)
components(u::Number) = throw(ArgumentError("the state must be an array: write [$u] for a single number"))
components(u) = throw(ArgumentError(
    "the arrays inside a $(typeof(u)) are unknown; define " *
    "WaveTimeSteppers.components(u::$(nameof(typeof(u)))) as the tuple of these arrays, " *
    "and Base.similar for new storage of the same shape"))

new_state(u) = similar(u)
new_state(u::Union{Tuple,NamedTuple}) = map(similar, u)

# The real type in which the state is computed.
function real_type(u)
    fields = components(u)
    isempty(fields) && throw(ArgumentError("the state holds no array; give one, for example [1.0]"))
    foreach(check_field, 1:length(fields), fields)
    return promote_type(map(x -> real(eltype(x)), fields)...)
end
function check_field(i, x)
    x isa AbstractArray || throw(ArgumentError(
        "field $i of the state must be an array (got $(repr(x))); write a single number as an array, for example ([1.0], [0.0])"))
    eltype(x) <: Union{AbstractFloat,Complex{<:AbstractFloat}} || throw(ArgumentError(
        "the state must hold floating-point numbers, real or complex (field $i holds $(eltype(x))); convert the array x with float.(x)"))
    return nothing
end

# Fields that share storage would overwrite each other. Julia compares the indices of two slices of one array.
separate(u) = unshared(components(u)...) || throw(ArgumentError(
    "two fields of the state share the same array or overlapping slices of it; give each its own storage, for example (x, copy(x))"))
unshared() = true
unshared(x, others...) = !any(map(y -> overlap(x, y), others)) && unshared(others...)
const ArrayOrSlice = Union{Array,SubArray{<:Any,<:Any,<:Array}}
overlap(x, y) = x === y
overlap(x::ArrayOrSlice, y::ArrayOrSlice) = Base.mightalias(x, y)

# Apply f to the matching arrays of several states.
@inline each_field(f, states...) = (map(f, map(components, states)...); nothing)

copy_state!(v, u) = (each_field(copyto!, v, u); v)
zero_state!(v) = (each_field(x -> fill!(x, zero(eltype(x))), v); v)

# v ← v + a u
@inline add_state!(v, a, u) = (each_field((x, y) -> (x .+= a .* y), v, u); v)

same_state(u, v) = all(map(==, components(u), components(v)))
# The same fields, in the same order when they have names, on the same grid.
same_names(u, v) = length(components(u)) == length(components(v))
same_names(u::NamedTuple, v::NamedTuple) = keys(u) == keys(v)
same_grid(u, v) = same_names(u, v) && all(map((x, y) -> axes(x) == axes(y), components(u), components(v)))
finite_state(u) = all(map(x -> all(isfinite, x), components(u)))
