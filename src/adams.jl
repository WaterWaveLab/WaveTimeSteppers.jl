# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    LawsonAdamsBashforth(order)

The Adams–Bashforth method of order 3 or 4 with the linear part integrated
exactly ([Lawson (1967)](@cite:Lawson1967); compare the two-step scheme of [Cox and Matthews (2002)](@cite:Cox2002), Eq. (31)). The classical multistep weights and error constants follow [Hairer et al. (1993)](@cite:Hairer1993a), Table 1.1, p. 358, and the first two steps for order 3 or three for
order 4 use [`LawsonRK4`](@ref). Each further step of the same length needs
one evaluation of `N`. Changing the length starts this sequence again.

# Example

A hundred steps cost 109 evaluations of `N`, nine of them more in the three
steps that begin the run:

```jldoctest
julia> using WaveTimeSteppers

julia> decay = SemilinearProblem((rate, u, t) -> (rate .= -u .^ 2));

julia> u = [1.0];

julia> run = evolve!(u, decay, 1.0; step = 0.01,
                     method = LawsonAdamsBashforth(4));

julia> run.evaluations, isapprox(u[1], 0.5; atol = 1e-7)
(109, true)
```
"""
struct LawsonAdamsBashforth <: TimeMethod
    order::Int
    function LawsonAdamsBashforth(order::Integer)
        order in (3, 4) || throw(ArgumentError("the order of LawsonAdamsBashforth is 3 or 4 (got $order)"))
        return new(order)
    end
end

mutable struct AdamsStages{T,S,K,R}
    const weights::Vector{T}
    const past::Vector{S}                  # earlier values of N, carried by exp(hL) to the present
    const starter::K
    const rotation::R
    count::Int
    h::T
end

function make_kernel(method::LawsonAdamsBashforth, L::LinearPart, u)
    T = real_type(u)
    weights = method.order == 3 ? T[23, -16, 5] / 12 : T[55, -59, 37, -9] / 24
    return AdamsStages(weights, [new_state(u) for _ in 2:method.order], make_kernel(LawsonRK4(), L, u),
                       Rotation(L, u), 0, T(NaN))
end

method_order(k::AdamsStages) = length(k.weights)
error_order(k::AdamsStages) = 0

function trial!(out, err, k::AdamsStages, p::SemilinearProblem, u, t, h, keep::Bool)
    keep && h == k.h && k.count == length(k.past) || return trial!(out, err, k.starter, p, u, t, h, keep)
    rate = start_rate!(k.starter, p, u, t.first, true)
    copy_state!(out, u)
    add_state!(out, h * k.weights[1], rate)
    for (w, past) in zip(Iterators.drop(k.weights, 1), k.past)
        add_state!(out, h * w, past)
    end
    return rotate!(out, k.rotation, p.linear, h)
end

function accept!(k::AdamsStages, L, u, v, H, reusable)
    k.count = H == k.h ? min(k.count + 1, length(k.past)) : 1
    k.h = H
    for j in k.count:-1:2
        rotate!(copy_state!(k.past[j], k.past[j-1]), k.rotation, L, H)
    end
    rotate!(copy_state!(k.past[1], k.starter.first), k.rotation, L, H)
    k.starter.known = false
    return nothing
end

forget!(k::AdamsStages) = (k.count = 0; forget!(k.starter))
