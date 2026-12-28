# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The clock. A time is kept as the sum of two numbers, the one that is shown and a rest beyond its last digit. The errors
# of many steps then do not add up, and a run ends at the time that was given even when it starts far from the origin.

struct Moment{C}
    t::C
    rest::C
end
Moment(t) = Moment(t, zero(t))

# The sum of two numbers and its rounding error. For numbers that are themselves sums, as the double-double ones, the
# formula is not exact: what then exceeds the last digit of the sum is noise.
function sum_and_error(a, b)
    s = a + b
    c = s - a
    e = (a - (s - c)) + (b - c)
    return s, abs(e) <= eps(typeof(s)) * abs(s) ? e : zero(e)
end

function Base.:+(m::Moment{C}, h::Real) where {C}
    s, e = sum_and_error(m.t, C(h))
    return Moment{C}(sum_and_error(s, e + m.rest)...)
end
Base.:-(a::Moment, b::Moment) = span(a, b).t
# The length of a run from b to a, with its rest.
function span(a::Moment{C}, b::Moment{C}) where {C}
    d, e = sum_and_error(a.t, -b.t)
    return Moment{C}(sum_and_error(d, e + (a.rest - b.rest))...)
end
Base.:(==)(a::Moment, b::Moment) = a.t == b.t && a.rest == b.rest

# The ends of a step as the clock shows them, and the time of a stage. The last stages of a step and the first one of the
# next see the same time.
struct StepTimes{C}
    first::C
    last::C
end
stage_time(t::StepTimes, c, h) = isone(c) ? t.last : t.first + c * h

# Single precision would lose the time of a long run: near t = 10⁴ its numbers are a thousandth apart.
clock_type(T) = promote_type(T, Float64)

# How far a number given may be from the one meant, on the clock C: 0.3f0 is known to seven digits only, while whole
# numbers and fractions are exact.
doubt(x::AbstractFloat, C) = abs(C(x)) * max(C(eps(typeof(x))), eps(C))
doubt(x::Real, C) = C(x) == x ? zero(C) : abs(C(x)) * eps(C)
