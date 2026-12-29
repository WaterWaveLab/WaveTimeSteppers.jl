# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Every object prints as one readable line, and its fields hold the same values.

function Base.show(io::IO, L::DiagonalLinear)
    n = length(L.rates)
    print(io, "DiagonalLinear on $n field", n == 1 ? "" : "s", ": ")
    join(io, map(describe_rates, L.rates), "; ")
end
sizes(a) = join(size(a), " × ")
describe_rates(::Nothing) = "none"
describe_rates(λ::Number) = "one rate, $λ"
function describe_rates(λ)
    a, b = extrema(real, λ)
    text = "$(sizes(λ)) rates, real $(range_text(a, b))"
    eltype(λ) <: Complex || return text
    return text * ", imaginary $(range_text(extrema(imag, λ)...))"
end
# Adding zero turns −0.0 into 0.0.
range_text(a, b) = a == b ? string(a + zero(a)) : "from $(a + zero(a)) to $(b + zero(b))"

function Base.show(io::IO, L::PairLinear)
    size_text(x) = x isa Number ? string(x) : "array of $(sizes(x))"
    print(io, "PairLinear: x′ = a x + b y, y′ = c x + d y with a = ", size_text(L.a), ", b = ", size_text(L.b),
          ", c = ", size_text(L.c), ", d = ", size_text(L.d))
end

function Base.show(io::IO, L::MatrixLinear)
    print(io, "MatrixLinear: ", sizes(L.matrix), " ", eltype(L.matrix), " matrix")
end

function Base.show(io::IO, L::OperatorLinear)
    print(io, L.solve! === nothing ? "OperatorLinear: matrix-free apply! only" :
              "OperatorLinear: matrix-free apply! and shifted solve!")
end

function Base.show(io::IO, noise::WhiteNoise)
    amplitude(::Nothing) = "none"
    amplitude(σ::Number) = string(σ)
    amplitude(σ) = "$(sizes(σ)) amplitudes from $(minimum(abs, σ)) to $(maximum(abs, σ))"
    print(io, "WhiteNoise with ")
    join(io, map(amplitude, noise.amplitudes), "; ")
end

function Base.show(io::IO, p::SemilinearProblem)
    print(io, "SemilinearProblem: du/dt = ", p.linear isa NoLinear ? "" : "L u + ", "N(u, t)")
    p.noise === nothing || print(io, " + noise")
    p.linear isa NoLinear || print(io, ", L = ", nameof(typeof(p.linear)))
    p.energy === nothing || print(io, ", with an energy")
end

# A method prints as the call that makes it.
function Base.show(io::IO, m::Union{TimeMethod,StepController})
    print(io, nameof(typeof(m)), "(")
    join(io, (getfield(m, i) for i in 1:nfields(m)), ", ")
    print(io, ")")
end
function Base.show(io::IO, m::LawsonRungeKutta)
    print(io, "LawsonRungeKutta(nodes = ", m.nodes, ", rows = ", m.rows, ", weights = ", m.weights)
    print(io, isempty(m.companion) ? "" : ", companion = $(m.companion)", ")")
end
function Base.show(io::IO, m::Relaxation)
    print(io, "Relaxation(", m.method, m.frame === :physical ? "" : "; frame = :$(m.frame)", ")")
end

function Base.show(io::IO, s::TimeStepper)
    fields = components(s.trial)
    print(io, "TimeStepper at t = ", current_time(s), " with ", s.method, " for a state of ",
          join(map(x -> join(size(x), " × ") * " " * string(eltype(x)), fields), " and "))
end

# In a line of its own a run is one sentence, at the prompt it takes two short lines.
Base.show(io::IO, r::Evolution) = summarize(io, r, ": ")
Base.show(io::IO, ::MIME"text/plain", r::Evolution) = summarize(io, r, "\n  ")
function summarize(io, r::Evolution, separator)
    print(io, "Evolution to t = ", r.time, " with ", r.stepper.method, separator, r.accepted, r.accepted == 1 ? " step" : " steps")
    r.rejected > 0 && print(io, " and ", r.rejected, " rejected")
    if r.accepted > 0
        print(io, r.smallest == r.largest ? " of length $(short(r.largest))" : " of lengths $(short(r.smallest)) to $(short(r.largest))")
    end
    print(io, ", ", r.evaluations, r.evaluations == 1 ? " evaluation" : " evaluations", " of N")
    isempty(r.samples) || print(io, ", ", length(r.samples), length(r.samples) == 1 ? " sample" : " samples")
end
short(x) = string(round(x; sigdigits = 3))

function Base.show(io::IO, r::EvolutionRestart)
    print(io, "EvolutionRestart at t = ", r.time.t, " towards t = ", r.final.t, " with ", r.method)
end
