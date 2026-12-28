# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module ClockTests
using Test, Random, Serialization, DoubleFloats, WaveTimeSteppers
const Q = Rational{BigInt}
function story(seed)
    rng = Xoshiro(seed)
    d = rand(rng, (-1, 1)) * Q(2)^rand(rng, -12:9)
    a = d * (rand(rng, Bool) ? rand(rng, -20:20) : rand(rng, (-1, 1)) * big(2)^rand(rng, 18:44))
    n, k, j = rand(rng, 5:9), rand(rng, 1:3), rand(rng, 1:3)
    b, c, f = a + n*d, a + (n+3)*d, a - j*d
    goal = rand(rng, (a+k*d, b-d, b, b+2d, f))
    fixed = rand(rng, Bool)
    # A reversed leg replaces pending requests. A shortened one leaves them for the extension.
    times(x,y) = shuffle(rng, Q[x, (3x+y)/4, (x+y)/2, y])
    legs = [(b, abs(d), fixed, k, times(a,b)),
            (goal, abs(d), fixed, 0, goal == f ? times(a,f) : nothing),
            (c, abs(3d/2), !fixed, 0, nothing),
            (f, abs(5d/2), fixed, j, times(c,f)),
            (f, abs(5d/2), fixed, 0, nothing)]
    return a, d, rand(rng, 1:8)/(32abs(d)), legs
end
function refused(f)
    try
        f()
    catch e
        e isa Union{ArgumentError,DomainError} || rethrow()
        return !isempty(strip(string(e.msg)))
    end
    return false
end
function replay(T, seed, parts)
    a, d, ω, legs = story(seed)
    C = promote_type(Float64,T)
    p = SemilinearProblem(DiagonalLinear(Complex{T}[0,0,-im*T(ω)])) do r,u,t
        r[1], r[2], r[3] = 1, 3t^2, 0
    end
    u = Complex{T}[0,0,1]
    # Use the variation over the whole trip even where the return cancels the outward increment.
    L, δ = 12abs(d), 8eps(T)
    function check(v, t)
        @assert abs(v[1]-T(t-a)) <= δ*T(L) "elapsed time"
        @assert abs(v[2]-T(t^3-a^3)) <= δ*T(3L*(abs(a)+L)^2) "cubic"
        @assert abs(v[3]-cis(T(-ω*(t-a)))) <= δ "phase"
    end
    x, pending, restart, s, whole = a, Q[], nothing, nothing, nothing
    for i in parts
        if i >= 6
            @assert s !== nothing "missing stepper"
            if i == 8
                @assert refused(() -> interpolate!(similar(u),s,C(x+20d))) "outside last step"
                @assert refused(() -> evolve!(copy(u),p,(C(x),C(x+d));step=C(abs(d)),saveat=C(x+2d))) "outside span"
                continue
            end
            h = i == 6 ? d/4 : -3d/2
            step!(u,s,T(h))
            @assert current_time(s) == C(x+h) "manual time"
            check(interpolate!(similar(u),s,C(x+h/2)), x+h/2)
            x += h
            check(u,x)
            continue
        end
        y, h, fixed, cap, times = legs[i]
        times === nothing || (pending = sort(times; rev=y<x))
        n = ceil(Int,abs(y-x)/h)
        seen = C[]
        function observe(v,t)
            j = length(seen) + (restart !== nothing)
            expected = fixed && n > 0 ? x+(y-x)*j/n : Q(BigFloat(t))
            @assert abs(t-C(expected)) <= 2eps(C)*C(L+abs(a)) "equal grid"
            push!(seen,t)
            check(v,expected)
        end
        settings = fixed ? (;step=C(h)) : (;first_step=T(h),max_step=T(h),rtol=T(1)/1024,atol=T(1)/1024)
        opts = (;observe,saveat=times === nothing ? nothing : C.(times),stop_after=cap == 0 ? nothing : cap)
        if i == 4 && restart !== nothing
            whole = copy(u)
            evolve!(whole,p,restart;until=C(y),settings...,opts...,stop_after=nothing)
            empty!(seen)
        end
        run = if restart === nothing
            evolve!(u,p,(C(x),C(y));method=LawsonDP54(),settings...,opts...)
        elseif i == 5
            evolve!(u,p,restart;observe)
        elseif i == 2
            evolve!(u,p,restart;until=C(y),opts...)
        else
            evolve!(u,p,restart;until=C(y),settings...,opts...)
        end
        @assert i != 5 || isequal(u,whole) "unbroken state"
        @assert restart !== nothing || popfirst!(seen) == C(x) "initial observation"
        @assert length(seen) == run.accepted "observations"
        if fixed
            @assert run.accepted == (cap == 0 ? n : min(cap,n)) "equal count"
            z = n == 0 ? x : x+(y-x)*run.accepted/n
        else
            z = isempty(seen) ? x : Q(BigFloat(last(seen)))
            @assert z == y || (cap > 0 && run.accepted == cap) "adaptive end"
            @assert cap == 0 || run.accepted <= cap "pause"
            distances = sign(y-x) .* diff([x; Q.(BigFloat.(seen))])
            @assert all(l -> 0 < l <= h, distances) && sum(distances) <= abs(y-x) "adaptive grid"
        end
        s = run.stepper
        @assert run.time == current_time(s) == (z == y ? C(y) : last(seen)) "end time"
        check(u,z)
        @assert run.restart.state == u "saved state"
        reached = filter(t -> min(x,z) <= t <= max(x,z), pending)
        @assert run.sample_times == C.(reached) && length(run.samples) == length(reached) "sample order"
        foreach(check,run.samples,reached)
        pending = pending[length(reached)+1:end]
        if !isempty(seen)
            left = length(seen) == 1 ? x : Q(BigFloat(seen[end-1]))
            # Ask on the same binary grid as the inputs, even if the equal steps contain thirds.
            mid = a + d*round(BigInt,8*(left+z-2a)/d)/16
            check(interpolate!(similar(u),s,C(mid)),mid)
        end
        x, restart = z, run.restart
        if i == 1
            io = IOBuffer(); serialize(io,restart)
            restart = deserialize(seekstart(io)); u = copy(restart.state)
        end
    end
    return true
end
function teststory(T, seed)
    parts = 1:8
    try
        return replay(T,seed,parts)
    catch e
        for mask in sort(0:254; by=count_ones)
            trial = filter(i -> isodd(mask >> (i-1)), parts)
            5 in trial && !(4 in trial && any(<(4),trial)) && continue
            try
                replay(T,seed,trial)
            catch other
                sprint(showerror,e) == sprint(showerror,other) || continue
                parts = trial
                break
            end
        end
        println(stderr,"Seed $seed. Repeat with ClockTests.replay(ClockTests.$T, $seed, $parts)")
        rethrow()
    end
end
@testset "The clock on interrupted journeys" begin
    for T in (Float64,Float32,Double64,BigFloat), seed in 1:(T == Float64 ? 128 : 6)
        @test teststory(T,seed)
    end
end
# Double-double numbers tell apart two neighbouring times far from the origin, though the sum of two of them is not exact.
let T = Double64, a = T(2)^35-2560, p = SemilinearProblem((r,u,t) -> fill!(r,1))
    s = evolve!(T[0],p,(a,a+3072);step=640,stop_after=2).stepper
    x = a+T(4608//5)
    y = T(x.hi,prevfloat(x.lo))
    f(t) = only(interpolate!(T[0],s,t))
    @test x > y && isapprox(f(x)-f(y),x-y;rtol=1e-6)
end

@testset "Collapsed nonzero spans are refused rather than returning zero steps" begin
    p = SemilinearProblem((r, u, t) -> fill!(r, 1), DiagonalLinear(0.0))
    t = big(2)^60
    @test_throws ArgumentError evolve!([1.0], p, (t, t + 1); step = 1.0)
    @test_throws ArgumentError evolve!([1.0], p, (t + 1, t); step = 1.0)
    @test_throws ArgumentError evolve!([1.0], p, BigFloat(2)^(-1076); step = 1.0)
    @test_throws ArgumentError evolve!([1.0], p, -BigFloat(2)^(-1076); step = 1.0)
    @test_throws ArgumentError evolve!([1.0], p, (0, BigFloat(2)^(-1076)); step = 1.0)
    # Genuine equal endpoints remain valid zero-step runs.
    u = [1.0]
    run = evolve!(u, p, (t, t); step = 1.0)
    @test u == [1.0] && run.accepted == 0
    # Restarting toward an unresolvable distinct target also throws.
    u2 = [1.0]
    r0 = evolve!(u2, p, (t, t); step = 1.0).restart
    @test_throws ArgumentError evolve!(u2, p, r0; until = t + 1)
end
end
