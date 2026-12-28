# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The library explains itself: every public name has a help text, every example runs as printed.

module ReaderTests

using Test, Aqua, Documenter, WaterWaveTestSuite, WaveTimeSteppers

@testset "every public name has a help text with an example" begin
    @test :TimeMethod in names(WaveTimeSteppers)
    help = check_help(WaveTimeSteppers)
    @test help.data.absent == []
    @test passed(help)
end

@testset "the examples in the help and on both pages run as printed" begin
    @test mktempdir() do root
        mkdir(joinpath(root, "src"))
        format = Documenter.HTML(edit_link = nothing, disable_git = true)
        Documenter.makedocs(; root, format, sitename = "WaveTimeSteppers", remotes = nothing,
                            doctest = :only, modules = [WaveTimeSteppers])
        true
    end
    # A reader pastes the blocks of a page one after the other. The installation is checked with the release.
    for page in ("README.md", "AGENTS.md")
        text = read(joinpath(pkgdir(WaveTimeSteppers), page), String)
        blocks = [block[1] for block in eachmatch(r"```julia\n(.*?)```"s, text) if !occursin("Pkg.", block[1])]
        @test !isempty(blocks)
        session = Module()
        results = [include_string(session, block, page) for block in blocks]
        if page == "README.md"
            file = joinpath(pkgdir(WaveTimeSteppers), "docs", "examples", "first.jl")
            lines = readlines(file)[2:end]
            lines[end] = only(match(r"^println\((.*)\)$", last(lines)).captures)
            @test join(lines, '\n') == chomp(first(blocks))
            @test length(split(text)) <= 900
            @test length(blocks) == 1
            @test all(line -> textwidth(line) <= 80, eachline(IOBuffer(first(blocks))))
            more = joinpath(pkgdir(WaveTimeSteppers), "docs", "index.md.in")
            continuation = collect(eachmatch(r"```julia\n(.*?)```"s, read(more, String)))
            @test length(continuation) == 2
            breather = only(results)
            heights, tank = [include_string(session, block[1], more) for block in continuation]
            @test count(==('\n'), first(blocks)) <= 12
            @test breather.exact == 1 + √2 && round(breather.computed; digits = 6) == 2.414214
            @test isapprox(heights, [maximum(abs, Base.invokelatest(session.breather, t)) for t in (-1.0, 0.0)]; atol = 1e-5)
            @test isapprox(tank.computed, tank.exact; atol = 1e-8)
        end
    end
end

@testset "objects print as one readable line" begin
    problem = SemilinearProblem((rate, u, t) -> (rate .= 0), DiagonalLinear([-1.0im, -2.0im]); energy = u -> 1.0, noise = WhiteNoise(0.0))
    @test string(problem) == "SemilinearProblem: du/dt = L u + N(u, t) + noise, L = DiagonalLinear, with an energy"
    @test string(PairLinear(0, [1.0, 2.0], -9.81, 0)) == "PairLinear: x′ = a x + b y, y′ = c x + d y with a = 0, b = array of 2, c = -9.81, d = 0"
    u = ones(ComplexF64, 2)
    run = evolve!(u, problem, 1.0; method = LawsonDP54(), step = 0.25, saveat = 0:0.5:1)
    @test string(run) == "Evolution to t = 1.0 with LawsonDP54(): 4 steps of length 0.25, 29 evaluations of N, 3 samples"
    @test repr(MIME("text/plain"), run) == replace(string(run), "(): " => "()\n  ")
    @test string(run.restart) == "EvolutionRestart at t = 1.0 towards t = 1.0 with LawsonDP54()"
    @test string(run.stepper) == "TimeStepper at t = 1.0 with LawsonDP54() for a state of 2 ComplexF64"
    @test string(Relaxation(ModifiedLawson(LawsonRK4(), 1); frame = :interaction)) == "Relaxation(ModifiedLawson(LawsonRK4(), 1); frame = :interaction)"
    heun = LawsonRungeKutta(nodes = [0, 1], rows = [[1]], weights = [1//2, 1//2], companion = [1, 0])
    @test string(heun) == "LawsonRungeKutta(nodes = (0, 1), rows = ((1,),), weights = (1//2, 1//2), companion = (1, 0))"
    @test Core.eval(@__MODULE__, Meta.parse(string(heun))) == heun
end

Aqua.test_all(WaveTimeSteppers)

end
