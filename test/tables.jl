# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Read the printed coefficients without evaluating Julia expressions from the file.
function read_coefficient(s)
    root = match(r"^\((-?\d+)([+-]\d*)√6\)/(\d+)$", s)
    if root !== nothing
        a, b, d = parse.(BigFloat, replace.(root.captures, r"^([+-])$" => s"\g<1>1"))
        return (a + b*sqrt(BigFloat(6)))/d
    end
    return reduce(/, parse.(BigFloat, split(s, '/')))
end

function check_tables(file)
    expected = Dict{Tuple{String,String,Int,Int},BigFloat}()
    for m in (LawsonRK4(), PAIRS...)
        name = replace(string(m), "()" => "")
        t = table(BigFloat, m)
        for (i, c) in pairs(t.c)
            expected[name, "c", i, 1] = c
            for (j, x) in pairs(t.rows[i])
                iszero(x) || (expected[name, "a", i, j] = x)
            end
        end
        for (j, b) in pairs(t.b)
            iszero(b) || (expected[name, "b", 1, j] = b)
            isempty(t.defect) && continue
            other = b - t.defect[j]
            iszero(other) || (expected[name, "b*", 1, j] = other)
        end
    end
    lines = readlines(file)
    @test lines[2] == "method,part,row,column,value"
    for line in lines[3:end]
        fields = split(line, ',')
        @test length(fields) == 5
        m, part, i, j, s = fields
        key = (m, part, parse(Int, i), parse(Int, j))
        @test haskey(expected, key)
        x = pop!(expected, key)
        if m == "LawsonTsit54"
            @test occursin(r"^-?\d\.\d{19}e[+-]\d+$", s)
            x = round(x; sigdigits = 20)
        end
        @test isapprox(read_coefficient(s), x; rtol = big"1e-70", atol = 0)
    end
    @test isempty(expected)
end

@testset "the coefficients of the book" begin
    folder = joinpath(pkgdir(WaveTimeSteppers), "docs")
    if isdir(folder)
        setprecision(384) do
            check_tables(joinpath(folder, "data", "tableaux.csv"))
        end
    end
end
