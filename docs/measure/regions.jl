# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The coefficient of z^(k+1) is bᵀ A^k 1. Form it before rounding the tableau to machine precision.
record("regions", "method,order,power,coefficient") do row
    setprecision(256) do
        for m in (LawsonRK4(), LawsonBS32(), LawsonCashKarp54(), LawsonDP54(), LawsonTsit54(), LawsonVerner.(6:9)...)
            t = WaveTimeSteppers.table(BigFloat, m)
            w = ones(BigFloat, length(t.b))
            name = replace(string(m), "()" => "")
            row(name, t.order, 0, 1)
            for k in eachindex(w)
                r = sum(t.b .* w)
                iszero(r) || row(name, t.order, k, Float64(r))
                w = [sum(a .* w[1:length(a)]) for a in t.rows]
            end
        end
    end
end
