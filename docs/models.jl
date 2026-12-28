# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTimeSteppers

foreach(println, (nameof(DiagonalLinear), nameof(PairLinear), nameof(NoLinear), nameof(WhiteNoise)))
rows = readlines(joinpath(@__DIR__, "data", "others.csv"))
cases = unique(first(split(row, ',')) for row in rows[3:end])
foreach(println, filter(name -> !startswith(name, "train_"), cases))
