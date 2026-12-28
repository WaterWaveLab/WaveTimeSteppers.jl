# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
relative(u, x) = norm(u - x) / norm(x)

# Translate the exact profile by a single distance. Start with the phase of
# the first harmonic and maximise the real correlation by Newton's method.
function align_crest(u, x, k)
    c = conj.(u) .* x
    d = angle(c[2]) / k[2]
    for _ in 1:5
        z = c .* cis.(-k .* d)
        d += dot(k, imag.(z)) / dot(k.^2, real.(z))
    end
    return d, relative(u, x .* cis.(-k .* d))
end
