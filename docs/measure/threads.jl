# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Run the functions of a list in threads, each thread taking the next one that waits, and return their results in order.
# Put the longest first.
function in_threads(jobs)
    results, next = Vector{Any}(undef, length(jobs)), Threads.Atomic{Int}(1)
    Threads.@sync for _ in 1:Threads.nthreads()
        Threads.@spawn while (j = Threads.atomic_add!(next, 1)) <= length(jobs)
            results[j] = jobs[j]()
        end
    end
    return results
end
