# Where the comb maxima sit: the numbers behind tau/t_r = n/2 + t_p/(2 t_r) for the comb figure.
# Run from the repository root: julia --project=julia/higherK julia/higherK/report_series.jl

isdefined(@__MODULE__, :comb_case) || include(joinpath(@__DIR__, "fig_comb.jl"))

"""
    print_comb_series(comb)

Each comb maximum with its last pulse-push n, the time the ball leaves after that push arrives, the first contact
over the compression time, 1/Lambda, and n/2 + mean offset with its difference from 1/Lambda. Then the mean of both
push times: twice the mean offset, and the mean time the ball leaves after its last push.
"""
function print_comb_series(comb)
    println("Comb maxima, N = ", compact_number(COMB_CHAIN_SIZE), ", zeta = ", compact_number(COMB_DAMPING),
            " (ball-mass scan, time step 0.02):")
    println("  n   leaves after push n (t_r)   contact/tau   1/Lambda   n/2 + offset   difference")
    for (peak, n) in zip(comb.maxima, comb.last_push)
        predicted = n / 2 + comb.mean_offset
        @printf("  %d   %.3f                       %.3f         %.3f      %.3f          %+.3f\n", n,
                comb.contact_rounds[peak.index] - n, comb.contact_over_compression[peak.index], peak.x, predicted,
                peak.x - predicted)
    end
    leave_times = [comb.contact_rounds[peak.index] - n for (peak, n) in zip(comb.maxima, comb.last_push)]
    @printf("  t_p = 2 x mean offset = %.3f t_r; mean time the ball leaves after its last push = %.3f t_r\n",
            2 * comb.mean_offset, mean(leave_times))
end

if abspath(PROGRAM_FILE) == @__FILE__
    data, col = read_table(joinpath(DATA_DIR, "mscan.csv"))
    print_comb_series(comb_case(data, col, COMB_CHAIN_SIZE, COMB_DAMPING))
end
