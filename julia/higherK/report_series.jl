# Where the comb maxima sit and how they fade: the numbers behind tau/t_r = n/2 + t_p/(2 t_r) for the comb figure,
# and the maxima that pass the comb rule, with their heights, in every case of the ball-mass scan.
# Run from the repository root: julia --project=julia/higherK julia/higherK/report_series.jl

isdefined(@__MODULE__, :comb_case) || include(joinpath(@__DIR__, "fig_comb.jl"))

const SERIES_CHAIN_SIZES = (20.0, 40.0, 80.0)
const SERIES_DAMPINGS = (0.0, 0.0006, 0.0025, 0.006)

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

"""
    print_damping_table(data, col)

For every case of the ball-mass scan: the maxima that pass the comb rule (robust at both time steps, one touch,
prominence at least `COMB_MIN_PROMINENCE`, 1/Lambda from `COMB_START` to the upper end of `COMB_X_LIMITS`) with
their heights above the running median, and how many of the runs in that range touch two or more times.
"""
function print_damping_table(data, col)
    println("Maxima that pass the comb rule, and runs touching two or more times, for 1/Lambda = ",
            COMB_START, " to ", COMB_X_LIMITS[2], ":")
    println("   N   zeta     zeta*N    maxima   multi-touch   1/Lambda (height above trend)")
    for chain_size in SERIES_CHAIN_SIZES, damping in SERIES_DAMPINGS
        case = comb_case(data, col, chain_size, damping)
        maxima_text = join([@sprintf("%.2f (%.4f)", peak.x, case.bumps[peak.index]) for peak in case.maxima], ", ")
        @printf("  %2d   %.4f   %.3f     %d        %2d/%2d         %s\n", chain_size, damping, damping * chain_size,
                length(case.maxima), count(case.shown .& (case.touches .> 1)), count(case.shown), maxima_text)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    data, col = read_table(joinpath(DATA_DIR, "mscan.csv"))
    print_comb_series(comb_case(data, col, COMB_CHAIN_SIZE, COMB_DAMPING))
    println()
    print_damping_table(data, col)
end
