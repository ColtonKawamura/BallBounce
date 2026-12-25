# Why strongly dissipative stacks show no higher-order maxima: the maxima of e(N) for the four settings of the
# Supplemental Material's model figure, where each setting's e(N) enters the measured range of e, and the comb
# maxima scaled to the measured position of the main maximum.
# Run from the repository root: julia --project=julia/higherK julia/higherK/report_dissipation.jl

isdefined(@__MODULE__, :comb_case) || include(joinpath(@__DIR__, "fig_comb.jl"))
isdefined(@__MODULE__, :e_of_n_curve) || include(joinpath(@__DIR__, "fig_e_of_n.jl"))

const MEASURED_E_RANGE = (0.39, 0.71)   # restitution measured on 80 g/m^2 paper stacks, from e_infinity up
const MEASURED_N_MAX = 58               # measured chain size of the main maximum, 80 g/m^2 paper
const SCAN_SETS = [(spring=0.7, damp=0.03), (spring=3.5, damp=0.006), (spring=4.0, damp=0.0025),
                   (spring=4.5, damp=0.0001)]    # the settings of the Supplemental Material's model figure
const SCAN_MAXIMA_RANGE = 3:16

"""
    print_scan_maxima(data, col)

For each setting: the local maxima of e(N) for N in `SCAN_MAXIMA_RANGE` that appear at both time steps,
with e, tau/t_r and touches; the largest e at N >= `MAIN_FROM`, when it is not at an end of the range, and
the chain sizes that share it within `TOP_TOLERANCE` at both time steps; the chain sizes, over the whole scan, whose e lies in `MEASURED_E_RANGE`;
and the damping of the most dissipative setting over each setting's damping.
"""
function print_scan_maxima(data, col)
    chain_size, spring, damping, time_step = (column(data, col, name) for name in ("N", "springHat", "dampHat", "dtMax"))
    strongest = maximum(set.damp for set in SCAN_SETS)
    for set in SCAN_SETS
        select(fine) = sort(findall(index -> spring[index] == set.spring && damping[index] == set.damp &&
                                    (fine ? time_step[index] == 0.02 : isinf(time_step[index])), eachindex(chain_size)),
                            by=index -> chain_size[index])
        fine_rows, coarse_rows = select(true), select(false)
        window = [row for row in fine_rows if chain_size[row] in SCAN_MAXIMA_RANGE]
        coarse_window = [row for row in coarse_rows if chain_size[row] in SCAN_MAXIMA_RANGE]
        fine_maxima = window[local_maxima(column(data, col, "e")[window])]
        coarse_sizes = chain_size[coarse_window[local_maxima(column(data, col, "e")[coarse_window])]]
        both = [row for row in fine_maxima if chain_size[row] in coarse_sizes]
        println("k = ", compact_number(set.spring), ", zeta = ", compact_number(set.damp),
                @sprintf(" (damping %g times smaller than zeta = %g):", strongest / set.damp, strongest))
        for row in both
            tau_over_round_trip = (column(data, col, "tTurn")[row] - column(data, col, "tFirst")[row]) /
                                  column(data, col, "tRoundTrip")[row]
            @printf("  maximum at N = %2d: e = %.3f, tau/t_r = %.2f, %d touch(es)\n", chain_size[row],
                    column(data, col, "e")[row], tau_over_round_trip, column(data, col, "nContacts")[row])
        end
        @assert chain_size[window] == chain_size[coarse_window]
        fine_e, coarse_e = column(data, col, "e")[window], column(data, col, "e")[coarse_window]
        upper = findall(index -> chain_size[window[index]] >= MAIN_FROM && !isnan(fine_e[index]), eachindex(window))
        best = upper[argmax(fine_e[upper])]
        top = [Int(chain_size[window[index]]) for index in upper
               if fine_e[best] - fine_e[index] <= TOP_TOLERANCE && abs(coarse_e[best] - coarse_e[index]) <= TOP_TOLERANCE]
        best_size = chain_size[window[best]]
        interior = (best_size > MAIN_FROM || fine_e[best - 1] < fine_e[best]) && best_size < last(SCAN_MAXIMA_RANGE)
        interior && @printf("  largest e at N >= %d: e = %.3f at N = %s\n", MAIN_FROM, fine_e[best], join(top, " and "))
        inside = [Int(chain_size[row]) for row in fine_rows
                  if MEASURED_E_RANGE[1] <= column(data, col, "e")[row] <= MEASURED_E_RANGE[2]]
        println("  e within ", MEASURED_E_RANGE[1], " to ", MEASURED_E_RANGE[2], " at ",
                isempty(inside) ? "no N" : "N = " * string(first(inside)) * " to " * string(last(inside)) *
                " (" * string(length(inside)) * " sizes)")
    end
end

"""
    print_sampling_scale(comb)

The later comb maxima moved to the measured main maximum, N = MEASURED_N_MAX x (r_main / r)^p with r = 1/Lambda:
p = 1 if tau stayed fixed as N changes (t_r grows as N), and p = 2 if tau grows as sqrt(N), as it does in the
chain-size scan, so that 1/Lambda falls as 1/sqrt(N).
"""
function print_sampling_scale(comb)
    main_position = first(comb.maxima).x
    for (power, assumption) in ((1, "fixed tau"), (2, "tau growing as sqrt(N)"))
        scaled = [MEASURED_N_MAX * (main_position / peak.x)^power for peak in comb.maxima[2:end]]
        println("Comb maxima scaled to N_max = ", MEASURED_N_MAX, " with ", assumption, ": N = ",
                join([@sprintf("%.1f", size) for size in scaled], ", "))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    print_scan_maxima(read_table(joinpath(DATA_DIR, "Nscan.csv"))...)
    println()
    print_sampling_scale(comb_data())
end
