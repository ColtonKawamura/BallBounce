# The comb of restitution maxima at fixed chain size (ball-mass scan, N = 20, k = 1, zeta = 0.0025): e minus its
# running median against 1/Lambda = tau/t_r, with tau = k t_r (dashed) and tau/t_r = n/2 + offset (dotted), where n
# is the last pulse-push before the ball leaves.
# Run from the repository root: julia --project=julia/higherK julia/higherK/fig_comb.jl [light]

isdefined(@__MODULE__, :FIGURE_COMMON) || include(joinpath(@__DIR__, "figure_common.jl"))

const COMB_CHAIN_SIZE = 20.0
const COMB_SPRING = 1.0
const COMB_DAMPING = 0.0025
const COMB_MIN_PROMINENCE = 0.001
const COMB_X_LIMITS = (0.9, 4.1)
const COMB_Y_LIMITS = (-0.021, 0.016)   # room below the data for the legend
const COMB_START = 1.1          # below this 1/Lambda the running median cannot follow the steep rise of e

"""
    comb_case(data, col, chain_size, damping) -> NamedTuple

One case of the ball-mass scan at time step 0.02. For every mass: 1/Lambda, e minus its running median (NaN below
`COMB_START`), touches, the first contact in round trips and over the compression time, and whether the point is
drawn. Then the maxima of e that are robust at both time steps, touch once, stand at least `COMB_MIN_PROMINENCE`
above their bases and lie between `COMB_START` and the upper end of `COMB_X_LIMITS`; the last pulse-push n before
the ball leaves at each of them; and the mean offset of 1/Lambda from n/2.
"""
function comb_case(data, col, chain_size, damping)
    fine_rows = mass_scan_rows(data, col, chain_size, damping, 0.02)
    check_rows = mass_scan_rows(data, col, chain_size, damping, 0.05)
    @assert column(data, col, "massHat")[fine_rows] == column(data, col, "massHat")[check_rows]
    @assert all(==(COMB_SPRING), column(data, col, "springHat")[fine_rows])
    restitution = column(data, col, "e")[fine_rows]
    touches = column(data, col, "nContacts")[fine_rows]
    round_trip = column(data, col, "tRoundTrip")[fine_rows]
    compression = column(data, col, "tTurn")[fine_rows] .- column(data, col, "tFirst")[fine_rows]
    contact = column(data, col, "tOpen")[fine_rows] .- column(data, col, "tFirst")[fine_rows]
    inverse_lambda = compression ./ round_trip
    bumps = restitution .- running_median(restitution)
    bumps[inverse_lambda .< COMB_START] .= NaN
    peaks = peak_table(inverse_lambda, restitution, inverse_lambda, column(data, col, "e")[check_rows])
    maxima = [peak for peak in peaks if peak.robust && touches[peak.index] == 1 &&
              peak.prominence >= COMB_MIN_PROMINENCE && COMB_START <= peak.x <= COMB_X_LIMITS[2]]
    contact_rounds = contact ./ round_trip
    last_push = [floor(Int, contact_rounds[peak.index]) for peak in maxima]
    mean_offset = isempty(maxima) ? NaN : mean(peak.x - n / 2 for (peak, n) in zip(maxima, last_push))
    shown = .!isnan.(bumps) .& (COMB_X_LIMITS[1] .<= inverse_lambda .<= COMB_X_LIMITS[2])
    return (inverse_lambda=inverse_lambda, restitution=restitution, bumps=bumps, touches=touches,
            contact_rounds=contact_rounds, contact_over_compression=contact ./ compression, shown=shown,
            maxima=maxima, last_push=last_push, mean_offset=mean_offset)
end

"""
    comb_data() -> NamedTuple

The case drawn in the comb figure (`comb_case` at `COMB_CHAIN_SIZE` and `COMB_DAMPING`).
"""
comb_data() = comb_case(read_table(joinpath(DATA_DIR, "mscan.csv"))..., COMB_CHAIN_SIZE, COMB_DAMPING)

"""
    build_comb(style, comb) -> Figure

e minus its running median against 1/Lambda as one line (one vertex per impact), the maxima ringed, tau = k t_r
dashed and tau/t_r = n/2 + offset dotted with n on the top axis. The touches are reported in text, not drawn.
"""
function build_comb(style, comb)
    figure = Figure(size=(CANVAS_WIDTH, 860), backgroundcolor=style.bg, fontsize=TEXT_SIZE, figure_padding=20)
    limits = (COMB_X_LIMITS, COMB_Y_LIMITS)
    axis = styled_axis(figure[1, 1], style; limits=limits, xlabel=L"1/\Lambda=\tau/t_r", ylabel=L"e-\tilde{e}",
        xticks=latex_ticks(1:4, 0), yticks=latex_ticks([-0.01, 0.0, 0.01], 2))
    pushes = minimum(comb.last_push):maximum(comb.last_push)
    model_positions = [n / 2 + comb.mean_offset for n in pushes]
    top_axis = Axis(figure[1, 1]; limits=limits, xaxisposition=:top, backgroundcolor=:transparent,
        # MathTeXEngine draws "-" as a long minus sign; a superscript minus reads as the hyphen of "pulse-push".
        xlabel=L"\mathrm{last\ pulse}^{-}\mathrm{push\ before\ leaving},\ n", xlabelcolor=style.orange,
        xlabelsize=TEXT_SIZE, xticks=(model_positions, [latexstring(n) for n in pushes]),
        xticklabelcolor=style.orange, xticklabelsize=TEXT_SIZE, xtickcolor=style.orange,
        xgridvisible=false, ygridvisible=false, yticksvisible=false, yticklabelsvisible=false,
        leftspinevisible=false, rightspinevisible=false, bottomspinevisible=false, topspinecolor=style.fg)
    linkxaxes!(axis, top_axis)

    vlines!(axis, model_positions; color=with_alpha(style.orange, 0.6), linestyle=:dot, linewidth=2.5)
    vlines!(axis, [1, 2, 3]; color=style.guide, linestyle=:dash, linewidth=2)
    hlines!(axis, [0.0]; color=style.fg, linewidth=1)
    for k in 1:3
        text!(axis, k, COMB_Y_LIMITS[2]; text=latexstring("k=", k), color=style.guide, fontsize=TEXT_SIZE,
            align=(:left, :top), offset=(8, -6))
    end
    shown = comb.shown
    lines!(axis, comb.inverse_lambda[shown], comb.bumps[shown]; color=style.fg, linewidth=2.5)
    maximum_plot = scatter!(axis, [peak.x for peak in comb.maxima], comb.bumps[[peak.index for peak in comb.maxima]];
        color=RGBAf(0, 0, 0, 0), strokecolor=style.orange, strokewidth=2.5, markersize=28)
    axislegend(axis, [maximum_plot], [L"\mathrm{maximum}"],
        latexstring("N=", compact_number(COMB_CHAIN_SIZE), ",\\ \\hat{k}=", compact_number(COMB_SPRING),
                    ",\\ \\hat{\\zeta}=", compact_number(COMB_DAMPING));
        position=:rb, framecolor=style.fg, backgroundcolor=style.bg, labelcolor=style.fg, labelsize=TEXT_SIZE,
        titlecolor=style.fg, titlesize=TEXT_SIZE, titlefont=:regular, rowgap=0, padding=(10, 10, 6, 6))
    return figure
end

"""
    run_comb(args) -> String

Builds the comb figure in the variant `args` selects and writes `figures/higherK/higherK_comb`.
"""
function run_comb(args)
    style = figure_style(light_variant(args))
    comb = comb_data()
    println("comb maxima at 1/Lambda = ", join([@sprintf("%.3f", peak.x) for peak in comb.maxima], ", "),
            "; last pulse-push n = ", join(comb.last_push, ", "), @sprintf("; mean offset %.3f", comb.mean_offset))
    below = comb.shown .& (comb.bumps .< 0)
    heights = [comb.bumps[peak.index] for peak in comb.maxima]
    @printf("%d points drawn, %d below the trend, %d of those touch two or more times; maxima %.4f to %.4f high\n",
            count(comb.shown), count(below), count(below .& (comb.touches .> 1)), minimum(heights), maximum(heights))
    return save_variant(build_comb(style, comb), "higherK_comb", style)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_comb(ARGS)
end
