# Restitution against chain size for the three weakly damped settings of the Supplemental Material's model figure,
# drawn like that figure: color from blue to red as the spring ratio grows, open circles that grow with the damping,
# and a logarithmic N axis. Each set's main maximum and its additional maximum at N = 6 (dotted line) are filled.
# Run from the repository root: julia --project=julia/higherK julia/higherK/fig_e_of_n.jl [light]

isdefined(@__MODULE__, :FIGURE_COMMON) || include(joinpath(@__DIR__, "figure_common.jl"))

const E_OF_N_SIZES = (3, 20)
# The four (spring, damping) settings of the Supplemental Material's model figure, in the order of its legend. Colors
# and circle sizes come from this list, so a set looks the way it does there.
const SM_SETS = [(spring=0.7, damp=0.03), (spring=3.5, damp=0.006), (spring=4.0, damp=0.0025),
                 (spring=4.5, damp=0.0001)]
const E_OF_N_SETS = [   # spring, damping, N of the main maximum, N of the additional maximum
    (spring=3.5, damp=0.006, main=9, extra=6),
    (spring=4.0, damp=0.0025, main=12, extra=6),
    (spring=4.5, damp=0.0001, main=12, extra=6),
]
# A softer contact where the ball touches the chain once; printed, not drawn: its maxima show which pulse-push the
# ball leaves after.
const SINGLE_TOUCH_SET = (spring=1.0, damp=0.006, main=10, extra=5)
const MAIN_FROM = 8    # the main maximum is the largest e at this N or above
# Chain sizes whose e is within this of the main maximum's, at both time steps, share the top: the two time steps
# can order them differently.
const TOP_TOLERANCE = 0.001
# The Supplemental Material's figure is 388 pt wide and draws lines 1.5 pt wide and circles 4 to 12 pt across. Scaled
# by CANVAS_WIDTH / 388, they print at the same size when both figures print at the same width.
const SM_FIGURE_WIDTH_PT = 388
const SM_LINE_WIDTH_PT = 1.5
const SM_MARKER_PT = (4, 12)
const SM_LINE_WIDTH = SM_LINE_WIDTH_PT * CANVAS_WIDTH / SM_FIGURE_WIDTH_PT

"""
    sm_color(set, style)

The color the Supplemental Material gives this (spring, damping) setting: blue for the first setting of `SM_SETS`,
red for the last, evenly in between (RGB (t, 0, 1 - t)). The screen version lightens it by mixing in 45% white, so it
reads on the dark background.
"""
function sm_color(set, style)
    rank = findfirst(sm -> sm.spring == set.spring && sm.damp == set.damp, SM_SETS)
    @assert rank !== nothing "k = $(set.spring), zeta = $(set.damp) is not a setting of the Supplemental Material figure"
    t = (rank - 1) / (length(SM_SETS) - 1)
    color = RGBf(t, 0, 1 - t)
    style.light && return color
    return RGBf(color.r + 0.45 * (1 - color.r), color.g + 0.45 * (1 - color.g), color.b + 0.45 * (1 - color.b))
end

"""
    sm_marker_size(set)

Circle diameter in canvas units: 4 pt for the smallest damping of `SM_SETS`, 12 pt for the largest, linear in
between, scaled by CANVAS_WIDTH / SM_FIGURE_WIDTH_PT.
"""
function sm_marker_size(set)
    low, high = extrema(sm.damp for sm in SM_SETS)
    points = SM_MARKER_PT[1] + (SM_MARKER_PT[2] - SM_MARKER_PT[1]) * (set.damp - low) / (high - low)
    return points * CANVAS_WIDTH / SM_FIGURE_WIDTH_PT
end

"""
    e_of_n_curve(data, col, set) -> NamedTuple

One setting of the chain-size scan for N in `E_OF_N_SIZES` at time step 0.02: chain sizes, restitution (NaN where the
ball never got clear), tau/t_r, touches, the first contact in units of t_r, and the maxima of e that also appear in
the default-time-step run, and the chain sizes that share the top (`TOP_TOLERANCE`). Stops with an error unless the
largest e at N >= `MAIN_FROM` is at `set.main`, `set.extra` is one of those maxima, and no maximum lies between
`set.extra` and `MAIN_FROM`.
"""
function e_of_n_curve(data, col, set)
    chain_size, spring, damping, time_step = (column(data, col, name) for name in ("N", "springHat", "dampHat", "dtMax"))
    function set_rows(fine)
        rows = findall(index -> spring[index] == set.spring && damping[index] == set.damp &&
                                E_OF_N_SIZES[1] <= chain_size[index] <= E_OF_N_SIZES[2] &&
                                (fine ? time_step[index] == 0.02 : isinf(time_step[index])), eachindex(chain_size))
        return rows[sortperm(chain_size[rows])]
    end
    fine_rows, coarse_rows = set_rows(true), set_rows(false)
    @assert chain_size[fine_rows] == chain_size[coarse_rows]
    sizes = Int.(chain_size[fine_rows])
    restitution = column(data, col, "e")[fine_rows]
    coarse_restitution = column(data, col, "e")[coarse_rows]
    maxima = [peak for peak in peak_table(sizes, restitution, sizes, coarse_restitution) if peak.robust]
    upper = findall(index -> sizes[index] >= MAIN_FROM && !isnan(restitution[index]), eachindex(sizes))
    main_size = sizes[upper[argmax(restitution[upper])]]
    @assert main_size == set.main "largest e of k=$(set.spring) at N >= $MAIN_FROM is at N = $main_size"
    main_index = findfirst(==(main_size), sizes)
    top = [sizes[index] for index in upper
           if restitution[main_index] - restitution[index] <= TOP_TOLERANCE &&
              abs(coarse_restitution[main_index] - coarse_restitution[index]) <= TOP_TOLERANCE]
    @assert any(peak -> Int(peak.x) == set.extra, maxima) "no maximum of k=$(set.spring) at N = $(set.extra)"
    @assert all(peak -> !(set.extra < peak.x < MAIN_FROM), maxima)
    round_trip = column(data, col, "tRoundTrip")[fine_rows]
    first_contact = (column(data, col, "tOpen")[fine_rows] .- column(data, col, "tFirst")[fine_rows]) ./ round_trip
    tau_over_round_trip = (column(data, col, "tTurn")[fine_rows] .- column(data, col, "tFirst")[fine_rows]) ./ round_trip
    return (set=set, sizes=sizes, restitution=restitution, tau_over_round_trip=tau_over_round_trip,
            touches=Int.(column(data, col, "nContacts")[fine_rows]), first_contact=first_contact, maxima=maxima,
            top=top, main_index=main_index, extra_index=findfirst(==(set.extra), sizes))
end

"""
    e_of_n_data() -> (curves, single_touch)

The curves drawn (`E_OF_N_SETS`) and the single-touch setting that is only printed.
"""
function e_of_n_data()
    data, col = read_table(joinpath(DATA_DIR, "Nscan.csv"))
    return [e_of_n_curve(data, col, set) for set in E_OF_N_SETS], e_of_n_curve(data, col, SINGLE_TOUCH_SET)
end

"""
    build_e_of_n(style, curves) -> Figure

e against N on a logarithmic axis, one line of open circles per setting in its Supplemental Material color and
circle size, with each main maximum and additional maximum filled and a dotted line at the additional maxima.
"""
function build_e_of_n(style, curves)
    figure = Figure(size=(CANVAS_WIDTH, 800), backgroundcolor=style.bg, fontsize=TEXT_SIZE, figure_padding=20)
    tick_sizes = [3, 4, 5, 6, 8, 10, 12, 16, 20]
    y_limits = (0.64, 1.04)
    axis = styled_axis(figure[1, 1], style; xscale=log10, limits=((2.8, E_OF_N_SIZES[2] + 1), y_limits),
        xlabel=L"N", ylabel=L"e", xticks=latex_ticks(tick_sizes, 0), yticks=latex_ticks(0.7:0.1:1.0, 1))
    extra_sizes = sort(unique(curve.set.extra for curve in curves))
    guide_top = 1.005       # the dotted line stops below its label
    linesegments!(axis, [Point2f(size, value) for size in extra_sizes for value in (y_limits[1], guide_top)];
        color=style.guide, linestyle=:dot, linewidth=2.5)
    text!(axis, exp(mean(log.(extra_sizes))), y_limits[2]; text=L"\mathrm{additional\ maxima}", color=style.fg,
        fontsize=TEXT_SIZE, align=(:center, :top), offset=(0, -8))
    items = []
    for curve in curves
        color = sm_color(curve.set, style)
        size = sm_marker_size(curve.set)
        lines!(axis, curve.sizes, curve.restitution; color=color, linewidth=SM_LINE_WIDTH)
        scatter!(axis, curve.sizes, curve.restitution; color=RGBAf(0, 0, 0, 0), strokecolor=color,
            strokewidth=SM_LINE_WIDTH, markersize=size)
        marked = [curve.main_index, curve.extra_index]
        scatter!(axis, curve.sizes[marked], curve.restitution[marked]; color=color, strokecolor=color,
            strokewidth=SM_LINE_WIDTH, markersize=1.9 * size)
        push!(items, [LineElement(color=color, linewidth=SM_LINE_WIDTH),
                      MarkerElement(marker=:circle, color=RGBAf(0, 0, 0, 0), strokecolor=color,
                                    strokewidth=SM_LINE_WIDTH, markersize=size)])
    end
    labels = [latexstring("\\hat{k}=", @sprintf("%.2f", curve.set.spring), ",\\ \\hat{\\zeta}=",
                          @sprintf("%.3f", curve.set.damp)) for curve in curves]
    push!(items, MarkerElement(marker=:circle, color=style.fg, markersize=1.9 * sm_marker_size(curves[1].set)))
    push!(labels, L"\mathrm{main\ and\ additional\ maximum}")
    axislegend(axis, items, labels; position=:lb, framecolor=style.fg, backgroundcolor=style.bg,
        labelcolor=style.fg, labelsize=TEXT_SIZE, rowgap=0, patchsize=(60, 30), padding=(10, 10, 6, 6))
    return figure
end

"""
    print_e_of_n(curves, single_touch)

For each drawn setting and for the single-touch one: the main and additional maximum (N, e, tau/t_r, touches, first
contact in t_r) and any other maxima; for the single-touch setting also the chain size whose tau/t_r is closest
to 2.
"""
function print_e_of_n(curves, single_touch)
    describe(curve, index) = @sprintf("N = %d, e = %.3f, tau/t_r = %.2f, %d touch(es), first contact %.2f t_r",
                                      curve.sizes[index], curve.restitution[index], curve.tau_over_round_trip[index],
                                      curve.touches[index], curve.first_contact[index])
    for curve in vcat(curves, [single_touch])
        println("k = ", compact_number(curve.set.spring), ", zeta = ", compact_number(curve.set.damp),
                curve === single_touch ? " (single touch, printed only):" : ":")
        println("  main maximum:       ", describe(curve, curve.main_index),
                length(curve.top) > 1 ? "; shares the top with N = " * join(setdiff(curve.top, [curve.set.main]), ", ") : "")
        println("  additional maximum: ", describe(curve, curve.extra_index))
        others = [peak for peak in curve.maxima if Int(peak.x) != curve.set.main && Int(peak.x) != curve.set.extra]
        isempty(others) || println("  other maxima at N = ", join([@sprintf("%d (prominence %.4f)", peak.x,
                                                                  peak.prominence) for peak in others], ", "))
    end
    nearest = argmin(abs.(single_touch.tau_over_round_trip .- 2))
    restitution = single_touch.restitution
    is_minimum = 1 < nearest < length(restitution) && restitution[nearest] < min(restitution[nearest - 1],
                                                                                restitution[nearest + 1])
    println("  tau/t_r closest to 2: ", describe(single_touch, nearest), is_minimum ? ", a local minimum of e" : "")
end

"""
    run_e_of_n(args) -> String

Builds the e(N) figure in the variant `args` selects and writes `figures/higherK/higherK_e_of_N`.
"""
function run_e_of_n(args)
    style = figure_style(light_variant(args))
    curves, single_touch = e_of_n_data()
    print_e_of_n(curves, single_touch)
    return save_variant(build_e_of_n(style, curves), "higherK_e_of_N", style)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_e_of_n(ARGS)
end
