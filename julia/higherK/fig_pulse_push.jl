# One pulse-push: force on the ball and its speed through the push of the second returning pulse (force traces,
# N = 40, ball mass 90.75, zeta = 0.0025). The push starts when the pulse returns at 2 t_r and lasts t_p, and the
# ball leaves when it ends. The labels call the ball the impactor.
# Run from the repository root: julia --project=julia/higherK julia/higherK/fig_pulse_push.jl [light]

isdefined(@__MODULE__, :FIGURE_COMMON) || include(joinpath(@__DIR__, "figure_common.jl"))

const PUSH_CASE = 1.0           # caseId of ball mass 90.75 in traces.csv
const PUSH_DAMPING = 0.0025
const PUSH_NUMBER = 2           # the pulse-push shown; it arrives at PUSH_NUMBER t_r
const PUSH_X_LIMITS = (1.5, 2.8)

"""
    pulse_push_data() -> NamedTuple

Time in units of t_r, total force on the ball, its speed over the impact speed, the time it leaves and its
mass, for the traced case.
"""
function pulse_push_data()
    data, col = read_table(joinpath(DATA_DIR, "traces.csv"))
    rows = findall((column(data, col, "caseId") .== PUSH_CASE) .& (column(data, col, "dampHat") .== PUSH_DAMPING))
    rows = rows[sortperm(column(data, col, "t")[rows])]
    times = column(data, col, "tOverTr")[rows]
    gaps = column(data, col, "gapTop")[rows] .- 1           # surface gap in particle diameters, negative while touching
    velocity = column(data, col, "vBall")[rows]             # positive toward the chain
    force = column(data, col, "FBall")[rows] .+ column(data, col, "FBallDampUp")[rows]
    departure = first(contact_openings(times, gaps))
    @assert PUSH_NUMBER < departure < PUSH_NUMBER + 1 "the ball leaves at $departure t_r"
    return (times=times, force=force, speed=abs.(velocity) ./ abs(velocity[1]), departure=departure,
            mass=column(data, col, "massHat")[rows][1])
end

"""
    build_pulse_push(style, push) -> Figure

Force on the ball (left axis) and its speed (right axis) against time, with the push of pulse-push
`PUSH_NUMBER` shaded and bracketed as t_p and the departure ringed.
"""
function build_pulse_push(style, push)
    figure = Figure(size=(CANVAS_WIDTH, 640), backgroundcolor=style.bg, fontsize=TEXT_SIZE, figure_padding=20)
    force_axis = styled_axis(figure[1, 1], style; limits=(PUSH_X_LIMITS, (-0.005, 0.2)), xlabel=L"t/t_r",
        ylabel=L"\mathrm{force\ on\ the\ impactor}", ylabelcolor=style.blue, yticklabelcolor=style.blue,
        ytickcolor=style.blue, xticks=latex_ticks(1.6:0.2:2.8, 1), yticks=latex_ticks(0:0.05:0.2, 2))
    speed_axis = Axis(figure[1, 1]; limits=(PUSH_X_LIMITS, (0.4, 0.9)), yaxisposition=:right,
        backgroundcolor=:transparent, ylabel=L"\mathrm{impactor\ speed}\ |v|/v_i", ylabelcolor=style.orange,
        ylabelsize=TEXT_SIZE, yticklabelcolor=style.orange, yticklabelsize=TEXT_SIZE, ytickcolor=style.orange,
        yticks=latex_ticks(0.4:0.1:0.9, 1), xgridvisible=false, ygridvisible=false, xticksvisible=false,
        xticklabelsvisible=false, leftspinevisible=false, topspinevisible=false, bottomspinevisible=false,
        rightspinecolor=style.fg)
    linkxaxes!(force_axis, speed_axis)

    arrival = Float64(PUSH_NUMBER)
    vspan!(force_axis, [arrival], [push.departure]; color=with_alpha(style.green, 0.15))
    vlines!(force_axis, [arrival]; color=style.guide, linestyle=:dot, linewidth=2.2)
    hlines!(force_axis, [0.0]; color=style.fg, linewidth=0.8)
    lines!(force_axis, push.times, push.force; color=style.blue, linewidth=2.6)
    lines!(speed_axis, push.times, push.speed; color=style.orange, linewidth=2.6)
    bracket!(force_axis, arrival, 0.176, push.departure, 0.176; text=L"t_p", orientation=:up, color=style.fg,
        textcolor=style.fg, fontsize=TEXT_SIZE, linewidth=1.8, width=12)
    scatter!(force_axis, [push.departure], [0.0]; color=RGBAf(0, 0, 0, 0), strokecolor=style.green, strokewidth=3,
        markersize=24)
    # MathTeXEngine draws "-" as a long minus sign; a superscript minus reads as the hyphen of "pulse-push".
    text!(force_axis, arrival, 0.2; text=latexstring("\\mathrm{pulse}^{-}\\mathrm{push}\\ ", PUSH_NUMBER),
        color=style.fg, fontsize=TEXT_SIZE, align=(:right, :top), offset=(-12, -6))
    text!(force_axis, arrival, 0.2; text=L"\mathrm{arrives}", color=style.fg, fontsize=TEXT_SIZE,
        align=(:right, :top), offset=(-12, -6 - 1.2 * TEXT_SIZE))
    text!(force_axis, push.departure, 0.0; text=L"\mathrm{impactor}", color=style.green, fontsize=TEXT_SIZE,
        align=(:left, :bottom), offset=(18, 10 + 1.2 * TEXT_SIZE))
    text!(force_axis, push.departure, 0.0; text=L"\mathrm{leaves}", color=style.green, fontsize=TEXT_SIZE,
        align=(:left, :bottom), offset=(18, 10))
    return figure
end

"""
    run_pulse_push(args) -> String

Builds the pulse-push figure in the variant `args` selects and writes `figures/higherK/higherK_pulse_push`.
"""
function run_pulse_push(args)
    style = figure_style(light_variant(args))
    push = pulse_push_data()
    value_at(series, moment) = series[argmin(abs.(push.times .- moment))]
    @printf("ball mass %.2f: pulse-push %d arrives at %d t_r, ball leaves at %.4f t_r, t_p = %.4f t_r, speed %.3f -> %.3f\n",
            push.mass, PUSH_NUMBER, PUSH_NUMBER, push.departure, push.departure - PUSH_NUMBER,
            value_at(push.speed, PUSH_NUMBER), value_at(push.speed, push.departure))
    return save_variant(build_pulse_push(style, push), "higherK_pulse_push", style)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_pulse_push(ARGS)
end
