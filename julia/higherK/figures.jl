# Figures for the chain-size scan, the ball-mass scan and the force traces.

include("analysis.jl")
using CairoMakie
using LaTeXStrings

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "higherK"))
const FIG_DIR = normpath(joinpath(@__DIR__, "..", "..", "figures", "higherK"))

const SERIES = [RGBf(0.31, 0.76, 0.97), RGBf(1.00, 0.72, 0.30),
                RGBf(0.73, 0.41, 0.78), RGBf(0.45, 0.85, 0.55)]

function style(dark::Bool)
    bg = dark ? RGBf(0.055, 0.065, 0.085) : RGBf(1, 1, 1)
    fg = dark ? RGBf(0.88, 0.90, 0.93) : RGBf(0, 0, 0)
    grid = dark ? RGBAf(0.88, 0.90, 0.93, 0.28) : RGBAf(0, 0, 0, 0.18)
    return (dark=dark, bg=bg, fg=fg, grid=grid)
end

with_alpha(c::RGBf, a::Real) = RGBAf(c.r, c.g, c.b, a)
guide_color(st) = with_alpha(st.fg, st.dark ? 0.55 : 0.45)

function makie_theme(st)
    return Attributes(
        backgroundcolor = st.bg,
        textcolor = st.fg,
        linecolor = st.fg,
        Axis = Attributes(
            backgroundcolor = st.bg,
            xlabelcolor = st.fg, ylabelcolor = st.fg, titlecolor = st.fg,
            xticklabelcolor = st.fg, yticklabelcolor = st.fg,
            xtickcolor = st.fg, ytickcolor = st.fg,
            bottomspinecolor = st.fg, leftspinecolor = st.fg,
            topspinecolor = st.fg, rightspinecolor = st.fg,
            bottomspinevisible = true, leftspinevisible = true,
            rightspinevisible = false, topspinevisible = false,
            xticksvisible = true, yticksvisible = true,
            xgridcolor = st.grid, ygridcolor = st.grid,
            xgridwidth = 1.0, ygridwidth = 1.0,
            xlabelsize = 16, ylabelsize = 16,
            xticklabelsize = 12, yticklabelsize = 12,
            titlesize = 16,
        ),
        Legend = Attributes(
            backgroundcolor = st.bg,
            framecolor = st.fg,
            labelcolor = st.fg,
            framevisible = false,
        ),
    )
end

function fmt_number(v::Real, digits::Int)
    r = round(float(v), digits=digits)
    abs(r) < 1e-12 && (r = 0.0)
    digits <= 0 && return string(round(Int, r))
    return string(r)
end

tick_format(digits::Int) = values -> [latexstring(fmt_number(v, digits)) for v in values]

function fmt_value(v::Real)
    s = string(round(float(v), digits=6))
    endswith(s, ".0") && (s = chop(s; tail=2))
    return s
end

function axis_at(fig, pos; xdigits::Int=1, ydigits::Int=2, kwargs...)
    kw = Dict{Symbol, Any}()
    for (k, v) in pairs(kwargs)
        v === nothing || (kw[k] = v)
    end
    return Axis(fig[pos...];
                xtickformat = tick_format(xdigits),
                ytickformat = tick_format(ydigits),
                kw...)
end

function add_legend(block, st, elements, labels; kwargs...)
    return Legend(block, elements, labels;
                  backgroundcolor = st.bg,
                  labelcolor = st.fg,
                  framevisible = false,
                  labelsize = 13,
                  kwargs...)
end

function save_figure(fig, name, st)
    if st.dark
        save(joinpath(FIG_DIR, name * ".png"), fig; px_per_unit = 2)
    else
        save(joinpath(FIG_DIR, name * ".pdf"), fig)
    end
end

function setting_label(cv)
    base = "\\hat{k}=" * fmt_value(cv.spring) *
           ",\\ \\hat{\\gamma}=" * fmt_value(cv.damp)
    isnan(cv.refN) && (base *= ",\\ \\mathrm{no\\ ref.}")
    return latexstring(base)
end

function build_nscan_curves()
    data, col = read_table(joinpath(DATA_DIR, "Nscan.csv"))
    N = column(data, col, "N")
    springHat = column(data, col, "springHat")
    dampHat = column(data, col, "dampHat")
    dtMax = column(data, col, "dtMax")
    e = column(data, col, "e")
    tFirst = column(data, col, "tFirst")
    tTurn = column(data, col, "tTurn")
    tOpen = column(data, col, "tOpen")
    tRoundTrip = column(data, col, "tRoundTrip")
    nContacts = column(data, col, "nContacts")

    pairs = sort(unique([(springHat[i], dampHat[i]) for i in eachindex(N) if dampHat[i] > 0]))
    curves = NamedTuple[]
    for (sv, dv) in pairs
        fine = findall(i -> springHat[i] == sv && dampHat[i] == dv && dtMax[i] == 0.02,
                       eachindex(N))
        fine = fine[sortperm(N[fine])]
        coarse = findall(i -> springHat[i] == sv && dampHat[i] == dv && isinf(dtMax[i]),
                         eachindex(N))
        coarse = coarse[sortperm(N[coarse])]
        twin = findall(i -> springHat[i] == sv && dampHat[i] == 0 && dtMax[i] == 0.02,
                       eachindex(N))
        twin = twin[sortperm(N[twin])]
        @assert N[fine] == N[coarse]
        @assert N[fine] == N[twin]
        x = N[fine]
        y = e[fine]
        ycheck = e[coarse]
        lam = lambda_turn.(tRoundTrip[fine], tFirst[fine], tTurn[fine])
        t1 = contact_rounds.(tRoundTrip[fine], tFirst[fine], tOpen[fine])
        peaks = peak_table(x, y, lam, ycheck)
        ref = reference_peak(peaks)
        push!(curves, (
            spring = sv,
            damp = dv,
            N = x,
            e = y,
            twin_e = e[twin],
            comp = tTurn[fine] .- tFirst[fine],
            t1tr = t1,
            nContacts = nContacts[fine],
            peaks = peaks,
            refN = ref === nothing ? NaN : ref.x,
        ))
    end
    return curves
end

function build_nscan(st)
    curves = build_nscan_curves()
    fig = with_theme(makie_theme(st)) do
        f = Figure(size = (1450, 980), backgroundcolor = st.bg)
        colgap!(f.layout, 14)
        rowgap!(f.layout, 12)

        # (a) e against N
        axa = axis_at(f, (1, 1); xdigits=0, ydigits=2,
                      xlabel = L"N", ylabel = L"e", title = L"\mathrm{(a)}")
        xlims!(axa, 3, 60)
        ylims!(axa, 0.08, 1.03)
        for (ic, cv) in enumerate(curves)
            c = SERIES[ic]
            lines!(axa, cv.N, cv.twin_e; color=c, linestyle=:dash, linewidth=1.1)
            lines!(axa, cv.N, cv.e; color=c, linewidth=1.7)
            scatter!(axa, cv.N, cv.e; color=c, marker=:circle, markersize=5)
            rob = [p for p in cv.peaks if p.robust]
            if !isempty(rob)
                scatter!(axa, [p.x for p in rob], [p.e for p in rob];
                         color = RGBAf(0, 0, 0, 0), strokecolor = c,
                         strokewidth = 1.8, marker = :circle, markersize = 13)
            end
        end

        # (b) compression time against N with round-trip guides
        axb = axis_at(f, (1, 2); xdigits=0, ydigits=0,
                      xlabel = L"N", ylabel = L"t_\mathrm{turn}-t_\mathrm{first}",
                      title = L"\mathrm{(b)}")
        xlims!(axb, 3, 67)
        ylims!(axb, 0, 380)
        for (ic, cv) in enumerate(curves)
            c = SERIES[ic]
            lines!(axb, cv.N, cv.comp; color=c, linewidth=1.5)
            scatter!(axb, cv.N, cv.comp; color=c, marker=:circle, markersize=4)
        end
        Nline = collect(range(3.0, 60.0, length=200))
        lines!(axb, Nline, 2 .* (Nline .- 1); color=st.fg, linewidth=1.2)
        lines!(axb, Nline, 4 .* (Nline .- 1); color=st.fg, linewidth=1.2, linestyle=:dash)
        lines!(axb, Nline, 6 .* (Nline .- 1); color=st.fg, linewidth=1.2, linestyle=:dash)
        text!(axb, 60.6, 118; text = L"t_r", color=st.fg, fontsize=13,
              align = (:left, :center))
        text!(axb, 60.6, 236; text = L"2t_r", color=st.fg, fontsize=13,
              align = (:left, :center))
        text!(axb, 60.6, 354; text = L"3t_r", color=st.fg, fontsize=13,
              align = (:left, :center))

        # (c) e against N/N_ref
        axc = axis_at(f, (2, 1); xdigits=1, ydigits=2,
                      xlabel = L"N/N_\mathrm{ref}", ylabel = L"e",
                      title = L"\mathrm{(c)}")
        xlims!(axc, 0, 2)
        ylims!(axc, 0.20, 1.20)
        for (ic, cv) in enumerate(curves)
            isnan(cv.refN) && continue
            c = SERIES[ic]
            xn = cv.N ./ cv.refN
            lines!(axc, xn, cv.e; color=c, linewidth=1.5)
            scatter!(axc, xn, cv.e; color=c, marker=:circle, markersize=4)
        end
        for xg in (1.0, 0.5, 1 / 3)
            vlines!(axc, xg; color=guide_color(st), linestyle=:dash, linewidth=1.0)
        end
        text!(axc, 1.0, 1.10; text = L"N_\mathrm{ref}", color=st.fg, fontsize=11,
              align = (:center, :bottom))
        text!(axc, 0.5, 1.10; text = L"N_\mathrm{ref}/2", color=st.fg, fontsize=11,
              align = (:center, :bottom))
        text!(axc, 1 / 3, 1.04; text = L"N_\mathrm{ref}/3", color=st.fg, fontsize=11,
              align = (:center, :bottom))

        # (d) e against T_1/t_r
        axd = axis_at(f, (2, 2); xdigits=0, ydigits=2,
                      xlabel = L"T_1/t_r", ylabel = L"e", title = L"\mathrm{(d)}")
        xlims!(axd, 0, 6)
        ylims!(axd, 0.10, 1.10)
        for (ic, cv) in enumerate(curves)
            c = SERIES[ic]
            ord = sortperm(cv.t1tr)
            xs = cv.t1tr[ord]
            ys = cv.e[ord]
            nc = cv.nContacts[ord]
            lines!(axd, xs, ys; color=c, linewidth=1.0)
            idx1 = findall(k -> isfinite(xs[k]) && !isnan(ys[k]) && nc[k] == 1,
                           eachindex(xs))
            idxm = findall(k -> isfinite(xs[k]) && !isnan(ys[k]) && nc[k] != 1,
                           eachindex(xs))
            if !isempty(idx1)
                scatter!(axd, xs[idx1], ys[idx1]; color=c, marker=:circle, markersize=6)
            end
            if !isempty(idxm)
                scatter!(axd, xs[idxm], ys[idxm]; color = RGBAf(0, 0, 0, 0),
                         strokecolor = c, strokewidth = 1.4,
                         marker = :circle, markersize = 6)
            end
            rob = [p for p in cv.peaks
                   if p.robust && isfinite(cv.t1tr[p.index]) && !isnan(p.e)]
            if !isempty(rob)
                scatter!(axd, [cv.t1tr[p.index] for p in rob], [p.e for p in rob];
                         color = RGBAf(0, 0, 0, 0), strokecolor = c,
                         strokewidth = 1.8, marker = :circle, markersize = 13)
            end
        end
        for k in 1:6
            vlines!(axd, k; color=guide_color(st), linestyle=:dot, linewidth=1.0)
            halign = k == 1 ? :left : (k == 6 ? :right : :center)
            text!(axd, k, 1.02; text = latexstring("k=" * string(k)),
                  color = st.fg, fontsize = 11, align = (halign, :bottom))
        end

        # shared legend
        elems = Any[]
        labels = Any[]
        for (ic, cv) in enumerate(curves)
            push!(elems, LineElement(color = SERIES[ic], linewidth = 2))
            push!(labels, setting_label(cv))
        end
        push!(elems, LineElement(color = st.fg, linestyle = :dash, linewidth = 1.2))
        push!(labels, L"\hat{\gamma}=0")
        push!(elems, MarkerElement(color = st.fg, marker = :circle, markersize = 8))
        push!(labels, L"1\ \mathrm{contact}")
        push!(elems, MarkerElement(color = RGBAf(0, 0, 0, 0), strokecolor = st.fg,
                                   strokewidth = 1.5, marker = :circle, markersize = 8))
        push!(labels, L">1\ \mathrm{contacts}")
        push!(elems, MarkerElement(color = RGBAf(0, 0, 0, 0), strokecolor = st.fg,
                                   strokewidth = 1.8, marker = :circle, markersize = 12))
        push!(labels, L"\mathrm{robust\ max.}")
        add_legend(f[1:2, 3], st, elems, labels)

        f
    end
    return fig
end

function running_median(y; half::Int=4)
    n = length(y)
    out = fill(NaN, n)
    for i in 1:n
        lo = max(1, i - half)
        hi = min(n, i + half)
        vals = Float64[]
        for j in lo:hi
            isnan(y[j]) || push!(vals, y[j])
        end
        isempty(vals) && continue
        sort!(vals)
        m = length(vals)
        out[i] = isodd(m) ? vals[div(m + 1, 2)] :
                 (vals[div(m, 2)] + vals[div(m, 2) + 1]) / 2
    end
    return out
end

function build_mass_curves(data, col, nval)
    N = column(data, col, "N")
    massHat = column(data, col, "massHat")
    dampHat = column(data, col, "dampHat")
    dtMax = column(data, col, "dtMax")
    e = column(data, col, "e")
    tFirst = column(data, col, "tFirst")
    tTurn = column(data, col, "tTurn")
    tOpen = column(data, col, "tOpen")
    tRoundTrip = column(data, col, "tRoundTrip")
    nContacts = column(data, col, "nContacts")

    curves = NamedTuple[]
    for dv in sort(unique(dampHat))
        fine = findall(i -> N[i] == nval && dampHat[i] == dv && dtMax[i] == 0.02,
                       eachindex(N))
        fine = fine[sortperm(massHat[fine])]
        coarse = findall(i -> N[i] == nval && dampHat[i] == dv && dtMax[i] == 0.05,
                         eachindex(N))
        coarse = coarse[sortperm(massHat[coarse])]
        @assert massHat[fine] == massHat[coarse]
        x = massHat[fine]
        y = e[fine]
        lam = lambda_turn.(tRoundTrip[fine], tFirst[fine], tTurn[fine])
        t1 = contact_rounds.(tRoundTrip[fine], tFirst[fine], tOpen[fine])
        peaks = peak_table(x, y, lam, e[coarse])
        push!(curves, (
            damp = dv,
            mass = x,
            e = y,
            t1tr = t1,
            det = y .- running_median(y),
            nContacts = nContacts[fine],
            peaks = peaks,
        ))
    end
    return curves
end

function plot_mass_row!(ax, curves, use_det::Bool, st)
    for (ic, cv) in enumerate(curves)
        c = SERIES[ic]
        xs = cv.t1tr
        ys = use_det ? cv.det : cv.e
        nc = cv.nContacts
        lines!(ax, xs, ys; color=c, linewidth=1.0)
        ok = findall(k -> isfinite(xs[k]) && !isnan(ys[k]) && xs[k] <= 10,
                     eachindex(xs))
        idx1 = [k for k in ok if nc[k] == 1]
        idxm = [k for k in ok if nc[k] != 1]
        if !isempty(idx1)
            scatter!(ax, xs[idx1], ys[idx1]; color=c, marker=:circle, markersize=4)
        end
        if !isempty(idxm)
            scatter!(ax, xs[idxm], ys[idxm]; color = RGBAf(0, 0, 0, 0),
                     strokecolor = c, strokewidth = 1.1,
                     marker = :circle, markersize = 4)
        end
        rob = [p for p in cv.peaks
               if p.robust && isfinite(xs[p.index]) && xs[p.index] <= 10 &&
                  !isnan(ys[p.index])]
        if !isempty(rob)
            scatter!(ax, [xs[p.index] for p in rob], [ys[p.index] for p in rob];
                     color = RGBAf(0, 0, 0, 0), strokecolor = c,
                     strokewidth = 1.6, marker = :circle, markersize = 11)
        end
    end
end

function build_mscan(st)
    data, col = read_table(joinpath(DATA_DIR, "mscan.csv"))
    nvals = sort(unique(column(data, col, "N")))
    fig = with_theme(makie_theme(st)) do
        f = Figure(size = (1600, 860), backgroundcolor = st.bg)
        colgap!(f.layout, 12)
        rowgap!(f.layout, 12)

        first_curves = nothing
        for (j, nval) in enumerate(nvals)
            curves = build_mass_curves(data, col, nval)
            j == 1 && (first_curves = curves)

            vals = Float64[]
            for cv in curves
                for k in eachindex(cv.t1tr)
                    if isfinite(cv.t1tr[k]) && cv.t1tr[k] <= 10 && !isnan(cv.e[k])
                        push!(vals, cv.e[k])
                    end
                end
            end
            emin = minimum(vals)
            emax = maximum(vals)
            span = emax == emin ? 1.0 : emax - emin

            ax1 = axis_at(f, (1, j); xdigits=0, ydigits=2,
                          title = latexstring("N=" * string(round(Int, nval))),
                          ylabel = j == 1 ? L"e" : nothing,
                          xlabel = nothing,
                          yticklabelsvisible = j == 1,
                          xticklabelsvisible = false)
            xlims!(ax1, 0, 10)
            ylims!(ax1, emin - 0.05 * span, emax + 0.22 * span)
            plot_mass_row!(ax1, curves, false, st)
            label_y = emax + 0.06 * span
            for k in 1:10
                vlines!(ax1, k; color=guide_color(st), linestyle=:dot, linewidth=0.8)
                halign = k == 1 ? :left : (k == 10 ? :right : :center)
                text!(ax1, k, label_y; text = latexstring("k=" * string(k)),
                      color = st.fg, fontsize = 8.5, align = (halign, :bottom))
            end

            ax2 = axis_at(f, (2, j); xdigits=0, ydigits=3,
                          xlabel = L"T_1/t_r",
                          ylabel = j == 1 ? L"e - \tilde{e}" : nothing,
                          yticklabelsvisible = j == 1)
            xlims!(ax2, 0, 10)
            ylims!(ax2, -0.015, 0.015)
            plot_mass_row!(ax2, curves, true, st)
            lines!(ax2, [0.0, 10.0], [0.0, 0.0]; color=st.fg, linewidth=1.0)
            for k in 1:10
                vlines!(ax2, k; color=guide_color(st), linestyle=:dot, linewidth=0.8)
            end
        end

        elems = Any[]
        labels = Any[]
        for (ic, cv) in enumerate(first_curves)
            push!(elems, LineElement(color = SERIES[ic], linewidth = 2))
            push!(labels, latexstring("\\hat{\\gamma}=" * fmt_value(cv.damp)))
        end
        push!(elems, MarkerElement(color = st.fg, marker = :circle, markersize = 7))
        push!(labels, L"1\ \mathrm{contact}")
        push!(elems, MarkerElement(color = RGBAf(0, 0, 0, 0), strokecolor = st.fg,
                                   strokewidth = 1.3, marker = :circle, markersize = 7))
        push!(labels, L">1\ \mathrm{contacts}")
        push!(elems, MarkerElement(color = RGBAf(0, 0, 0, 0), strokecolor = st.fg,
                                   strokewidth = 1.6, marker = :circle, markersize = 11))
        push!(labels, L"\mathrm{robust\ max.}")
        add_legend(f[1:2, length(nvals) + 1], st, elems, labels)

        f
    end
    return fig
end

function trace_case_curves(data, col, case_id)
    caseId = column(data, col, "caseId")
    dampHat = column(data, col, "dampHat")
    tOverTr = column(data, col, "tOverTr")
    FBall = column(data, col, "FBall")
    FBallDampUp = column(data, col, "FBallDampUp")
    massHat = column(data, col, "massHat")
    T1overTr = column(data, col, "T1overTr")
    nContacts = column(data, col, "nContacts")

    out = Dict{Float64, NamedTuple}()
    for dv in sort(unique(dampHat[caseId .== case_id]))
        idx = findall(i -> caseId[i] == case_id && dampHat[i] == dv, eachindex(caseId))
        idx = idx[sortperm(tOverTr[idx])]
        force = FBall[idx] .+ FBallDampUp[idx]
        out[dv] = (t = tOverTr[idx], force = force)
    end
    idx = findall(i -> caseId[i] == case_id && dampHat[i] == 0.0025, eachindex(caseId))
    meta = (mass = massHat[idx[1]], t1 = T1overTr[idx[1]], nC = nContacts[idx[1]])
    return out, meta
end

function build_traces(st)
    data, col = read_table(joinpath(DATA_DIR, "traces.csv"))
    caseId = column(data, col, "caseId")
    cases = sort(unique(caseId))
    fig = with_theme(makie_theme(st)) do
        f = Figure(size = (1200, 1150), backgroundcolor = st.bg)
        colgap!(f.layout, 12)
        rowgap!(f.layout, 14)

        c25 = SERIES[1]
        c0 = SERIES[2]
        for (j, case_id) in enumerate(cases)
            curves, meta = trace_case_curves(data, col, case_id)
            tmax = maximum([maximum(curves[dv].t) for dv in keys(curves)])
            ymin = minimum([minimum(curves[dv].force) for dv in keys(curves)])
            ymax = maximum([maximum(curves[dv].force) for dv in keys(curves)])
            yspan = ymax == ymin ? 1.0 : ymax - ymin

            word = meta.nC == 1 ? "contact" : "contacts"
            title = latexstring("\\hat{m}=" * fmt_value(round(meta.mass, digits=2)) *
                                ",\\ T_1/t_r=" * fmt_value(round(meta.t1, digits=2)) *
                                ",\\ " * string(round(Int, meta.nC)) *
                                "\\ \\mathrm{" * word * "}")
            ax = axis_at(f, (j, 1); xdigits=0, ydigits=2,
                         title = title,
                         xlabel = j == length(cases) ? L"t/t_r" : nothing,
                         ylabel = L"F_\mathrm{ball}+F_\mathrm{damp}",
                         yticklabelsvisible = true,
                         xticklabelsvisible = true)
            xlims!(ax, 0, 6)
            ylims!(ax, min(0.0, ymin) - 0.04 * yspan, ymax + 0.10 * yspan)

            for k in 1:6
                vlines!(ax, k; color=guide_color(st), linestyle=:dot, linewidth=0.8)
            end
            if haskey(curves, 0.0)
                cv = curves[0.0]
                lines!(ax, cv.t, cv.force; color=c0, linestyle=:dash, linewidth=1.4)
            end
            if haskey(curves, 0.0025)
                cv = curves[0.0025]
                lines!(ax, cv.t, cv.force; color=c25, linewidth=1.4)
            end

        end

        elems = Any[
            LineElement(color = c25, linewidth = 2),
            LineElement(color = c0, linestyle = :dash, linewidth = 1.5),
        ]
        labels = Any[L"\hat{\gamma}=0.0025", L"\hat{\gamma}=0"]
        add_legend(f[1, 2], st, elems, labels)

        f
    end
    return fig
end

function main(args)
    light = !isempty(args) && args[1] == "light"
    st = style(!light)
    mkpath(FIG_DIR)
    save_figure(build_nscan(st), "higherK_Nscan", st)
    save_figure(build_mscan(st), "higherK_mscan", st)
    save_figure(build_traces(st), "higherK_traces", st)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
