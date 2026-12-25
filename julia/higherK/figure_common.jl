# Shared paths, colors, text size and helpers for the figures and reports of the higher-order matching tests.
# The figures and reports write the damping dampHat as zeta, as the paper does.

const FIGURE_COMMON = true
isdefined(@__MODULE__, :peak_table) || include(joinpath(@__DIR__, "analysis.jl"))
using CairoMakie
using LaTeXStrings
using Printf
using Statistics

const REPO_DIR = normpath(joinpath(@__DIR__, "..", ".."))
const DATA_DIR = joinpath(REPO_DIR, "data", "higherK")
const FIG_DIR = joinpath(REPO_DIR, "figures", "higherK")

# Every text element prints at BODY_TEXT_PT when a figure drawn CANVAS_WIDTH units wide is included
# PRINT_WIDTH_PT wide: half the text width of a one-column page, or one column of a two-column page.
const CANVAS_WIDTH = 1000
const PRINT_WIDTH_PT = 246
const BODY_TEXT_PT = 10
const TEXT_SIZE = BODY_TEXT_PT * CANVAS_WIDTH / PRINT_WIDTH_PT

"""
    light_variant(args) -> Bool

`false` for the screen version (dark PNG, no argument) and `true` for the print version (light PDF, `light`).
Any other argument is an error, so a mistyped variant never writes the default figure.
"""
function light_variant(args)
    isempty(args) && return false
    args == ["light"] && return true
    error("unknown argument(s): " * join(args, " ") * "; give no argument (screen version) or `light` (print version)")
end

"""
    figure_style(light) -> NamedTuple

Colors of the screen version (dark background) or of the print version (white background).
"""
function figure_style(light::Bool)
    light && return (light=true, bg=RGBf(1, 1, 1), fg=RGBf(0, 0, 0), grid=RGBAf(0, 0, 0, 0.12),
                     guide=RGBAf(0, 0, 0, 0.6), faint=RGBAf(0, 0, 0, 0.35),
                     blue=RGBf(0.00, 0.45, 0.74), orange=RGBf(0.85, 0.37, 0.01),
                     purple=RGBf(0.49, 0.18, 0.56), green=RGBf(0.20, 0.55, 0.20))
    return (light=false, bg=RGBf(0.055, 0.065, 0.085), fg=RGBf(0.88, 0.90, 0.93),
            grid=RGBAf(0.88, 0.90, 0.93, 0.28), guide=RGBAf(0.88, 0.90, 0.93, 0.75),
            faint=RGBAf(0.88, 0.90, 0.93, 0.45),
            blue=RGBf(0.31, 0.76, 0.97), orange=RGBf(1.00, 0.72, 0.30),
            purple=RGBf(0.80, 0.45, 0.90), green=RGBf(0.45, 0.85, 0.55))
end

"""
    with_alpha(color, alpha)

The same color with the given opacity.
"""
with_alpha(color::RGBf, alpha) = RGBAf(color.r, color.g, color.b, alpha)

"""
    compact_number(value) -> String

The value as written in the scans, without a trailing `.0` (`1.0` gives `"1"`, `0.0025` stays `"0.0025"`).
"""
compact_number(value) = replace(string(value), r"\.0$" => "")

"""
    styled_axis(position, style; options...)

An `Axis` in the style's colors with every text element at `TEXT_SIZE`. `options` are passed on and override
these defaults.
"""
function styled_axis(position, style; options...)
    defaults = (backgroundcolor=style.bg, xgridcolor=style.grid, ygridcolor=style.grid,
        bottomspinecolor=style.fg, leftspinecolor=style.fg, topspinecolor=style.fg, rightspinecolor=style.fg,
        xtickcolor=style.fg, ytickcolor=style.fg, xticklabelcolor=style.fg, yticklabelcolor=style.fg,
        xlabelcolor=style.fg, ylabelcolor=style.fg, xlabelsize=TEXT_SIZE, ylabelsize=TEXT_SIZE,
        xticklabelsize=TEXT_SIZE, yticklabelsize=TEXT_SIZE)
    return Axis(position; merge(defaults, values(options))...)
end

"""
    latex_ticks(tick_values, digits)

Tick positions with LaTeX labels written to `digits` decimals.
"""
latex_ticks(tick_values, digits) =
    (collect(tick_values), [latexstring(@sprintf("%.*f", digits, tick_value)) for tick_value in tick_values])

"""
    running_median(values; half=4)

Median of each entry and its `half` neighbors on either side (fewer at the ends). NaN entries are skipped, and a
window with no finite entry gives NaN.
"""
function running_median(values; half::Int=4)
    smoothed = fill(NaN, length(values))
    for index in eachindex(values)
        window = filter(!isnan, values[max(1, index - half):min(length(values), index + half)])
        isempty(window) || (smoothed[index] = median(window))
    end
    return smoothed
end

"""
    contact_openings(times, gaps)

Times at which the ball leaves the top particle of the chain: the surface gap, negative while they touch,
goes from below zero to zero or above between two samples, and the later sample's time is returned.
"""
contact_openings(times, gaps) = [times[index] for index in 2:length(gaps) if gaps[index - 1] < 0 <= gaps[index]]

"""
    mass_scan_rows(data, col, chain_size, damping, time_step)

Row indices of one case of the ball-mass scan, sorted by ball mass.
"""
function mass_scan_rows(data, col, chain_size, damping, time_step)
    rows = findall((column(data, col, "N") .== chain_size) .& (column(data, col, "dampHat") .== damping) .&
                   (column(data, col, "dtMax") .== time_step))
    return rows[sortperm(column(data, col, "massHat")[rows])]
end

"""
    fix_pdf_date!(path)

Cairo stamps a PDF with the time it was written, so two renders of the same figure differ. This replaces the stamp
with a fixed date of the same length, which leaves every byte offset in the file valid and makes reruns
byte-identical. The PDF must be written as version 1.4, which keeps the stamp out of compressed streams.
"""
function fix_pdf_date!(path)
    bytes = read(path)
    key = Vector{UInt8}("/CreationDate (D:")
    hit = findfirst(key, bytes)
    @assert hit !== nothing "no creation date in $path"
    @assert findnext(key, bytes, last(hit) + 1) === nothing "more than one creation date in $path"
    date_start = last(hit) + 1                               # first of the 14 digits YYYYMMDDHHmmSS
    date_end = findnext(==(UInt8(')')), bytes, date_start) - 1
    zone_start = date_start + 14                             # time zone, as in -05'00
    @assert all(isdigit, Char.(bytes[date_start:(zone_start - 1)]))
    bytes[date_start:(zone_start - 1)] .= Vector{UInt8}("20000101000000")
    zone = String(bytes[zone_start:date_end])
    if occursin(r"^[+\-]\d\d'\d\d'?$", zone)
        bytes[zone_start:date_end] .= Vector{UInt8}(rpad("+00'00", length(zone), "'"))
    end
    write(path, bytes)
    return path
end

"""
    save_variant(figure, name, style) -> String

Writes `figures/higherK/<name>.png` (screen version, at twice the canvas size) or `<name>.pdf` (print version)
and returns the path.
"""
function save_variant(figure, name, style)
    mkpath(FIG_DIR)
    path = joinpath(FIG_DIR, name * (style.light ? ".pdf" : ".png"))
    if style.light
        save(path, figure; pdf_version="1.4")
        fix_pdf_date!(path)
    else
        save(path, figure; px_per_unit=2)
    end
    println("saved ", relpath(path, REPO_DIR))
    return path
end
