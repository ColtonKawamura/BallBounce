# Shared definitions for the peak analysis of the higherK scans.

using DelimitedFiles

"""
    read_table(path) -> (data, col)

Read a CSV file with a header line into a Float64 matrix `data`. `col` maps
each column name to its column index. "NaN" and "Inf" cells parse to NaN and
Inf.
"""
function read_table(path)
    raw, header = readdlm(path, ',', String; header=true)
    col = Dict{String, Int}()
    for j in eachindex(header)
        col[strip(string(header[j]))] = j
    end
    data = Matrix{Float64}(undef, size(raw))
    for j in axes(raw, 2), i in axes(raw, 1)
        data[i, j] = parse(Float64, strip(raw[i, j]))
    end
    return data, col
end

"""
    column(data, col, name) -> Vector{Float64}

Return the named column of a table read by `read_table`.
"""
column(data, col, name) = data[:, col[name]]

# Round trip over the compression time.
lambda_turn(tRoundTrip, tFirst, tTurn) = tRoundTrip / (tTurn - tFirst)

# Round trip over the first continuous contact.
lambda_first(tRoundTrip, tFirst, tOpen) = tRoundTrip / (tOpen - tFirst)

# First continuous contact measured in round trips (T1/tr).
contact_rounds(tRoundTrip, tFirst, tOpen) = (tOpen - tFirst) / tRoundTrip

"""
    spacing_stats(t1) -> (mean, std, count)

Sort the values, take the differences between neighbors, and return the mean,
the sample standard deviation and the number of differences. The mean and
standard deviation are NaN when there are no differences; the standard
deviation is NaN when there is one.
"""
function spacing_stats(t1)
    v = sort([x for x in t1 if !isnan(x)])
    count = length(v) - 1
    if count <= 0
        return (NaN, NaN, 0)
    end
    d = diff(v)
    m = sum(d) / count
    if count == 1
        return (m, NaN, 1)
    end
    s = sqrt(sum((x - m)^2 for x in d) / (count - 1))
    return (m, s, count)
end

"""
    local_maxima(y) -> Vector{Int}

Indices of the interior local maxima of `y`, ignoring NaN entries: drop the
NaN entries, find interior maxima of what remains in order, and return the
indices into the original vector.
"""
function local_maxima(y)
    idx = findall(!isnan, y)
    vals = y[idx]
    peaks = Int[]
    for k in 2:(length(vals) - 1)
        if vals[k] > vals[k - 1] && vals[k] > vals[k + 1]
            push!(peaks, idx[k])
        end
    end
    return peaks
end

"""
    prominence(y, i) -> Float64

Prominence of the peak at index `i`: `y[i]` minus the higher of its two bases.
The left base is the minimum of `y` between `i` and the nearest point to the
left that is higher than `y[i]` (or the left end when there is none); the
right base is defined the same way. NaN entries are ignored.
"""
function prominence(y, i)
    yi = y[i]
    left = yi
    for j in (i - 1):-1:1
        v = y[j]
        isnan(v) && continue
        v > yi && break
        left = min(left, v)
    end
    right = yi
    for j in (i + 1):length(y)
        v = y[j]
        isnan(v) && continue
        v > yi && break
        right = min(right, v)
    end
    return yi - max(left, right)
end

"""
    peak_table(x, y, lam, ycheck)

Return one NamedTuple `(index, x, e, prominence, lambda, robust, de)` per
local maximum of `y`. `ycheck` is the same curve at the other time step on the
same `x` grid. `robust` is true when `ycheck` has a local maximum at index - 1,
index or index + 1. `de = abs(y[index] - ycheck[index])`, NaN when either entry
is NaN.
"""
function peak_table(x, y, lam, ycheck)
    peaks = NamedTuple{(:index, :x, :e, :prominence, :lambda, :robust, :de),
                       Tuple{Int, Float64, Float64, Float64, Float64, Bool, Float64}}[]
    check = local_maxima(ycheck)
    for i in local_maxima(y)
        robust = any(k -> abs(k - i) <= 1, check)
        de = abs(y[i] - ycheck[i])
        push!(peaks, (index=i, x=Float64(x[i]), e=y[i],
                      prominence=prominence(y, i), lambda=Float64(lam[i]),
                      robust=robust, de=de))
    end
    return peaks
end

"""
    reference_peak(peaks; window=(0.7, 1.2))

The robust peak with the largest `e` whose `lambda` lies in `window`, or
`nothing` when there is none.
"""
function reference_peak(peaks; window=(0.7, 1.2))
    best = nothing
    for p in peaks
        p.robust || continue
        (window[1] <= p.lambda <= window[2]) || continue
        if best === nothing || p.e > best.e
            best = p
        end
    end
    return best
end

"""
    harmonic_label(ratio; kmax=5, tol=0.1) -> Int

The `k` in `1:kmax` with `abs(ratio - 1/k) <= tol/k`, else 0.
"""
function harmonic_label(ratio; kmax=5, tol=0.1)
    for k in 1:kmax
        if abs(ratio - 1 / k) <= tol / k
            return k
        end
    end
    return 0
end
