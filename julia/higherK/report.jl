# Prints the peak tables for the chain-size scan and the ball-mass scan.

include(joinpath(@__DIR__, "analysis.jl"))
using Printf

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "higherK"))

function print_chain_scan(path)
    data, col = read_table(path)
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

    println("Chain-size scan (curve: dtMax = 0.02, check: dtMax = Inf)")
    @printf("%6s %10s %9s %9s %8s %3s %6s %10s %9s %11s %3s %3s\n",
            "N", "e", "prom", "LamTurn", "T1/tr", "nC", "robust", "de",
            "N/Nref", "Lam/LamRef", "kN", "kL")

    for (s, d) in sort(unique(collect(zip(springHat, dampHat))))
        rows = findall(i -> springHat[i] == s && dampHat[i] == d, eachindex(N))
        fine = rows[dtMax[rows] .== 0.02]
        coarse = rows[isinf.(dtMax[rows])]
        fine = fine[sortperm(N[fine])]
        coarse = coarse[sortperm(N[coarse])]
        @assert N[fine] == N[coarse]

        x = N[fine]
        y = e[fine]
        ycheck = e[coarse]
        lam = lambda_turn.(tRoundTrip[fine], tFirst[fine], tTurn[fine])
        t1tr = contact_rounds.(tRoundTrip[fine], tFirst[fine], tOpen[fine])
        nC = nContacts[fine]

        peaks = peak_table(x, y, lam, ycheck)
        ref = reference_peak(peaks)

        println()
        if ref === nothing
            @printf("springHat = %.4g, dampHat = %.4g: no reference peak in window\n", s, d)
        else
            @printf("springHat = %.4g, dampHat = %.4g: reference peak N = %d, e = %.6f, LambdaTurn = %.4f\n",
                    s, d, Int(round(ref.x)), ref.e, ref.lambda)
        end

        for p in peaks
            if ref === nothing
                rN = NaN
                rL = NaN
                kN = 0
                kL = 0
            else
                rN = p.x / ref.x
                rL = p.lambda / ref.lambda
                kN = harmonic_label(rN)
                kL = harmonic_label(rL)
            end
            @printf("%6d %10.6f %9.6f %9.4f %8.4f %3d %6s %10.2e %9.4f %11.4f %3d %3d\n",
                    Int(round(p.x)), p.e, p.prominence, p.lambda, t1tr[p.index],
                    Int(round(nC[p.index])), string(p.robust), p.de, rN, rL, kN, kL)
        end

        t1single = [t1tr[p.index] for p in peaks if p.robust && nC[p.index] == 1]
        m, sd, cnt = spacing_stats(t1single)
        @printf("spacing of robust single-contact maxima in T1/tr: mean %.3f, std %.3f, from %d gaps\n",
                m, sd, cnt)
    end
end

function print_mass_scan(path)
    data, col = read_table(path)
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

    println()
    println("Ball-mass scan (curve: dtMax = 0.02, check: dtMax = 0.05)")
    @printf("%9s %10s %9s %9s %8s %3s %6s %10s %11s %3s\n",
            "massHat", "e", "prom", "LamTurn", "T1/tr", "nC", "robust", "de",
            "Lam/LamRef", "kL")

    for (n, d) in sort(unique(collect(zip(N, dampHat))))
        rows = findall(i -> N[i] == n && dampHat[i] == d, eachindex(massHat))
        fine = rows[dtMax[rows] .== 0.02]
        coarse = rows[dtMax[rows] .== 0.05]
        fine = fine[sortperm(massHat[fine])]
        coarse = coarse[sortperm(massHat[coarse])]
        @assert massHat[fine] == massHat[coarse]

        x = massHat[fine]
        y = e[fine]
        ycheck = e[coarse]
        lam = lambda_turn.(tRoundTrip[fine], tFirst[fine], tTurn[fine])
        t1tr = contact_rounds.(tRoundTrip[fine], tFirst[fine], tOpen[fine])
        nC = nContacts[fine]

        peaks = peak_table(x, y, lam, ycheck)
        ref = reference_peak(peaks)

        println()
        if ref === nothing
            @printf("N = %d, dampHat = %.4g: no reference peak in window\n", Int(round(n)), d)
        else
            @printf("N = %d, dampHat = %.4g: reference peak massHat = %.4f, e = %.6f, LambdaTurn = %.4f\n",
                    Int(round(n)), d, ref.x, ref.e, ref.lambda)
        end

        for p in peaks
            if ref === nothing
                rL = NaN
                kL = 0
            else
                rL = p.lambda / ref.lambda
                kL = harmonic_label(rL)
            end
            @printf("%9.4f %10.6f %9.6f %9.4f %8.4f %3d %6s %10.2e %11.4f %3d\n",
                    p.x, p.e, p.prominence, p.lambda, t1tr[p.index],
                    Int(round(nC[p.index])), string(p.robust), p.de, rL, kL)
        end

        t1single = [t1tr[p.index] for p in peaks if p.robust && nC[p.index] == 1]
        m, sd, cnt = spacing_stats(t1single)
        @printf("spacing of robust single-contact maxima in T1/tr: mean %.3f, std %.3f, from %d gaps\n",
                m, sd, cnt)
    end
end

print_chain_scan(joinpath(DATA_DIR, "Nscan.csv"))
print_mass_scan(joinpath(DATA_DIR, "mscan.csv"))
