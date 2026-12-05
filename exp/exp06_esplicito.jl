# EXP06_ESPLICITO  Stabilita' dello schema esplicito (theta = 0).
#
# Port di exp/exp06_esplicito.m. Call europea di Parametri(), Smax = 4E.
# Lo schema esplicito moltiplica a ogni passo per B = I + dt L, ed e'
# stabile se il raggio spettrale di B non supera 1, cioe' se
# dt <= 2 / |lambda_min(L)|. Si confronta questa soglia (calcolata con
# eigen sulla matrice dei nodi interni) con due stime:
# - locale nello strike: x = sig^2 E^2 dt / dS^2 <= 1;
# - su Smax, dove il coefficiente di diffusione e' massimo:
#   sig^2 Smax^2 dt / dS^2 <= 1.
#
# Parte 1 (NS = 101): errore massimo e in S0 al variare di Nt, raggio
# spettrale rho e crescita rho^(Nt - 1); profilo dell'errore di un run
# instabile confrontato con l'autovettore di lambda_min.
# Parte 2 (NS = 101, ..., 801): le tre soglie, il primo Nt con errore
# massimo sotto 1 (cercato per bisezione) e il confronto, a NS fisso, fra
# l'esplicito al limite di stabilita' e CN + Rannacher con
# Nt - 1 = (NS - 1)/4. La bisezione parte dall'ultimo Nt con crescita
# teorica rho^(Nt - 1) >= 1e20, per non ripetere run lunghi inutili.
#
# Salva fig/exp06_esplicito.png.

include("comuni.jl")
using LinearAlgebra: Tridiagonal, eigen

# autovalori di L sui nodi interni e soglie di stabilita' su Nt
function info_griglia(par, NS, Smax)
    dS = Smax / (NS - 1)
    Sv = (0:(NS-1)) * dS
    (; sig, r, q, E, T) = par
    g = r - q
    al = @. sig^2 * Sv^2 / (2 * dS^2) - g * Sv / (2 * dS)
    be = @. -sig^2 * Sv^2 / dS^2 - r
    ga = @. sig^2 * Sv^2 / (2 * dS^2) + g * Sv / (2 * dS)
    i = 2:(NS-1)
    L = Tridiagonal(al[i[2:end]], be[i], ga[i[1:(end-1)]])
    # al_i ga_i > 0: L e' simile a una matrice simmetrica, autovalori reali
    F = eigen(Matrix(L))
    lam = real(F.values)
    j = argmin(lam)
    return (
        lam=lam,
        vMin=real(F.vectors[:, j]),
        NtLoc=sig^2 * (E / dS)^2 * T + 1,
        NtMax=sig^2 * (Smax / dS)^2 * T + 1,
        NtRho=T * abs(lam[j]) / 2 + 1,
    )
end

# raggio spettrale di B = I + dt L
raggio(lam, dt) = maximum(l -> abs(1 + dt * l), lam)

# errore massimo sulla griglia; Inf se il run e' andato in overflow
# (errore_griglia scarterebbe i NaN prodotti da Inf - Inf)
function errore_max(par, NS, Nt, Smax)
    Sv, U = risolvi_theta(Call(), par, NS, Nt, Smax, 0)
    all(isfinite, U) || return Inf
    return errore_griglia(Sv, U, bs(Call(), :V, Sv, par), par.S0)[1]
end

# primo Nt in (lo, hi] con errore massimo < 1, per bisezione; si assume
# che con lo l'errore superi 1 e con hi no
function primo_stabile(par, NS, Smax, lo, hi)
    (errore_max(par, NS, lo, Smax) < 1 || errore_max(par, NS, hi, Smax) >= 1) &&
        error("exp06: bisezione non inizializzata correttamente (NS = $NS)")
    while hi - lo > 1
        mid = div(lo + hi, 2)
        if errore_max(par, NS, mid, Smax) < 1
            hi = mid
        else
            lo = mid
        end
    end
    return hi
end

# errore massimo su [E/2, 3E/2] e tempo (come in exp04)
function misura(par, NS, Nt, Smax, theta, nRann)
    t, (Sv, U) = tempo_minimo(() -> risolvi_theta(Call(), par, NS, Nt, Smax, theta; nRann))
    return errore_vicino(U, bs(Call(), :V, Sv, par), Sv, par.E), t
end

function exp06_esplicito()
    par = Parametri()
    E = par.E
    Smax = 4 * E

    # Parte 1: NS = 101, Nt variabile
    NS = 101
    S = info_griglia(par, NS, Smax)
    NtV = [50:10:800; 806; 807; 820:20:1000]
    n = length(NtV)
    eMax = zeros(n)
    eS0 = zeros(n)
    rho = zeros(n)
    for (j, Nt) in enumerate(NtV)
        Sv, U = risolvi_theta(Call(), par, NS, Nt, Smax, 0)
        eMax[j], eS0[j] = errore_griglia(Sv, U, bs(Call(), :V, Sv, par), par.S0)
        rho[j] = raggio(S.lam, par.T / (Nt - 1))
    end

    @printf("\nEsplicito, call, NS = %d: soglie su Nt\n", NS)
    @printf("  strike (x <= 1):          Nt >= %.1f\n", S.NtLoc)
    @printf("  Smax:                     Nt >= %.1f\n", S.NtMax)
    @printf("  raggio spettrale (esatta): Nt >= %.1f\n", S.NtRho)
    @printf("\n%6s %10s %12s %12s %12s %10s\n", "Nt", "rho", "rho^(Nt-1)", "err. max",
        "err. S0", "S(err.max)")
    for Nt in [60, 200, 400, 600, 700, 750, 780, 790, 800, 806, 807, 900, 1000]
        j = findfirst(==(Nt), NtV)
        Sv, U = risolvi_theta(Call(), par, NS, Nt, Smax, 0)
        im = argmax(abs.(U - bs(Call(), :V, Sv, par)))
        @printf("%6d %10.6f %12.3e %12.3e %12.3e %10g\n", Nt, rho[j], rho[j]^(Nt - 1),
            eMax[j], eS0[j], Sv[im])
    end

    # profilo di un run instabile vicino alla soglia
    NtProf = 780
    Sv, U = risolvi_theta(Call(), par, NS, NtProf, Smax, 0)
    eProf = abs.(U - bs(Call(), :V, Sv, par))
    v = zeros(NS)
    v[2:(NS-1)] = abs.(S.vMin)
    v *= maximum(eProf) / maximum(v)  # autovettore scalato sul massimo dell'errore
    iv = argmax(v)
    @printf("\nAutovettore di lambda_min: massimo in S = %g, ", Sv[iv])
    @printf("modulo relativo in S = E: %.1e\n", v[findfirst(==(E), Sv)] / maximum(v))

    # gli errori coprono 200 ordini di grandezza: si disegna log10 su asse
    # lineare, come nel progetto MATLAB
    f = Figure(; size=(1000, 400))
    ax = Axis(f[1, 1]; xlabel=rich("N", subscript("t")),
        ylabel=rich("log", subscript("10"), " errore"),
        title="Esplicito, NS = $NS")
    scatterlines!(ax, NtV, log10.(eMax); markersize=5, label="massimo")
    scatterlines!(ax, NtV, log10.(eS0); marker=:rect, markersize=5,
        label=rich("in S", subscript("0"), " = E"))
    vlines!(ax, [S.NtLoc]; color=:black, linestyle=:dot, label="soglia nello strike")
    vlines!(ax, [S.NtMax]; color=:black, linestyle=:dash,
        label=rich("stima su S", subscript("max")))
    vlines!(ax, [S.NtRho]; color=:black, label="soglia esatta")
    ylims!(ax, -3, 200)
    axislegend(ax; position=:rt)
    ax = Axis(f[1, 2]; xlabel="S", ylabel=rich("log", subscript("10"), " |errore|"),
        title="Dove nasce l'instabilita'")
    scatterlines!(ax, Sv, log10.(max.(eProf, 1e-20)); markersize=5,
        label="errore, Nt = $NtProf")
    lines!(ax, Sv, log10.(max.(v, 1e-20)); color=Makie.wong_colors()[2],
        label=rich("autovettore di \u03bb", subscript("min"), " (scalato)"))
    ylims!(ax, -20, 16)
    axislegend(ax; position=:lt)
    salva_figura(f, "exp06_esplicito.png")

    # Parte 2: soglie al variare di NS, e costo dell'esplicito
    NSV = [101, 201, 401, 801]
    m = length(NSV)
    soglie = zeros(m, 4)  # strike, Smax, esatta, primo Nt con errore max < 1
    conf = zeros(m, 6)  # esplicito: Nt, errore, tempo; CN + R: Nt, errore, tempo
    risolvi_theta(Call(), par, 101, 26, Smax, 0)  # compilazione
    for (i, NS) in enumerate(NSV)
        S = info_griglia(par, NS, Smax)
        soglie[i, 1:3] = [S.NtLoc, S.NtMax, S.NtRho]
        # estremo sinistro della bisezione: l'ultimo Nt con crescita
        # teorica rho^(Nt - 1) >= 1e20, sicuramente instabile (controllato
        # in primo_stabile)
        NtC = ceil(Int, S.NtLoc):floor(Int, S.NtRho)
        cresc = [(Nt - 1) * log10(raggio(S.lam, par.T / (Nt - 1))) for Nt in NtC]
        lo = NtC[findlast(>=(20), cresc)]
        soglie[i, 4] = primo_stabile(par, NS, Smax, lo, ceil(Int, S.NtRho))
        NtEsp = ceil(Int, S.NtRho)
        eE, tE = misura(par, NS, NtEsp, Smax, 0, 0)
        NtCN = div(NS - 1, 4) + 1
        eC, tC = misura(par, NS, NtCN, Smax, 0.5, 2)
        conf[i, :] = [NtEsp, eE, tE, NtCN, eC, tC]
    end

    @printf("\nEsplicito, call: soglie su Nt (stabile se Nt >= soglia)\n")
    @printf("%6s %10s %10s %10s %10s %12s %12s\n", "NS", "strike", "Smax", "esatta",
        "err.max<1", "esatta/Smax", "esatta/strike")
    for i in 1:m
        @printf("%6d %10.1f %10.1f %10.1f %10d %12.3f %12.1f\n", NSV[i], soglie[i, 1:3]...,
            soglie[i, 4], soglie[i, 3] / soglie[i, 2], soglie[i, 3] / soglie[i, 1])
    end

    @printf("\nEsplicito al limite di stabilita' e CN + Rannacher (nR = 2), ")
    @printf("errore massimo su [E/2, 3E/2]\n")
    @printf("%6s | %8s %11s %9s | %8s %11s %9s\n", "NS", "Nt", "errore", "tempo", "Nt",
        "errore", "tempo")
    for i in 1:m
        @printf("%6d | %8d %11.3e %9.4f | %8d %11.3e %9.4f\n", NSV[i], conf[i, :]...)
    end
end

exp06_esplicito()
