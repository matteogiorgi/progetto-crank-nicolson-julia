# EXP04_EFFICIENZA  Errore contro tempo di calcolo: implicito, CN, CN +
# Rannacher.
#
# Port di exp/exp04_efficienza.m. Call europea di Parametri(), Smax = 4E.
# Per ogni schema si provano tutte le combinazioni di NS e Nt di una
# griglia di valori e si tiene la frontiera di Pareto: per ogni tempo, il
# minimo errore ottenibile con un tempo non superiore. Cosi' ogni schema
# e' giudicato con le griglie che gli convengono di piu', senza fissare a
# priori il legame fra Nt e NS.
#
# Errori: massimo su [E/2, 3E/2] del prezzo e del Gamma.
# Tempo: minimo su nRip esecuzioni dell'intero risolvi_theta (vedi
# tempo_minimo in comuni.jl), dopo una prima chiamata che compila.
# Nt arriva a 25601 solo per l'implicito: per CN l'errore raggiunge
# quello in S (NS <= 3201) gia' con Nt = 801, e i punti con Nt > 3201 non
# entrerebbero nella frontiera.
# Si stampa anche il costo nodi-passo NS * (Nt - 1), indipendente dalla
# macchina, e il tempo per nodo-passo, da confrontare con Octave.
#
# Stampa, per alcune tolleranze, la griglia piu' economica di ogni
# schema, per tempo e per nodi-passo; salva fig/exp04_efficienza.png.

include("comuni.jl")

# indici della frontiera di Pareto: ordinati per tempo crescente, si
# tiene un punto solo se ha errore minore di tutti quelli piu' veloci
function fronte(t, e)
    idx = Int[]
    eMin = Inf
    for j in sortperm(t)
        isnan(t[j]) && continue
        if e[j] < eMin
            push!(idx, j)
            eMin = e[j]
        end
    end
    return idx
end

# per ogni tolleranza e schema, fra le griglie con errore <= tol, quella
# di tempo minimo (criterio = :tempo) o di costo minimo (:costo); stampa
# tempo, griglia (NS, Nt) e costo in nodi-passo, "-" se nessuna griglia
# provata arriva alla tolleranza
function stampa_tolleranze(cosa, tolV, err, criterio, D)
    @printf("\nErrore sul %s <= tol: griglia di %s minimo\n", cosa, criterio)
    @printf("%8s", "tol")
    foreach(nome -> @printf(" | %-34s", nome), D.nomi)
    println()
    for tol in tolV
        @printf("%8.0e", tol)
        for s in eachindex(D.nomi)
            ok = findall(j -> err[j, s] <= tol && !isnan(D.tempo[j, s]), axes(err, 1))
            if isempty(ok)
                @printf(" | %-34s", "-")
                continue
            end
            chiave = criterio === :tempo ? D.tempo[ok, s] : D.costo[ok]
            j = ok[argmin(chiave)]
            griglia = "($(D.gNS[j]), $(D.gNt[j]))"
            @printf(" | %8.3f s %-13s %9.2e", D.tempo[j, s], griglia, D.costo[j])
        end
        println()
    end
end

function exp04_efficienza()
    par = Parametri()
    E = par.E
    Smax = 4 * E
    nomi = [sc.nome for sc in SCHEMI]
    NtMax = [25601, 3201, 3201]  # Nt massimo per schema
    ns = length(SCHEMI)

    NSV = [101, 201, 401, 801, 1601, 3201]
    NtV = [26, 51, 101, 201, 401, 801, 1601, 3201, 6401, 12801, 25601]
    gNS = vec([NS for NS in NSV, Nt in NtV])
    gNt = vec([Nt for NS in NSV, Nt in NtV])
    np = length(gNS)

    # prima chiamata: compilazione, esclusa dalle misure
    risolvi_theta(Call(), par, 101, 26, Smax, 0.5; nRann=2)

    tempo = fill(NaN, np, ns)  # NaN: griglia non provata
    eV = fill(NaN, np, ns)
    eG = fill(NaN, np, ns)
    for (s, sc) in enumerate(SCHEMI), p in 1:np
        gNt[p] > NtMax[s] && continue
        t, (Sv, U) = tempo_minimo(() ->
            risolvi_theta(Call(), par, gNS[p], gNt[p], Smax, sc.theta; nRann=sc.nRann))
        tempo[p, s] = t
        _, G = greche_griglia(Sv, U)
        eV[p, s] = errore_vicino(U, bs(Call(), :V, Sv, par), Sv, E)
        eG[p, s] = errore_vicino(G, bs(Call(), :Gamma, Sv, par), Sv, E)
    end
    costo = gNS .* (gNt .- 1)

    # tempo per nodo-passo, sui run piu' lunghi (dove pesa meno il resto)
    lunghi = findall(costo .>= 1e7)
    @printf("\nTempo per nodo-passo (run con almeno 1e7 nodi-passo)\n")
    for (s, nome) in enumerate(nomi)
        r = filter(p -> !isnan(tempo[p, s]), lunghi)
        @printf("%-16s %6.2f ns\n", nome, 1e9 * minimum(tempo[r, s] ./ costo[r]))
    end

    # Tabelle: griglia piu' economica per raggiungere una tolleranza,
    # scelta per tempo minimo (dipende dalla macchina) e per costo minimo
    # in nodi-passo (riproducibile)
    D = (; tempo, costo, gNS, gNt, nomi)
    tolV = [1e-3, 3e-4, 1e-4, 3e-5]
    stampa_tolleranze("prezzo", tolV, eV, :tempo, D)
    stampa_tolleranze("prezzo", tolV, eV, :costo, D)
    tolG = [1e-5, 1e-6, 1e-7]
    stampa_tolleranze("Gamma", tolG, eG, :tempo, D)
    stampa_tolleranze("Gamma", tolG, eG, :costo, D)

    # Figura: frontiere di Pareto
    f = Figure(; size=(1100, 420))
    etichette = ["errore massimo sul prezzo", "errore massimo sul \u0393"]
    for (q, err) in enumerate((eV, eG))
        ax = Axis(f[1, q]; xscale=log10, yscale=log10, xlabel="tempo di calcolo [s]",
            ylabel=etichette[q])
        for (s, nome) in enumerate(nomi)
            idx = fronte(tempo[:, s], err[:, s])
            scatterlines!(ax, tempo[idx, s], err[idx, s]; label=nome)
        end
        q == 1 && axislegend(ax; position=:lb)
    end
    salva_figura(f, "exp04_efficienza.png")
end

exp04_efficienza()
