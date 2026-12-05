"""
    errore_griglia(Svet, Unum, Uesatta, S0)

Errore massimo sulla griglia e errore nel punto `S0`; restituisce
`(eMax, eS0)`.

- `eMax`: `max_i |Unum_i - Uesatta_i|` sui nodi dove entrambi sono
  definiti (non `NaN`); e' la misura di errore di `risolvifdthomas.m`
  del laboratorio
- `eS0`: `|Unum - Uesatta|` nel nodo `S0` (`S0` deve essere un nodo)
"""
function errore_griglia(Svet, Unum, Uesatta, S0)
    eMax = maximum(abs(u - v) for (u, v) in zip(Unum, Uesatta) if !isnan(u) && !isnan(v))

    dist, i0 = findmin(s -> abs(s - S0), Svet)
    dist > 1e-10 * max(1, abs(S0)) &&
        throw(ArgumentError("errore_griglia: S0 = $S0 non e' un nodo della griglia"))
    eS0 = abs(Unum[i0] - Uesatta[i0])
    return eMax, eS0
end

"""
    greche_griglia(Svet, U)

Delta e Gamma dalla soluzione su griglia uniforme; restituisce
`(Delta, Gamma)`.

Differenze centrate nei nodi interni (le stesse della PDE):

    Delta_i = (U_{i+1} - U_{i-1}) / (2 dS)
    Gamma_i = (U_{i+1} - 2 U_i + U_{i-1}) / dS^2

Nei due nodi di bordo il valore e' `NaN`.
"""
function greche_griglia(Svet, U)
    dS = Svet[2] - Svet[1]
    n = length(U)
    Delta = fill(oftype(U[1] / dS, NaN), n)
    Gamma = similar(Delta)
    fill!(Gamma, NaN)
    for i in 2:(n-1)
        Delta[i] = (U[i+1] - U[i-1]) / (2 * dS)
        Gamma[i] = (U[i+1] - 2 * U[i] + U[i-1]) / dS^2
    end
    return Delta, Gamma
end
