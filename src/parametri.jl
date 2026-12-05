"""
    Parametri(; S0, E, sig, r, q, T)

Dati del problema test (gli stessi di `dati.m` del laboratorio e di
`parametri.m` nel progetto MATLAB). Ogni campo ha un valore di default,
quindi `Parametri()` da' il problema test e `Parametri(sig = 0.2)` lo
modifica in un solo campo.

Campi:

- `S0`: prezzo corrente del sottostante
- `E`: strike
- `sig`: volatilita'
- `r`: tasso di interesse privo di rischio
- `q`: rateo di dividendo (`qdiv` nel laboratorio)
- `T`: tempo alla scadenza (`T - t0` nel laboratorio, con `t0 = 0`)

Il tipo dei campi e' un parametro `R`: oltre a `Float64` vanno bene
`BigFloat` o i numeri duali della differenziazione automatica (per
esempio con `sig` duale si ottiene la Vega). I valori passati vengono
promossi a un tipo comune.
"""
Base.@kwdef struct Parametri{R<:Real}
    S0::R = 100.0
    E::R = 100.0
    sig::R = 0.3
    r::R = 0.05
    q::R = 0.03
    T::R = 1.0
end

# promozione a un tipo comune: Parametri(sig = big"0.3") da' Parametri{BigFloat}
Parametri(S0::Real, E::Real, sig::Real, r::Real, q::Real, T::Real) =
    Parametri(promote(S0, E, sig, r, q, T)...)

"""
    Parametri(par::Parametri; campi...)

Copia di `par` con i `campi` indicati cambiati, per esempio
`Parametri(par; sig = par.sig + h)`. Corrisponde a `ps = par; ps.sig = ...`
in MATLAB, ma senza modificare `par`: la struttura e' immutabile.
"""
function Parametri(par::Parametri; campi...)
    vecchi = (f => getfield(par, f) for f in fieldnames(Parametri))
    return Parametri(; vecchi..., campi...)
end
