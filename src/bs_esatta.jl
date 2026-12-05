# Tipi di opzione: al posto dello switch su una stringa ('call', 'put',
# 'binaria') di bs_esatta.m, ogni tipo ha il suo metodo (multiple
# dispatch). Aggiungere un'opzione vuol dire aggiungere un tipo e un
# metodo, senza toccare il codice esistente.

"""Opzione europea; i sottotipi sono `Call`, `Put` e `Binaria`."""
abstract type Opzione end

"""Call europea: paga `max(S(T) - E, 0)`."""
struct Call <: Opzione end

"""Put europea: paga `max(E - S(T), 0)`."""
struct Put <: Opzione end

"""Binaria cash-or-nothing call: paga 1 se `S(T) > E`, 0 altrimenti."""
struct Binaria <: Opzione end

# nel broadcasting un'opzione e' uno scalare: bs_esatta.(Call(), S, ...)
Base.broadcastable(opz::Opzione) = Ref(opz)

# funzione di ripartizione e densita' della normale standard
Ncdf(x) = erfc(-x / sqrt(2)) / 2
npdf(x) = exp(-x^2 / 2) / sqrt(2 * oftype(x, pi))

"""
    bs_esatta(opz::Opzione, S, par::Parametri, tau = par.T)

Prezzo e greche esatte nel modello di Black-Scholes, in un singolo
valore `S >= 0` del sottostante, con tempo alla scadenza `tau > 0`.
Restituisce una named tuple `(V, Delta, Gamma, Theta, Vega, Rho)`; la
Rho (derivata rispetto a `r`) non c'e' in `bs_esatta.m`.

Theta e' la derivata rispetto al tempo di calendario `t` (non rispetto a
`tau`): `Theta = dV/dt = -dV/dtau`.

La funzione e' scalare: su un vettore di prezzi si usa il broadcasting,
`bs_esatta.(Call(), S, Ref(par))` (`Ref` tiene fisso `par`; per
l'opzione lo fa `Base.broadcastable`). In MATLAB invece la funzione
deve gestire da se' i vettori e la maschera dei nodi con `S = 0`.
"""
function bs_esatta(opz::Opzione, S::Real, par::Parametri, tau::Real=par.T)
    S > 0 || return limite_zero(opz, par, tau)
    (; E, sig, r, q) = par
    st = sig * sqrt(tau)
    d1 = (log(S / E) + (r - q + sig^2 / 2) * tau) / st
    d2 = d1 - st
    eq = exp(-q * tau)
    er = exp(-r * tau)
    return greche(opz, S, E, sig, r, q, tau, st, d1, d2, eq, er)
end

function greche(::Call, S, E, sig, r, q, tau, st, d1, d2, eq, er)
    thetaVol = -S * eq * npdf(d1) * sig / (2 * sqrt(tau))
    return (
        V=S * eq * Ncdf(d1) - E * er * Ncdf(d2),
        Delta=eq * Ncdf(d1),
        Gamma=eq * npdf(d1) / (S * st),
        Theta=thetaVol + q * S * eq * Ncdf(d1) - r * E * er * Ncdf(d2),
        Vega=S * eq * npdf(d1) * sqrt(tau),
        Rho=tau * E * er * Ncdf(d2),
    )
end

function greche(::Put, S, E, sig, r, q, tau, st, d1, d2, eq, er)
    thetaVol = -S * eq * npdf(d1) * sig / (2 * sqrt(tau))
    return (
        V=E * er * Ncdf(-d2) - S * eq * Ncdf(-d1),
        Delta=eq * (Ncdf(d1) - 1),
        Gamma=eq * npdf(d1) / (S * st),
        Theta=thetaVol - q * S * eq * Ncdf(-d1) + r * E * er * Ncdf(-d2),
        Vega=S * eq * npdf(d1) * sqrt(tau),
        Rho=(-tau * E * er * Ncdf(-d2)),
    )
end

function greche(::Binaria, S, E, sig, r, q, tau, st, d1, d2, eq, er)
    return (
        V=er * Ncdf(d2),
        Delta=er * npdf(d2) / (S * st),
        Gamma=(-er * npdf(d2) * d1 / (S^2 * st^2)),
        Theta=r * er * Ncdf(d2) + er * npdf(d2) * (d1 / (2 * tau) - (r - q) / st),
        Vega=(-er * npdf(d2) * d1 / sig),
        Rho=(-tau * er * Ncdf(d2) + er * npdf(d2) * sqrt(tau) / sig),
    )
end

# nodo S = 0: limiti delle formule (le greche non indicate valgono 0)
function limite_zero(::Opzione, par, tau)
    z = zero(promote_type(typeof(par.E), typeof(tau)))
    return (V=z, Delta=z, Gamma=z, Theta=z, Vega=z, Rho=z)
end

function limite_zero(::Put, par, tau)
    (; E, r, q) = par
    z = limite_zero(Call(), par, tau)
    er = exp(-r * tau)
    return merge(z, (V=E * er, Delta=(-exp(-q * tau)), Theta=r * E * er, Rho=(-tau * E * er)))
end
