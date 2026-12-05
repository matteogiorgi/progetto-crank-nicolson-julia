# etichetta dei numeri duali usati da greche_ad (evita di confonderli
# con quelli di altre derivate annidate)
struct TagGreche end

"""
    greche_ad(opz, par, NS, Nt, Smax, theta; kw...)

Prezzo e greche dalla soluzione del theta-schema su tutta la griglia;
restituisce la named tuple `(Svet, V, Delta, Gamma, Theta, Vega, Rho)`
di vettori, uno per nodo. Argomenti e parole chiave come in
[`risolvi_theta`](@ref).

- `Vega`, `Rho` e `Theta` sono derivate rispetto ai parametri `sig`,
  `r` e `T`, calcolate con la differenziazione automatica in modo
  forward (ForwardDiff): `risolvi_theta` gira una volta sola con numeri
  duali a tre componenti, che portano con se' le tre derivate
  attraverso payoff, condizioni al contorno, Rannacher e Thomas. Sono
  le derivate esatte (a meno dell'arrotondamento) della soluzione
  discreta, senza passo da scegliere; Theta e' `-dV/dT`, cioe' la
  derivata rispetto al tempo di calendario, come in `bs_esatta`.
- `Delta` e `Gamma` sono derivate rispetto a S, che e' la variabile
  della griglia e non un parametro: restano le differenze centrate di
  [`greche_griglia`](@ref) (`NaN` nei due nodi di bordo).

Il solutore non sa nulla dei numeri duali: funziona perche' e' scritto
per un tipo numerico generico. In MATLAB le stesse greche richiedono
due risoluzioni per parametro (differenze finite centrate) e la scelta
del passo.
"""
function greche_ad(opz::Opzione, par::Parametri, NS::Integer, Nt::Integer, Smax::Real,
    theta::Real; kw...)
    D = ForwardDiff.Dual{TagGreche}
    pd = Parametri(par;
        sig=D(par.sig, 1, 0, 0),
        r=D(par.r, 0, 1, 0),
        T=D(par.T, 0, 0, 1))
    Sd, Ud = risolvi_theta(opz, pd, NS, Nt, Smax, theta; kw...)

    Svet = ForwardDiff.value.(Sd)
    V = ForwardDiff.value.(Ud)
    Delta, Gamma = greche_griglia(Svet, V)
    Vega = [ForwardDiff.partials(u, 1) for u in Ud]
    Rho = [ForwardDiff.partials(u, 2) for u in Ud]
    Theta = [-ForwardDiff.partials(u, 3) for u in Ud]
    return (; Svet, V, Delta, Gamma, Theta, Vega, Rho)
end
