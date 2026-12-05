# Crank-Nicolson e greche per Black-Scholes, in Julia

Replica in Julia del progetto `progetto-crank-nicolson/` (MATLAB/Octave):
stesso problema test, stessi esperimenti, per mostrare le differenze
fra i due linguaggi e cosa Julia permette di fare meglio.

## Struttura

```text
main.jl                 punto di ingresso: test, poi esperimenti
Project.toml            pacchetto CrankNicolson e dipendenze
src/
  CrankNicolson.jl      modulo: include i file seguenti
  parametri.jl          dati del problema test (struttura immutabile)
  bs_esatta.jl          prezzo e greche esatte: call, put, binaria
  thomas.jl             algoritmo di Thomas (thomas, thomas! in-place)
  risolvi_theta.jl      solutore theta-schema, con smoothing di Rannacher
  griglia.jl            errore_griglia, greche_griglia
  greche_ad.jl          Theta, Vega, Rho con differenziazione automatica
  stampa_tabella.jl     tabella di errori e rapporti
test/runtests.jl        controlli di correttezza
exp/                    esperimenti, con un ambiente proprio (CairoMakie)
  Project.toml
  comuni.jl             codice comune: schemi, salva_figura, tempi
  exp01_convergenza.jl  ... exp06_esplicito.jl: port degli exp*.m
  exp07_greche_ad.jl    greche con AD (nuovo, senza equivalente MATLAB)
fig/                    figure generate (non versionate)
```

## Uso

Dalla cartella del progetto. Tutto, test ed esperimenti (circa 5
minuti, in buona parte compilazione di CairoMakie, una volta per
esperimento):

```sh
julia main.jl
```

Solo i test:

```sh
julia --project -e 'using Pkg; Pkg.test()'
```

Un solo esperimento (la prima volta va installato l'ambiente di `exp/`,
che richiede Julia 1.11 o successivo per `[sources]`):

```sh
julia --project=exp -e 'using Pkg; Pkg.instantiate()'
julia --project=exp exp/exp02_greche.jl
```

## Confronto con MATLAB

Fatto finora:

- **stessi risultati**: con theta = 1 il solutore ritrova i valori di
  `risolvifdthomas.m` del laboratorio entro 1e-12, e le tabelle degli
  esperimenti exp01-exp06 coincidono con quelle MATLAB in ogni cifra
  stampata. Fanno eccezione solo i tempi e l'errore in S0 di tre run
  instabili dell'esplicito (exp06), dove la soluzione cresce fino a
  1e190 e con lei le differenze di arrotondamento;
- **multiple dispatch**: `Call`, `Put`, `Binaria` sono tipi; payoff,
  condizioni al contorno e formule chiuse sono metodi, al posto degli
  `switch` su stringhe;
- **funzioni scalari e broadcasting**: `bs_esatta` lavora su un solo S
  e si applica ai vettori con `bs_esatta.(Call(), S, Ref(par))`;
- **codice generico sul tipo numerico**: lo stesso Thomas risolve in
  `Float64`, in `BigFloat` e in aritmetica razionale esatta;
- **cicli compilati**: Thomas scritto con un ciclo e' il risolutore di
  default (in Octave conveniva il backslash). Il solutore impiega circa
  10 ns per nodo-passo; a parita' di griglia e' da 6 a 20 volte piu'
  veloce della versione Octave (exp04: l'implicito con 8e7 nodi-passo
  impiega 0.9 s contro 9.1 s) e oltre 100 volte per l'esplicito (exp06:
  0.03 s contro 3.8 s con NS = 801). Le tabelle di exp04 scelte per
  costo in nodi-passo, indipendenti dalla macchina, coincidono con
  quelle MATLAB;
- **ciclo temporale senza allocazioni**, verificato da un test; per
  ottenerlo serve una "function barrier" (`avanza!`), perche' il tipo
  dei passi dipende da un valore noto solo a runtime;
- **greche con differenziazione automatica** (ForwardDiff): una sola
  risoluzione con numeri duali da' Theta, Vega e Rho su tutta la
  griglia, derivate esatte dello schema discreto. Convergono alle
  esatte con ordine 2 (exp07); rispetto alle differenze finite non c'e'
  un passo da scegliere e il costo e' minore (circa 0.9 ms contro 2.5
  ms delle sei risoluzioni, con NS = 401 e Nt = 101);
- **ambiente riproducibile**: `Project.toml` e `Manifest.toml` fissano
  le versioni delle dipendenze, separate per pacchetto ed esperimenti.

Da fare:

- schemi come tipi (esplicito, implicito, CN, Rannacher);
- tempi misurati con BenchmarkTools.jl.
