# `igrm_eirksson`: niestacjonarny model 3D

Ten katalog zawiera problemową warstwę niestacjonarnego iGRM. Korzysta ona
bezpośrednio z istniejących `Initialize_igrm`, `MultiStep`, kierunkowych
solverów MPI/MUMPS i pętli OpenMP; nie zawiera kopii ani zastępczego solvera
silnika.

## Model

Na \(\Omega=[0,1]^3\) rozwiązujemy

\[
 u_t-\varepsilon\Delta u+\boldsymbol\beta\cdot\nabla u=f,
 \qquad \varepsilon=0.01,\quad \boldsymbol\beta=(1,0,0),
\]

z rozwiązaniem manufactured

\[
 u(x,y,z,t)=\sin(\pi t)\sin(\pi x)\sin(\pi y)\sin(\pi z).
\]

Stan początkowy jest zerowy, a ślad rozwiązania dokładnego znika na sześciu
ścianach. Dla \(S=\sin(\pi x)\sin(\pi y)\sin(\pi z)\):

\[
 f=\pi\cos(\pi t)S+3\varepsilon\pi^2\sin(\pi t)S
   +\pi\sin(\pi t)\cos(\pi x)\sin(\pi y)\sin(\pi z).
\]

Czynnik `3` pochodzi z trzech składowych laplasjanu. Referencja C++ jest 2D;
ten model jest jej matematycznym rozszerzeniem, a nie odnalezioną wersją C++
3D. Nie wykonano porównania z uruchomionym programem C++.

## Schematy dostępne przez silnik

Niech \(D_i\) oznacza semidyskretny operator dyfuzji i adwekcji w kierunku
\(i\), \(h=dt\), \(U_0=u^n\), a \(F_*\) źródło w chwili właściwej dla
schematu. Wszystkie selektory wykonują istniejący cykl `x -> y -> z`:

\[
 (I+\theta hD_x)U_x=
 [I-(1-\theta)hD_x-hD_y-hD_z]U_0+hF_*,
\]

\[
 (I+\theta hD_y)U_y=U_x+\theta hD_yU_0,
\]

\[
 (I+\theta hD_z)u^{n+1}=U_y+\theta hD_zU_0.
\]

| Selektor | Rzeczywista konfiguracja Fortran | `theta` | Chwila źródła |
|---|---|---:|---:|
| `dg` | faktoryzacja Douglas–Gunn | `1/2` | `t+h/2` |
| `pr` | korekcja Douglasa, nie PR z C++ | `2/3` | `t+2h/3` |
| `be` | przybliżona faktoryzacja korekcji BE | `1` | `t+h` |

Każdy etap wzbogaca test tylko w aktywnym kierunku:
`Vx x Uy x Uz`, `Ux x Vy x Uz`, `Ux x Uy x Vz`. Problem nie przekazuje
`test_norm_mix`, więc aktywny jednowymiarowy Gram jest masowym `L2`.
Prostokątny blok sprzęgający ma wiersze test i kolumny trial; pochodna w
adwekcji działa na funkcję trial. Silnik używa
`max(p_test,p_trial)+1` punktów Gaussa, pochodnych wyznaczonych we współrzędnej
fizycznej oraz pojedynczego czynnika jakobianu elementu w całce.

Nazwy nie oznaczają zgodności algebraicznej z C++: tam `BE` jest jednym
niesplitowanym solve 2D, a `PR` ma dwa etapy z `theta=1/2`. C++ ma ponadto
`CN`, `strang-BE` i `strang-CN`, których publiczne API iGRM 3D Fortrana tu nie
udostępnia.

## CLI

Program wymaga dokładnie 21 argumentów:

```text
<nelem_x> <nelem_y> <nelem_z>
<ptest_x> <ptest_y> <ptest_z>
<ctest_x> <ctest_y> <ctest_z>
<ptrial_x> <ptrial_y> <ptrial_z>
<ctrial_x> <ctrial_y> <ctrial_z>
<procx> <procy> <procz> <steps> <dt> <dg|pr|be>
```

Stopnie test i trial muszą spełniać `1 <= p <= 9`, a ciągłości
`0 <= C <= p-1`. Przestrzenie nieciągłe `C=-1` nie są obsługiwanym wariantem
tego modelu: użyte sformułowanie dyfuzji nie ma członów skokowych ani strumieni
międzyelementowych. Wymiar testu musi być większy od wymiaru trial w każdym
kierunku. Jest to warunek na rzeczywiste liczby DOF, nie zastępcze wymaganie
`p_test > p_trial`. Iloczyn `procx*procy*procz` musi być równy liczbie rang.
`steps=0` jest dozwolone; stan 0 nie wykonuje kroku. Po dokładnie `N` krokach
czas wynosi `N*dt`.

Przykład:

```bash
make -C problems/igrm_eirksson BUILD_ROOT=/tmp/eriksson-build \
  PROBLEM_OBJ_DIR=/tmp/eriksson-build/problem-obj build
OMP_DYNAMIC=FALSE OMP_NUM_THREADS=2 ADS_ERIKSSON_DIAGNOSTICS=1 \
  mpiexec -n 4 /tmp/eriksson-build/EXEC/igrm_eirksson \
  4 3 2  3 3 3  1 1 1  2 2 2  1 1 1  2 2 1  2 0.025 dg
```

Domyślnie powstają `step0.vti` do `stepN.vti`. Eksport można wyłączyć przez
`ADS_ERIKSSON_WRITE_VTK=0`. Diagnostykę pełnych współczynników, próbek,
brzegowych płaszczyzn współczynników i aktywności wątków w callbacku RHS
włącza `ADS_ERIKSSON_DIAGNOSTICS=1`.

Przykład powyżej działa w trybie ścisłym: po wykonaniu obliczeń i cleanup
proces kończy się kodem `2`, ponieważ kontrakt Dirichleta pozostaje
niezrealizowany. Do diagnostycznego kodu zakończenia `0` trzeba jawnie dodać
`ADS_ERIKSSON_ALLOW_BLOCKED_DIRICHLET=1`. Flaga nie zmienia modelu, macierzy,
RHS ani rozwiązania. W obu trybach program wypisuje
`ERIKSSON_CONTRACT_STATUS BLOCKED_DIRICHLET_API` oraz
`ERIKSSON_BLOCKED_DIRICHLET_ACKNOWLEDGED 0|1`. Błędne CLI, niezgodna siatka
MPI, błąd kroku, wyjścia lub cleanup zachowują własny niezerowy kod i nie są
maskowane przez tryb diagnostyczny.

## Testy lokalne

```bash
make -C tests/igrm_eirksson_input_data run
make -C tests/igrm_eirksson_rhs_fun run
make -C tests/igrm_eirksson_diagnostics run
make -C tests/igrm_eirksson_solver run-source-balance
make -C tests/igrm_eirksson_solver run-driver-matrix
```

Ostatnie polecenie jest ścisłe: przy obecnym silniku kończy się kodem `2` i
statusem `BLOCKED`. Aby uruchomić wszystkie niezablokowane asercje w CI bez
zamiany wyniku całego kontraktu na `PASS`, służy jawny cel:

```bash
make -C tests/igrm_eirksson_solver \
  run-driver-matrix-acknowledge-boundary-blocker
```

Wyrocznia Python składa własne B-spliny, macierze prostokątne, RHS i mieszane
układy gęste. Równania etapów wyprowadza z pełnej korekcji Douglasa, nie z
produkcyjnych tabel współczynników. Porównuje komplet współczynników, pole,
gradient, dyskretne normy `L2`, czasy, statusy, VTK oraz pięć konfiguracji
MPI/OpenMP dla każdego selektora. Osobno mierzy różnicę względem kwadratury
16-punktowej i czułość na błędny Gram `H1`.

## Znana blokada

Publiczna ścieżka kierunkowa `MultiStep` nie ma argumentu, callbacku ani
konfiguracji pozwalającej problemowi narzucić jednorodny Dirichlet na
brzegowych DOF-ach. Nie wolno tego obchodzić przez modyfikację buforów lub
lokalny solver. Program dlatego jawnie wypisuje
`ERIKSSON_CONTRACT_STATUS BLOCKED_DIRICHLET_API`, a test ścisły zachowuje
status `BLOCKED`. Obliczenia pozostałych elementów metody są dostępne do
przeglądu, lecz nie stanowią kompletnego rozwiązania zadanego problemu
brzegowego.
