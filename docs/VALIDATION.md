# Protocollo di verifica e validazione — MPC v1.0

**Stato:** piano proposto, non rapporto di risultati. Tutti i test sotto sono da implementare ed eseguire. Le soglie fisiche/prestazionali definitive non sono ancora approvate. Distinguere verifica (equazioni/codice), validazione del modello (accuratezza predittiva) e validazione del controllore (prestazioni in simulazione). Nessuna validazione su veicolo reale è implicata.

## 1. Regole di verifica
- Oracoli indipendenti dalla funzione testata: calcolo manuale, equazioni scalari, integrazione ad alta accuratezza, ottimizzatore alternativo. Non riutilizzare gli stessi helper che potrebbero contenere il medesimo errore.
- In doppia precisione, per esempi algebrici ben condizionati, tolleranze iniziali `atol=1e-10`, `rtol=1e-8`; dichiarare e motivare modifiche. Per solver alternativi usare tolleranze coerenti con il condizionamento e il residuo; non applicare queste soglie indistintamente alla fisica.
- Verificare dimensioni, unità, finitezza, segni, ordine temporale e casi limite. Seed fisso per casi randomizzati, conservare anche casi deterministici.
- Test unitari separati dalle simulazioni. Non cambiare aspettative per far passare il codice. Un test fallito resta documentato finché non se ne identifica la causa.

## 2. Matrice di tracciabilità e criteri di accettazione

| ID test | REQ | Test e oracolo | Accettazione |
|---|---|---|---|
| T01 | 01 | Derivate rettilinee, simmetria +/- delta, forze da calcolo manuale | Coincidenza algebrica e segni corretti |
| T02 | 01 | Euler singolo passo; confronto su intervallo fisso con Tp, Tp/2, Tp/4 e solve_ivp a tolleranze strette | Errore decrescente nel dominio regolare; documentare eventuale instabilità numerica |
| T03 | 01 | vx=0, quasi zero, input non finiti | Comportamento esplicito conforme D-11; nessun NaN silenzioso |
| T04 | 02 | Trasformazione globale-locale e inversa, scenario ruotato/traslato, input NaN/Inf e shape errate | Invarianza delle coordinate locali; Pf locale nullo; input invalidi rifiutati |
| T05 | 03 | Matrici A,B e aggiornamento scalare manuale, cambio velocità; parametri non positivi o NaN/Inf | Equivalenza e coefficienti aggiornati; parametri invalidi rifiutati |
| T06 | 04 | Dimensioni di Aa, Ba, C e rollout a incrementi confrontato con aggiornamento scalare assoluto | Identiche yL, eta e memoria dello sterzo |
| T07 | 05 | F,H,Cp,G,f vs rollout scalare; Nu=1, Nu=Np, Nu<Np; shape e stacking esatti | Equivalenza campione per campione, ordine interlacciato e shape conformi a REQ-05 |
| T08 | 06 | Fixture e somma scalare/matriciale; Np>Nu>1 con q_y≠q_eta, f non nullo, pesi d'uscita nulli, costo nullo, input invalidi | Costo coincidente con oracoli indipendenti; stacking interlacciato e input invalidi verificati |
| T09 | 07 | Soluzione manuale, residuo, confronto con scipy.optimize.minimize su costo scalare indipendente | Soluzione e costo equivalenti entro tolleranza motivata |
| T10 | 08 | Proiezione e interpolazione su rettilineo con waypoint irregolari | Ascisse e riferimenti esatti |
| T11 | 08 | Frame ruotato, disallineamento, percorso circolare, angoli +/-pi | Invarianza/continuità attese; verificare tangente approssimata |
| T12 | 08 | Vertici, duplicati, circuito, crossing, fine percorso | Policy D-12 esplicita e rispettata |
| T13 | 09 | PI con errori noti e integrazione manuale, saturazione, anti-windup direzionale e reset | Equivalenza numerica; duty applicato in [0,1]; blocco/sblocco dell'integratore conforme a D-13 |
| T14 | 10 | Scheduler, memoria sterzo, aggiornamento frame e velocità | Esatto numero tick; un solo incremento applicato per tick |
| T15 | 11 | Distanza punto-segmento, MAE/RMSE/max, variazione totale | Coincidenza con esempi manuali |
| T16 | 10–11 | Closed loop rettilineo e curva | Nessun errore numerico, log completo; prestazioni valutate contro soglie approvate |

## 3. Fixture deterministiche (valori attesi indipendenti)

### T01 — Plant rettilineo
Con parametri della baseline, xp=[0,0,0,1,0,0], d=0.5, delta=0: alpha_f=alpha_r=0, Fx=0.5*(0.287-0.0545)-0.0518-0.00035=0.0641 N. Derivate [1,0,0,0.0641/0.041,0,0]. Euler con Tp=0.001: X=0.001, vx=1+0.001*(0.0641/0.041), altri stati nulli. Verificare separatamente i termini laterali con delta non nullo.

### T04 — Frame locale
CoM=(1,2), phi=pi/2, lf=0.029: Pf=(1,2.029). Punto globale (0.9,2.229) -> locale (0.2,0.1). Testare anche trasformazione inversa e invarianza rispetto a rotazione/traslazione globale comuni. Rifiutare punti diversi da shape (2,) o (N,2), stato diverso da (6,), origini diverse da (2,), e input NaN/Inf.

### T05 — Cinematico discreto
Con v0=1 m/s, Ts=0.1 s, L=0.5 m, le matrici attese sono A=[[1,0.1],[0,1]] e B=[[0.1],[0.2]]. Verificare un aggiornamento con formula scalare manuale e ricostruire le matrici dopo il cambio di velocità a 2 m/s. Rifiutare v0, Ts o L non positivi e ciascuno dei tre parametri se NaN/Inf.

### T05–T07 — Matrici e predizione
Fixture sintetica non fisica di taratura: v0=1, Ts=0.1, L=0.5, Np=3, Nu=2, xi0=[0,0,0.1].

```
A = [[1,.1],[0,1]]
B = [[.1],[.2]]
Aa = [[1,.1,.1],[0,1,.2],[0,0,1]]
Ba = [[.1],[.2],[1]]
C = [[1,0,0],[0,1,0]]
G = [[.1,0],[.2,0],[.22,.1],[.4,.2],[.36,.22],[.6,.4]]
f = [.01,.02,.022,.04,.036,.06]
DeltaU = [.02,-.01]
Yhat = [.012,.024,.0254,.046,.041,.068]
```

Oracolo: ricostruire delta assoluti [.12,.11,.11]; aggiornare y_next=y+0.1*(eta+delta), eta_next=eta+0.2*delta usando stato precedente. Non calcolare l'oracolo con Aa o G del modulo di produzione. Ripetere con xi iniziale non nullo, cambi di velocità, Nu=1 e Nu=Np.

T07: verificare con rollout scalare indipendente F, H, Cp, G e f, quindi `G @ DeltaU + f`. Shape software approvate: xi `(3,)` nell'ordine `[yL, eta, delta_previous]`; DeltaU `(Nu,)` da primo a ultimo incremento; stato predetto `(3*Np,)` impilato per campione come `[y1, eta1, delta_previous1, ...]`; output e f `(2*Np,)` nell'ordine `[y1, eta1, y2, eta2, ...]`. Matrici restituite nell'ordine F `(3*Np,3)`, H `(3*Np,Nu)`, Cp `(2*Np,3*Np)`, G `(2*Np,Nu)`; il vettore f è l'ultimo risultato. Gli incrementi oltre Nu sono zero. Verificare anche la fixture numerica sopra e gli orizzonti Nu=1, Nu=Np e Nu<Np.

### T08–T09 — Costo e ottimo
Caso Np=Nu=1, G=[0.1,0.2]^T, f=[0,0], Yr=[0.3,0.1], Qbar=diag(2,1), Rbar=[0.5]. M=0.56, b=0.08, DeltaU*=1/7. Gradiente = 2*(M*DeltaU-b). Costo a zero=0.19; costo ottimo=0.19-0.08²/0.56. Confrontare con minimizzazione indipendente di `2*(0.1*z-0.3)**2+(0.2*z-0.1)**2+0.5*z*z`. Per problemi più grandi verificare residuo scalato, simmetria/positività di M e costo; perturbazioni sono solo controllo supplementare, non prova di ottimalità.

T08 copre inoltre: `Np=3, Nu=2` con pesi laterale/angolare distinti e costo sommato scalarmene sulle coppie `(y_j, eta_j)`; risposta libera `f` non nulla; `q_y=q_eta=0` per isolare il costo degli incrementi; errore e incrementi nulli per costo zero. Verificare shape di `G`, `f`, `Yr`, `DeltaU`, `Qbar`, `Rbar`, valori finiti, `q_y,q_eta >= 0` e `r > 0`. Nessun oracolo T08 usa un ottimizzatore.

### T10 — Riferimenti
Percorso [(0,0),(0.4,0),(2,0)], Pf=(0.3,0.2), psi=0, v0=1, Ts=0.1, Np=3. Proiezione (0.3,0), s0=0.3; s=[0.4,0.5,0.6]; Pr=[(0.4,0),(0.5,0),(0.6,0)]; Yr=[-0.2,0,-0.2,0,-0.2,0]. Verificare segno e passaggio di waypoint. Ripetere con psi diverso da zero, traslazione/rotazione comune e campionamento irregolare.

### T13 — PI (D-13 approvata)
Kp=0.2, Ki=0.5, Tpi=0.1, I0=0, errori [1,0.5,-0.2]. Integrali [0.1,0.15,0.13]; d_raw=[0.25,0.175,0.025]. Verificare anche limiti del duty, blocco quando l'errore spinge ulteriormente in saturazione e aggiornamento quando favorisce l'uscita, secondo D-13.

### T14 — Scheduler
Tp=1 ms, Ts=20 ms, Tpi=5 ms, intervallo [0,40 ms): 40 passi plant, 2 tick MPC e 8 tick PI. Stato letto prima di integrare; nessun doppio aggiornamento al tick coincidente. Mock dei controllori per verificare hold e memoria senza dipendere dalla bontà del tracking.

### T15 — Metriche
Distanze non negative [0,0.1,0.2]: MAE=0.1 m, RMSE=sqrt(0.05/3) m, max=0.2 m. Sterzo iniziale 0, successivi [0.1,0.05,-0.05]: incrementi [0.1,-0.05,-0.1], variazione totale=0.25 rad, RMS incrementi=sqrt(0.0225/3). Distanza da segmento [0,0]–[1,0] per punto [2,1] = sqrt(2), non 1 (distanza dalla retta infinita).

## 4. Validazione predittiva in anello aperto
Confrontare tre modelli: cinematico lineare della tesi, cinematico non lineare (§2.3.1), plant dinamico (§2.2). Allineare posizione iniziale al centro asse anteriore, frame locale, yaw e tempi. Usare stesso sterzo assoluto, hold e condizioni longitudinali esplicite; per isolare linearizzazione mantenere stessa velocità fra cinematici e verificare separatamente errore di discretizzazione. Nel confronto dinamico registrare vx effettiva, vy, omega, derive; la differenza include dinamica e approssimazione di velocità, non attribuirla integralmente a una sola causa.

Scenari: sterzo nullo, costante positivo/negativo, gradino e sinusoide a piccola ampiezza; variazione di velocità e durata orizzonte; confrontare partenza da stati nominali e con deriva. Scegliere livelli numerici solo dopo identificazione del dominio fisico. Registrare errori predittivi di yL e yaw a ogni passo (RMSE e massimo per orizzonte) e max |eta+delta|, |delta| e slip angles. Separare test Euler da test di accuratezza modello.

## 5. Validazione closed loop e tuning

| Esperimento | Scopo |
|---|---|
| E01 Rettilineo, allineato e con offset/heading iniziali | Convergenza e transitorio |
| E02 Circonferenza, entrambi i versi | Errore a regime e approssimazione angolare |
| E03 S e rettangolo raccordato | Cambi di curvatura |
| E04 Otto e pista racing della baseline | Crossing e scenario complesso |
| E05 Sweep di velocità | Individuare regione operativa testata |
| E06 Disturbi misura e perturbazioni parametriche | Sensibilità e robustezza empirica |
| E07 Confronto baseline | Accuratezza, regolarità, calcolo e fattibilità |

Prima del tuning fissare scenari e criteri di successo, separare scenari di taratura da scenari finali, fissare seed multipli per rumore (stesse realizzazioni nei confronti). Proposte iniziali: Np in {10,20,30,40}, Nu in {5,10,20} con Nu<=Np, Ts in {10,20,50} ms, qy in {1,10,100}, qeta in {0.1,1,10}, r in {0.1,1,10}. Non sono valori validati; usare esplorazione progressiva, tenendo conto di durata Np*Ts e scale metri/radianti. Non selezionare parametri sulla base del solo caso migliore. Se un esperimento fallisce, conservare il risultato e spiegare la causa se identificabile.

Confrontare MPC+PI con Pure Pursuit+P laterale+PI (fase 3 della tesi precedente); opzionale Pure Pursuit diretto+PI (fase 2). Stesso plant, condizioni iniziali, percorso, velocità, rumore, metrica, orizzonte di valutazione e limiti fisici. Documentare differenti frequenze di controllo; ove utile eseguire confronto anche a frequenze identiche. Distinguere simulazioni ideali non saturate da quelle con saturazione comune. Non concludere che MPC sia migliore se usa comandi inammissibili o se il confronto non usa lo stesso punto fisico.

## 6. Metriche e artefatti sperimentali

Per distanze geometriche d_i dal percorso, calcolate indipendentemente dal riferimento interno: MAE=mean(d_i), RMSE=sqrt(mean(d_i²)), max=max(d_i). RMSE velocità su vx_ref-vx; RMSE angolare su differenza yaw-tangente con wrapping coerente (indicatore approssimato per asse anteriore). RMS incremento sterzo, TV=sum(abs(delta_i-delta_{i-1})); riportare periodo di aggiornamento e, se diverso tra metodi, anche rate e TV per unità di tempo. Registrare superamenti ampiezza sterzo richiesto/applicato, duty cycle, fallimenti solver e completamento. Tempi di calcolo mean, p95, max e superamenti Ts, su piattaforma dichiarata (non prova hard real-time).

Salvare per ogni run in `results/<run_id>/`:
- `config.json`: parametri, percorso, stato iniziale, controller, periodi, seed, policy di saturazione, versioni, commit, ambiente;
- `timeseries.csv` o NPZ: timestamp, stato reale/misurato, Pf, velocità target, comandi richiesti/applicati, errori, s0, stato solver, tempi; predizioni in file separato se grandi;
- `metrics.json`: risultati, criteri di completamento, motivi di eventuale interruzione;
- grafici: XY percorso/plant, errore geometrico nel tempo, velocità, delta e delta rate, duty, tempi solver, confronto predetto/reale.

Soglie prestazionali: da concordare prima degli esperimenti finali (D-14). Non usare soglie arbitrarie come dimostrazione di validità; riportare anche risultati peggiori e casi di fallimento.

## 7. Gate di sviluppo

| Fase | Requisiti/test | Gate |
|---|---|---|
| 0 Specifica | D-01–18 | Specifiche e proposte revisionate; nessuna decisione bloccante nascosta |
| 1 Plant | REQ-01 / T01–03 | Verifica equazioni e integrazione; policy basse velocità |
| 2 PI | REQ-09 / T13 | Test unitari T13 e gradino longitudinale nel caso nominale; duty applicato entro [0,1] |
| 3 Cinematico | REQ-02–03 / T04–05 | Geometria e matrici corrette |
| 4 Aumentato | REQ-04 / T06 | Rollout equivalente |
| 5 Predizioni | REQ-05 / T07 | Predizioni indipendenti equivalenti |
| 6 Riferimenti | REQ-08 / T10–12 | Geometria, angoli e casi limite |
| 7 Ottimo | REQ-06–07 / T08–09 | Soluzione verificata e costo coerente |
| 8 Integrazione | REQ-10–11 / T14–16 | Scheduling corretto, log e simulazione semplice |
| 9 Validazione | E01–07 | Risultati riproducibili, confronto equo, limiti dichiarati |

Comando suggerito dalla root: `python -m pytest -v`. Eventuale CI GitHub Actions dopo verifica del repository. Ogni gate richiede resoconto dei test realmente eseguiti, non un'autocertificazione dell'agente.
