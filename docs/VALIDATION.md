# Verifica e validazione — piano sintetico MPC v1.0

## Scopo e regole

Questo è un piano, non un rapporto di validazione. Separare verifica delle equazioni, accuratezza del modello predittivo e prestazioni del controllore. Usare oracoli indipendenti (calcoli manuali, rollout scalare, integrazione accurata o ottimizzatore alternativo), controllare shape/unità/segni/casi limite e conservare anche gli esiti negativi. Non inferire validità su veicolo reale, stabilità globale o robustezza formale.

Per esempi algebrici ben condizionati si propongono atol=1e−10 e rtol=1e−8; motivare valori diversi. Non applicare le stesse tolleranze indiscriminatamente a confronti fisici.

## Test unitari e stato nel branch pubblicato

| Test | Verifica | Stato al commit 85662ec |
|---|---|---|
| T01–T03 | Plant, passo Euler, dominio vx e input invalidi | Presenti in tests/test_dynamic_bicycle.py |
| T04 | Punto anteriore e trasformazioni locale/globale | Presente in tests/test_kinematic_geometry.py |
| T05 | Matrici cinematiche A,B, aggiornamento e cambio velocità | Presente in tests/test_kinematic_geometry.py |
| T06–T07 | Stato aumentato e predizioni contro rollout scalare indipendente | Fase successiva |
| T08–T09 | Costo, soluzione analitica e confronto indipendente | Fase successiva |
| T10–T12 | Riferimento, continuità angolare e casi limite del percorso | Fase successiva |
| T13 | PI, saturazione, anti-windup e reset | Presente in tests/test_pi_controller.py |
| T14–T16 | Scheduler, metriche e closed loop | Fase successiva |

Comandi per i test attualmente committati:
- python -m pytest -q tests/test_dynamic_bicycle.py
- python -m pytest -q tests/test_kinematic_geometry.py
- python -m pytest -q tests/test_pi_controller.py
- python -m pytest -q

## Oracoli numerici principali

- **T01, plant:** con parametri nominali, x=[0,0,0,1,0,0], d=0.5 e δ=0, Fx=0.0641 N e ẋ=[1,0,0,0.0641/0.041,0,0]. Un passo Euler da Tp=0.001 s dà X=0.001 m.
- **T02, integratore:** confrontare Euler con solve_ivp su intervallo fisso usando Tp, Tp/2 e Tp/4; l’errore deve diminuire nel dominio regolare.
- **T04, geometria:** CoM=(1,2), φ=π/2 e lf=0.029 m danno Pf=(1,2.029). Per ψ=0, il punto (0.9,2.229) ha coordinate locali (0.2,0.1).
- **T05, cinematico:** con v0=1 m/s, Ts=0.1 s e L=0.5 m, A=[[1,0.1],[0,1]] e B=[[0.1],[0.2]]. Ricostruire dopo il cambio a v0=2 m/s.
- **T06–T07:** confrontare matrici e output con rollout scalare indipendente; provare Nu=1, Nu=Np e Nu<Np, stacking e shape approvate.
- **T08–T09:** per Np=Nu=1, G=[0.1,0.2]ᵀ, f=0, Yr=[0.3,0.1]ᵀ, Q=diag(2,1), R=0.5, la matrice scalare è M=0.56, b=0.08 e ΔU*=1/7. Verificare residuo e costo con un calcolo indipendente.
- **T10:** su [(0,0),(0.4,0),(2,0)], Pf=(0.3,0.2), v0=1, Ts=0.1 e Np=3, i punti di riferimento sono (0.4,0),(0.5,0),(0.6,0); l’uscita interlacciata è [-0.2,0,-0.2,0,-0.2,0].
- **T13, PI:** Kp=0.2, Ki=0.5, Tpi=0.1, integrale iniziale zero ed errori [1,0.5,−0.2] danno integrali [0.1,0.15,0.13] e duty grezzi [0.25,0.175,0.025].
- **T14–T15:** con Tp=1 ms, Ts=20 ms, Tpi=5 ms e durata 40 ms: 40 passi plant, 2 tick MPC e 8 tick PI. Per distanze [0,0.1,0.2] m, MAE=0.1 m e RMSE=√(0.05/3) m.

## Validazione del modello e del closed loop

Confrontare cinematico lineare, cinematico non lineare e plant dinamico con stesso punto iniziale anteriore, frame, sterzo e tempi. Registrare errori predittivi di yL e yaw, vx, vy, ω e derive; distinguere errore di discretizzazione da errore di modello.

Scenari futuri: rettilineo con offset, circonferenza nei due versi, traiettorie S e rettangolo raccordato, otto e pista baseline, sweep di velocità, disturbi e confronto con Pure Pursuit + P laterale + PI. Fissare prima scenari, seed, criteri e soglie; separare tuning e validazione e conservare gli insuccessi. Usare lo stesso punto fisico, plant, condizioni iniziali, rumore, limiti e orizzonte nel confronto.

Metriche previste: distanza geometrica punto-segmento (MAE, RMSE, massimo), RMSE velocità e angolo, RMS incrementi e variazione totale sterzo, superamenti dei limiti, tempi di calcolo e completamento. Registrare configurazione, seed, versioni, commit, ambiente, serie temporali, metriche e grafici per ogni run. Le soglie finali sono ancora da approvare (D-14).