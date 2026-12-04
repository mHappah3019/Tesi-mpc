# Registro delle decisioni — MPC v1.0

Questo file distingue le scelte confermate dall'utente dalle proposte tecniche. Non trasformare una proposta in requisito approvato senza consenso. Per ogni nuova decisione registrare data, motivazione, alternative, impatto sui requisiti e sui test.

## Decisioni consolidate

| ID | Decisione | Motivazione / impatto |
|---|---|---|
| D-01 | Plant dinamico non lineare a sei stati e modello interno cinematico linearizzato | Separare simulazione e predizione, come §2.1–2.4 della tesi corrente. |
| D-02 | PI longitudinale | Scelta esplicita dell'utente; risolve l'ambiguità PID/PI dell'introduzione. REQ-09. |
| D-03 | v0 = vx misurata a ogni campione, congelata sul singolo orizzonte | Scelta esplicita dell'utente; ricalcolare A, B, Aa, Ba, F, H, G e f quando necessario; non descrivere il sistema come globalmente LTI. REQ-03–05, 08. |
| D-04 | Punto guida: centro dell'asse anteriore; frame locale fisso durante l'orizzonte | Coerente con §2.3 e scelta utente. REQ-02. |
| D-05 | Errore laterale = differenza coordinate laterali locali | Adottare §2.3.4, non la formulazione ortogonale §2.3.5 nel costo. Distanza geometrica indipendente per valutazione. REQ-06, 11. |
| D-06 | Riferimento angolare basato sulla tangente al percorso, per ora | Scelta esplicita dell'utente; approssimazione perché direzione del moto anteriore = psi+delta nel modello senza deriva. REQ-08. |
| D-07 | MPC incrementale non vincolato nella v1 | Omettere vincoli dall'ottimizzazione, usare soluzione analitica; lasciare aperta la gestione fisica dei comandi. REQ-04, 07. |
| D-08 | Generatore secondo §2.6: proiezione sui segmenti, coordinata curvilinea, avanzamento v0 Ts, interpolazione e frame locale | Non introdurre Pure Pursuit nell'MPC; mantenere baseline separata. REQ-08. |
| D-09 | **Approvata (2026-12-01) — Nu <= Np, incrementi nulli dopo Nu e quindi sterzo assoluto costante; stacking temporale interlacciato; vettori NumPy 1D.** | Approvazione esplicita dell'utente per la Fase 5. Formalizzata in REQ-05 e verificata da T07, includendo shape software e ordine esatto di xi, DeltaU, Xi, Y e matrici restituite. |
| D-11 | **Approvata — dominio in avanzamento; non includere partenza da fermo o retromarcia. Stato nominale: vx=1 m/s, vy=0, omega=0. Tp=0.001 s. Rifiutare vx<=0 e ingressi non finiti; nessun epsilon, clipping della velocità o fallback.** | Equazioni del plant come in REQ-01. La validità del modello alle basse velocità non è ancora verificata; Jacobiana, autovalori e soglia minima sono rinviati a una successiva sottofase di validazione del plant. |
| D-13 | **Approvata — PI discreto con integrazione rettangolare prima del comando candidato; duty applicato in [0,1]; anti-windup a integrazione condizionale direzionale; integrale iniziale zero e reset esplicito.** | REQ-09. Conservare e diagnosticare duty raw, duty applicato e integrale. Bloccare l'integrazione quando il candidato supera il limite alto con errore positivo o quello basso con errore negativo; consentirla quando l'errore favorisce l'uscita dalla saturazione. |
| D-19 | Parametri fisici delle Tabelle 2.1–2.2 della tesi Nicoli Castiglia, mantenuti configurabili e separati dal codice delle equazioni | Scelta esplicita per REQ-01 e per la riproducibilità della baseline. |
| D-20 | **Approvata — harness Fase 2: stato iniziale nominale vx=1 m/s, vy=omega=0; riferimento a gradino 1.0→1.5 m/s; sterzo nullo; Kp=10, Ki=5 provvisori; Tpi=Tp=0.001 s.** | Solo prova d'integrazione longitudinale; non costituisce taratura né validazione fuori dal caso nominale. REQ-09 / T13. |

## Proposte da confermare e questioni aperte

| ID | Stato | Decisione proposta / questione | Quando chiuderla |
|---|---|---|---|
| D-10 | Aperta | Modalità ideale senza clipping dello sterzo solo per debug vs modalità fisica con saturazione comune alla baseline; registrare richiesto/applicato e usare quest'ultimo nella memoria. Non scegliere limiti di rate non documentati. | Prima del closed loop |
| D-11 | Aperta — validità alle basse velocità | La soglia minima positiva non è definita né validata. Rinvio dello studio di Jacobiana, autovalori e soglia a una sottofase di validazione del plant; non estrapolare i risultati nominali al dominio delle basse velocità. | Sottofase futura di validazione del plant |
| D-12 | Proposta | Interpolazione lineare; eliminare/rifiutare segmenti nulli in modo esplicito; tangente del segmento uscente ai vertici (entrante al termine aperto); ricerca locale per crossing con indice persistente e inizializzazione disambiguata; modulo lunghezza per circuiti chiusi, gestione terminale per percorsi aperti. Finestra di ricerca, regola di arresto e tie-break da approvare. | Prima del generatore |
| D-14 | Aperta | Definire condizioni iniziali, velocità, geometrie, soglie di tracking, criteri di completamento, rumori e variazioni parametriche prima della validazione finale. | Prima degli esperimenti |
| D-15 | Proposta | Tp=1 ms come tesi; Ts=20 ms candidato; Tpi da definire; scheduler con rapporti interi. Np=30, Nu=10 candidati. Pesi iniziali esplorativi qy=10, qeta=1, r=1, da tarare con scale fisiche. | Prima dell'integrazione |
| D-16 | Proposta | Riutilizzare parametri fisici e codice baseline della tesi Nicoli Castiglia, dopo audit e test. Non presumere che il codice corrisponda al PDF. | Prima del plant |
| D-17 | Aperta | Verificare che il percorso della baseline sia riferito allo stesso punto fisico; se non lo è, definire un confronto comune e dichiarare eventuale adattamento del riferimento. | Prima del confronto |
| D-18 | Proposta | NumPy/SciPy/pytest/Matplotlib; file e interfacce in SPECIFICATION sono indicativi, da adattare al repository. | Fase 0 |

## Limiti teorici da riportare nella tesi
- La tangente è un riferimento angolare approssimato per l'asse anteriore in curva; non implica che yaw del corpo e direzione della ruota coincidano.
- La linearizzazione richiede piccoli eta e delta lungo tutto l'orizzonte, non soltanto al primo campione. vf≈vx e velocità congelata sono ulteriori approssimazioni.
- Il plant con forze laterali lineari non rappresenta tutti i fenomeni di aderenza; le conclusioni valgono per i modelli e scenari testati.
- Il controllo non vincolato può generare angoli non realizzabili. Un clipping esterno non equivale a MPC vincolato.
- L'azzeramento dello stato locale non azzera l'errore di tracking: il riferimento locale generalmente non è nullo.
- Il controllo incrementale e il receding horizon non costituiscono da soli prova di stabilità, assenza di offset o robustezza.

## Modello per nuove decisioni
`ID | data | stato (proposta/approvata/sostituita) | scelta | fonte/motivazione | alternative | impatto codice/test`
