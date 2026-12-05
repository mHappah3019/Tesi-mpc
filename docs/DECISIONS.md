# Decisioni tecniche — MPC v1.0

Questo registro distingue scelte approvate, questioni aperte e proposte. Una proposta non diventa requisito senza approvazione.

## Scelte approvate

| ID | Decisione |
|---|---|
| D-01–02 | Plant dinamico a sei stati; modello interno cinematico; PI longitudinale. |
| D-03 | Usare vx misurata e aggiornata a ogni campione, congelandola solo nel singolo orizzonte. |
| D-04–05 | Punto guida al centro asse anteriore; frame locale fisso nel rollout; errore laterale come differenza delle coordinate locali. |
| D-06 | Riferimento angolare basato sulla tangente al percorso, con approssimazione dichiarata in curva. |
| D-07–08 | MPC incrementale non vincolato nella v1; generatore da waypoint secondo §2.6; Pure Pursuit resta baseline separata. |
| D-09 | Nu ≤ Np; incrementi nulli dopo Nu; stacking interlacciato; vettori NumPy 1D. |
| D-11 | Plant nel dominio vx > 0; niente partenza da fermo, retromarcia, epsilon o fallback. Stato nominale vx=1 m/s, vy=ω=0; Tp=1 ms. La soglia minima positiva resta da validare. |
| D-13 | PI rettangolare prima del comando candidato; duty applicato in [0,1]; anti-windup direzionale; integrale iniziale nullo e reset esplicito. |
| D-19 | Parametri fisici della baseline mantenuti configurabili e separati dalle equazioni. |
| D-20 | Harness nominale PI: riferimento 1.0→1.5 m/s, sterzo nullo, Kp=10, Ki=5 provvisori, Tpi=Tp=1 ms. È una prova d’integrazione, non una taratura. |

## Questioni aperte e proposte

| ID | Stato | Punto da risolvere |
|---|---|---|
| D-10 | Aperta | Modalità di applicazione dello sterzo e limiti fisici comuni al confronto; registrare separatamente richiesta e applicazione. |
| D-12 | Proposta | Regole per segmenti nulli, vertici, crossing, circuito chiuso e fine percorso; definire finestra, tie-break e arresto. |
| D-14 | Aperta | Fissare scenari, condizioni iniziali, rumori, soglie e criteri di completamento prima della validazione finale. |
| D-15 | Proposta | Ts=20 ms, Np=30, Nu=10 e pesi qy=10, qη=1, r=1 sono candidati da tarare, non valori validati; Tpi è da definire. |
| D-16 | Proposta | Riutilizzare codice e parametri baseline solo dopo audit e test. |
| D-17 | Aperta | Verificare che baseline e MPC seguano lo stesso punto fisico. |
| D-18 | Proposta | NumPy, SciPy, pytest e Matplotlib; interfacce adattabili dopo ispezione del repository. |

## Limiti da mantenere espliciti

- La tangente è un riferimento angolare approssimato per il punto anteriore in curva.
- La linearizzazione richiede piccoli η e δ; velocità congelata e vf≈vx sono approssimazioni.
- Le forze laterali lineari non descrivono ogni fenomeno di aderenza.
- Un MPC non vincolato può chiedere sterzi non realizzabili; un clipping esterno non lo rende vincolato.
- Receding horizon e controllo incrementale non dimostrano stabilità, assenza di offset o robustezza.

Quando si aggiunge una decisione, indicare ID, data, stato, motivazione, alternative e impatto su requisiti e test.
