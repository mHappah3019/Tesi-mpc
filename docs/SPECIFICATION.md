# Specifica software — MPC v1.0 (bozza operativa)

**Stato:** architettura approvata nella conversazione; dettagli proposti o aperti in DECISIONS.md. Nessun codice o risultato ancora verificato. Le sezioni citate si riferiscono alla bozza `Tesi (7).pdf` (numerazione stampata). Raffo è fonte d'ispirazione, non una specifica da replicare: il presente MPC usa stato aumentato, frame fisso sull'orizzonte e PI separato, non CARIMA né cascata dinamica di Raffo.

## REQ-01 — Plant (§2.2, eq. 2.1–2.9)
Stato `xp=[X,Y,phi,vx,vy,omega]`, ingresso `up=[d,delta]`; posizione al centro di massa. SI: m, s, rad, kg; duty cycle adimensionale. Equazioni:

```math
\begin{aligned}
\dot X &= v_x\cos\phi-v_y\sin\phi \\
\dot Y &= v_x\sin\phi+v_y\cos\phi \\
\dot\phi &=\omega \\
\alpha_f &=\delta-\arctan((v_y+l_f\omega)/v_x) \\
\alpha_r &=-\arctan((v_y-l_r\omega)/v_x) \\
F_{y,f}&=C_f\alpha_f,\quad F_{y,r}=C_r\alpha_r \\
F_x&=d(C_{m1}-C_{m2}v_x)-C_{r0}\operatorname{sgn}(v_x)-C_{r2}v_x|v_x| \\
\dot v_x&=(F_x-F_{y,f}\sin\delta)/m+v_y\omega \\
\dot v_y&=(F_{y,r}+F_{y,f}\cos\delta)/m-v_x\omega \\
\dot\omega&=(l_fF_{y,f}\cos\delta-l_rF_{y,r})/I_{zz}
\end{aligned}
```

Euler esplicito: `xp_next = xp + Tp * rhs(xp, up)`, con tutte le derivate valutate sul medesimo stato precedente. Tp iniziale 0.001 s. Le formule di deriva richiedono vx diverso da zero; gestione avvio/arresto aperta (D-11). Forze laterali lineari negli angoli di deriva: non modello Pacejka. Non assumere validità per grandi derive.

Parametri candidati per riprodurre la baseline (Nicoli Castiglia §2.1.1–2.1.2, tabelle 2.1–2.2):

| Parametro | Valore |
|---|---:|
| L | 0.062 m |
| lf | 0.029 m |
| lr | 0.033 m |
| m | 0.041 kg |
| Izz | 27.8e-6 kg m² |
| Cm1 | 0.287 N |
| Cm2 | 0.0545 N s/m |
| Cr0 | 0.0518 N |
| Cr2 | 0.00035 N s²/m² |
| Cf, Cr | 2.0 N/rad ciascuno |

Limiti fisici riportati dalla baseline: d in [0,1], delta in [-0.35,0.35] rad. Non costituiscono vincoli dell'ottimizzazione v1.

## REQ-02 — Geometria locale (§2.3.1–2.3.3)

```math
P_f=(X+l_f\cos\phi,Y+l_f\sin\phi)^T,\quad \psi=\phi
```

Al campione k, frame con origine Pf(k), asse x lungo psi(k), asse y a sinistra. Per ogni punto globale P:

```math
R(\psi)=\begin{bmatrix}\cos\psi&-\sin\psi\\\sin\psi&\cos\psi\end{bmatrix},\qquad P^L=R(\psi_k)^T(P-P_f(k)).
```

Frame fisso nell'intero rollout; stato iniziale locale [0,0]. Eta = psi - psi_k su ramo continuo. Non usare il frame futuro mobile durante la stessa predizione.

## REQ-03 — Modello cinematico discreto (§2.3.1–2.4.3)
Modello non lineare di riferimento (solo verifica): Xf_dot=vf cos(psi+delta), Yf_dot=vf sin(psi+delta), psi_dot=vf sin(delta)/L. Approssimazioni: vf≈vx; piccoli eta e delta, quindi yL_dot=v0(eta+delta), eta_dot=v0 delta/L, avanzamento longitudinale non ottimizzato. v0=vx(k) aggiornato online e congelato sull'orizzonte; modello LTI solo entro il singolo rollout, non globalmente.

```math
x_c=[y_L,\eta]^T,\quad x_c^+=Ax_c+B\delta,\quad
A=\begin{bmatrix}1&v_0T_s\\0&1\end{bmatrix},\quad B=\begin{bmatrix}v_0T_s\\v_0T_s/L\end{bmatrix}.
```

## REQ-04 — Stato aumentato (§2.4.4)
Delta delta(k)=delta(k)-delta(k-1). Stato xi=[yL,eta,delta_previous]^T; inizializzare a [0,0,delta_previous]^T a ogni campione (sterzo effettivamente applicato). Non azzerare lo sterzo precedente quando si resetta il frame.

```math
\xi^+=A_a\xi+B_a\Delta\delta,\quad A_a=\begin{bmatrix}A&B\\0_{1\times2}&1\end{bmatrix},\quad B_a=\begin{bmatrix}B\\1\end{bmatrix},\quad C=\begin{bmatrix}1&0&0\\0&1&0\end{bmatrix}.
```

## REQ-05 — Predizioni (§2.5)
Np >= Nu >= 1 interi. Convenzione approvata D-09: incrementi nulli dopo Nu, quindi sterzo assoluto costante. Stack degli stati dal passo 1 a Np, ingressi da k a k+Nu-1. Con j=1..Np, i=1..Nu:

```math
F_j=A_a^j,\qquad H_{ji}=\begin{cases}A_a^{j-i}B_a&i\le j\\0&i>j\end{cases}
```

```math
\hat\Xi=F\xi+H\Delta U,\quad C_p=I_{N_p}\otimes C,\quad \hat Y=G\Delta U+f,\quad G=C_pH,\quad f=C_pF\xi.
```

| Oggetto | Forma matematica |
|---|---|
| A, B | 2×2, 2×1 |
| Aa, Ba, C | 3×3, 3×1, 2×3 |
| F, H | 3Np×3, 3Np×Nu |
| Cp, G | 2Np×3Np, 2Np×Nu |
| xi, DeltaU | 3×1, Nu×1 |
| f, Yhat, Yr | 2Np×1 |

Convenzione software approvata D-09: matrici NumPy 2D; `xi` shape `(3,)`, ordine `[yL, eta, delta_previous]`; `DeltaU` shape `(Nu,)`, ordine `[Delta_delta(k), ..., Delta_delta(k+Nu-1)]`. Gli stati aumentati predetti sono impilati per campione nell'ordine `[y1, eta1, delta_previous1, y2, eta2, delta_previous2, ...]`, shape `(3*Np,)`. `Yhat`, `f` e `Yr` sono impilati nell'ordine `[y1, eta1, y2, eta2, ...]`, shape `(2*Np,)`. Le matrici NumPy restituite, nell'ordine `F, H, Cp, G, f`, hanno shape rispettive `(3*Np,3)`, `(3*Np,Nu)`, `(2*Np,3*Np)`, `(2*Np,Nu)`, `(2*Np,)`; `B` e `Ba` mantengono le colonne. Validare shape prima di calcolare.

## REQ-06 — Costo (§1.5, §2.3.4, §2.5)
Stack temporale interlacciato `[y1,eta1,y2,eta2,...]` sia per Yhat sia per Yr. Errore laterale = yL_pred - yL_ref, angolare = eta_pred - eta_ref sul ramo continuo. Non usare distanza ortogonale come errore interno (la §2.3.5 non è adottata). Pesi proposti costanti sull'orizzonte:

```math
Q_s=\operatorname{diag}(q_y,q_\eta),\quad \bar Q=I_{N_p}\otimes Q_s,\quad \bar R=rI_{N_u},\quad q_y,q_\eta\ge0,\ r>0
```

```math
J=(G\Delta U+f-Y_r)^T\bar Q(G\Delta U+f-Y_r)+\Delta U^T\bar R\Delta U.
```

Qbar: 2Np×2Np; Rbar: Nu×Nu. Pesi da tarare tenendo conto delle unità; confronto fra valori numerici di pesi di metri e radianti non direttamente significativo.

Contratto software REQ-06: `build_weight_matrices(Np,Nu,q_y,q_eta,r) -> Qbar,Rbar` costruisce i pesi senza valori predefiniti; `evaluate_cost(G,f,Yr,DeltaU,Qbar,Rbar) -> float` valuta J senza risolvere il problema di ottimizzazione. Ammissibilità: `q_y` e `q_eta` finiti e non negativi; `r` finito e strettamente positivo. Shape: `G (2*Np,Nu)`, `f (2*Np,)`, `Yr (2*Np,)`, `DeltaU (Nu,)`, `Qbar (2*Np,2*Np)`, `Rbar (Nu,Nu)`. `f` e `Yr` usano l'ordine interlacciato D-09 `[y1,eta1,y2,eta2,...]`; `DeltaU` è ordinato dal primo all'ultimo incremento ottimizzato. `Qbar` deve essere simmetrica semidefinita positiva e `Rbar` simmetrica definita positiva.

## REQ-07 — Ottimizzazione analitica (§1.7, §2.5; D-07)
M=GᵀQbarG+Rbar, b=GᵀQbar(Yr-f). Risolvere `M @ delta_U = b` mediante `np.linalg.solve(M,b)`, senza inversione esplicita. M positiva definita per Rbar positiva definita. Nessun vincolo nel problema v1; nessun solver QP richiesto. Applicare solo delta_request=delta_previous+delta_U[0]. Gestione dei comandi non fisici: D-10. Registrare errori numerici e non procedere silenziosamente in caso di input non finiti o solve fallita.

## REQ-08 — Generatore dei riferimenti (§2.3.3, §2.6)
Percorso ordinato di waypoint globali interpretato come percorso del punto guida anteriore. Precalcolare segmenti `di=Pi+1-Pi`, lunghezze `li=norm(di)`, ascisse cumulative `S0=0, Si+1=Si+li`. Per segmento non degenere calcolare:

```math
t_i=\operatorname{clip}\left(\frac{(P_f-P_i)^Td_i}{d_i^Td_i},0,1\right),\quad Z_i=P_i+t_id_i.
```

Scegliere il segmento che minimizza ||Pf-Zi|| (criterio locale ai crossing da approvare). s0=Si+ti li. Per j=1..Np: sj=s0+j v0 Ts. Individuare segmento contenente sj; interpolare linearmente Pr,j=Pi+(sj-Si)di/li. Tangente proposta per polilinea: atan2(di_y,di_x), da rendere continua sull'orizzonte (primo angolo relativo sul ramo vicino a zero, successivi unwrap). Trasformare Pr,j nel frame di REQ-02 e ottenere eta_r,j=psi_r,j-psi_k. Restituire Yr interlacciato. La tangente rappresenta direzione del percorso anteriore, non esattamente yaw del corpo in curva: approssimazione approvata, da validare. Non applicare correzioni delta_r senza autorizzazione. Policy per vertici, segmenti nulli, fine percorso, circuiti e crossing: D-12.

## REQ-09 — PI longitudinale (§2.1, §2.7 incompleta; Nicoli Castiglia §3.3)
Errore ev=vx_ref-vx. D-13 approva l'integrazione rettangolare prima del comando candidato: I_candidate=I+Tpi ev; d_raw=Kp ev+Ki I_candidate. Duty applicato saturato in [0,1]. L'integratore assume I_candidate salvo anti-windup direzionale: bloccare l'aggiornamento se d_raw>1 ed ev>0 oppure se d_raw<0 ed ev<0; consentirlo quando l'errore spinge fuori dalla saturazione. Stato integrale iniziale zero, reset esplicito. Distinguere duty raw, applicato e integrale nei diagnostici. Kp=10 e Ki=5 sono guadagni provvisori per il gradino nominale, non taratura MPC verificata.

## REQ-10 — Ciclo di simulazione (§1.8, §2.2.3, §2.8 incompleta)
A ogni tick MPC acquisire stato, calcolare Pf/frame/v0, azzerare yL ed eta iniziali, costruire matrici, generare Yr, risolvere e applicare primo incremento. Mantenere sterzo applicato fino al prossimo tick. PI aggiornato secondo Tpi; plant integrato secondo Tp. Proposta: scheduler a tick interi con Ts/Tp e Tpi/Tp interi positivi, entrambi i controllori leggono lo stesso stato prima di integrare quando i tick coincidono. Loggare stato vero e misurato distintamente, comandi richiesti/applicati, esito del solve, tempi, riferimenti e predizioni.

## REQ-11 — Metriche e confronto (§2.3.4, introduzione)
Errore geometrico globale indipendente dall'MPC: distanza minima dal segmento finito (con ramo coerente agli incroci), stesso punto fisico per tutti i controllori. MAE, RMSE, max; RMSE velocità e angolo; RMS incrementi, variazione totale sterzo, superamenti limiti, tempi di calcolo e completamento percorso. Separare confronto ideale non limitato e confronto con attuatori limitati in maniera comune. Baseline principale: Pure Pursuit + P laterale + PI (Nicoli Castiglia fase 3). La definizione finale di metrica, scenari e soglie è in VALIDATION e D-14.

## Interfacce e struttura proposte (adattare dopo ispezione repository)
| Modulo | Funzione/contratto indicativo | REQ |
|---|---|---|
| models/dynamic_bicycle.py | rhs(state, input, params) -> (6,) | 01 |
| simulation/integrator.py | euler_step(state,input,params,Tp) -> (6,) | 01 |
| reference/geometry.py | front_point(state,lf), to_local(points,origin,psi), to_global(points,origin,psi) | 02 |
| models/kinematic_bicycle.py | build_discrete_model(v0,Ts,L) -> A,B | 03 |
| controllers/mpc/augmented_model.py | augment(A,B) -> Aa,Ba,C | 04 |
| controllers/mpc/prediction.py | build_prediction(Aa,Ba,C,Np,Nu,xi) -> F,H,Cp,G,f | 05 |
| controllers/mpc/cost.py | build_weight_matrices(Np,Nu,q_y,q_eta,r) -> Qbar,Rbar; evaluate_cost(G,f,Yr,DeltaU,Qbar,Rbar) -> J | 06 |
| controllers/mpc/optimizer.py | solve_mpc(G,f,Yr,Qbar,Rbar) -> DeltaU | 06–07 |
| reference/path.py | lunghezze, proiezione, interpolazione | 08 |
| reference/reference_generator.py | generate_reference(path,state,v0,Ts,Np,lf) -> Yr | 08 |
| controllers/pi_controller.py | PI.step(v_ref,vx,Tpi) -> duty | 09 |
| controllers/mpc/mpc_controller.py | step(state,path,delta_previous) -> comando e diagnostica | 10 |
| simulation/simulator.py | run(config,controller,plant,path) -> log | 10 |
| evaluation/metrics.py | evaluate(log,path) -> metriche | 11 |

Dipendenze minime proposte: NumPy, SciPy (oracoli), pytest, Matplotlib. Versioni fissate dopo verifica ambiente; preservare API esistenti se disponibili.
