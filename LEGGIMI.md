# L'universo che accelera 1.5

**Novità della 1.5: «Due futuri».** Nella pagina c'è una terza sezione (linguetta «Due futuri», tasto 3; `--gonfia` e i link restano uguali, `universo.html?sezione=futuri` la apre direttamente): due finestre con la stessa parte di universo, gli ammassi di galassie fermi nelle distanze di oggi e noi al centro. Un messaggio di luce parte oggi da noi (anello azzurro). Con la costante cosmologica non andrà mai oltre 15,4 miliardi di anni luce e l'orizzonte degli eventi (cerchio d'oro tratteggiato) si stringe fino a lasciare fuori quasi tutto; con l'energia oscura che cambia (miglior modello di fondo cosmico + DESI + Pantheon+) l'accelerazione finisce fra circa 11 miliardi di anni, non c'è orizzonte e il messaggio prima o poi raggiunge tutte le galassie. A destra il grafico a(t) in scala logaritmica fino a 100 miliardi di anni (×500 contro ×6). Lo sfondo animato e il modo «a tutto schermo» passano anche da questa sezione. Il video finisce con lo stesso capitolo (20 secondi in più, con due toni: quello di Λ sale, l'altro scende). **Fondo cosmico come DESI:** al posto di R e l_A di Planck 2018 il programma usa la compressione (θ*, ω_b, ω_bc) dell'Appendice A di DESI DR2 (Planck PR4); w0 e wa restano quasi uguali e tornano con quelli pubblicati, i σ salgono di poco (2,3 / 2,3 / 3,3 / 2,8). Il mezzo punto che resta rispetto ai valori pubblicati viene dalla lente gravitazionale del fondo cosmico, che DESI usa nei risultati principali: non sposta w0 e wa ma rende più netta la differenza dalla costante cosmologica.


**Novità della 1.4: «L'energia oscura cambia?»** Il programma scarica (da `github.com/CobayaSampler/sn_data`, in `confronti/union3/` e `confronti/des_dovekie/`) altri due campioni di supernove, Union3 (22 punti, Rubin+2023) e DES-Dovekie (1820 supernove ricalibrate, Popovic+2025), e rifà con loro l'universo piatto e il triangolo Ω_m–Ω_Λ: Ω_m = 0,356 ± 0,027 (pubblicato 0,356) e 0,331 ± 0,015 (pubblicato 0,330 ± 0,015). Poi l'energia oscura che cambia, w(a) = w0 + wa (1 − a), unendo BAO di DESI DR2 (con l'orizzonte sonoro calcolato) e il fondo cosmico di Planck 2018 riassunto in R e l_A (Chen, Huang e Wang 2019): fondo cosmico + DESI w0 = −0,42 ± 0,23, wa = −1,76 ± 0,67 (DESI: −0,42 ± 0,21, −1,75 ± 0,58); + Pantheon+ −0,85 / −0,54 (DESI: −0,838 / −0,62); + Union3 −0,68 / −1,03 (−0,667 / −1,09); + DES-Dovekie −0,82 / −0,67 (Popovic: −0,803 / −0,72), a 2,2 – 3,2 σ dalla costante cosmologica (pubblicati 2,8 – 3,8 σ: il fondo cosmico in due numeri ne perde un po'). Nuova scheda **Confronto** (tre campioni, w0–wa con i punti pubblicati, «due futuri»), nuova pagina nel PDF, una voce nuova sul poster e, nell'«universo che si gonfia», il confronto **«energia oscura che cambia»** (tratteggio viola): stesso passato, ma l'accelerazione finirebbe fra circa 11 miliardi di anni. Il primo calcolo dura un minuto in più, poi resta nella cache. Autotest: 23 prove di cosmologia e confronto con la letteratura.


**Novità della 1.3:** «Crea il video (MP4)»: 60 secondi in 1920 × 1080 dal Big Bang a 20 miliardi di anni nel futuro, il nostro universo accanto a uno di sola materia, il grafico a(t), l'orologio, le fasi «frena / accelera» e il suono dell'espansione; in italiano o in inglese (tendina «Lingua del video»), con «Ferma il video» (serve ffmpeg; qualche minuto). «Sfondo animato…»: un unico file `~/Immagini/Universo_sfondo/universo_sfondo.html` (dati compresi) che alterna da solo il viaggio e l'universo che si gonfia, senza riquadri e con il cursore normale, per Hidamari (Ubuntu, «Pagina web») o Lively Wallpaper (Windows, da GitHub). Da riga di comando: `--video` (con `--lingua en`) e `--sfondo`.

**Novità della 1.2:** la pagina si dispone da sola secondo la misura della finestra (provata da 1100 × 600 a 1920 × 1000 punti): i comandi stanno fra la colonna di sinistra e il bordo destro, il diagramma piccolo e la scheda della supernova si accorciano o spariscono se manca posto, linguette e orologio si restringono e vanno a capo, il grafico «Come cresce l'universo» e la sua legenda si fermano sopra i comandi. Nella 1.1 con lo schermo ingrandito i riquadri si sovrapponevano.

**Novità della 1.1:** nella pagina, quando i riquadri sono nascosti, in basso a destra c'è il pulsante «Mostra i riquadri (H)» (nella 1.0 si poteva solo premere H); legenda del grafico a(t) tutta dentro il suo riquadro; i risultati dei calcoli restano in `cache/risultati.pkl` e dal secondo avvio il programma è pronto subito (si ricalcola da solo se cambiano i file o la versione).

Le supernove di tipo Ia del catalogo Pantheon+ e l'energia oscura: rifare con dati veri la scoperta del Nobel 2011, vederla e ascoltarla.
© 2026 Edoardo Battistel · licenza BSD-3

## Cosa fa
- **Il viaggio tra le supernove** (pagina WebGL): 1543 supernove nella loro posizione vera nel cielo e alla loro distanza (calcolata con i parametri misurati), colorate dall'azzurro (vicine) al rosso (luce partita quasi 10 miliardi di anni fa). Si parte dalla Via Lattea e si vola verso l'esterno: un guscio dorato segna fin dove si è arrivati nel tempo e le supernove si accendono quando le raggiunge; cerchi dei «miliardi di anni fa»; orologio; diagramma di Hubble in piccolo che mostra quanto sono deboli; clic su una supernova = scheda (redshift, quando è partita la luce, anno, sondaggi, quanto è più debole che in un universo di sola materia, immagine Legacy Survey DR10 o DSS2 se c'è rete).
- **L'universo che si gonfia** (stessa pagina): una finestra di galassie che si allontanano seguendo a(t) dal Big Bang a 30 miliardi di anni nel futuro, accanto a un universo «sbagliato» (solo materia, molta materia che si richiude nel Big Crunch, universo vuoto); grafico a(t), fasi «frena / accelera», righello delle distanze, H₀ delle supernove o di Planck, suono che segue la velocità di espansione.
- **Calcoli** (con la matrice di covarianza intera STAT+SYS): ΛCDM piatto, Ω_m–Ω_Λ liberi, w libero, H₀ con le Cefeidi, BAO di DESI DR2 sulla stessa griglia, MCMC con numpy, età dell'universo, inizio dell'accelerazione, storia a(t). **Sui dati veri: Ω_m = 0,332 ± 0,018 (Brout+2022: 0,334 ± 0,018), H₀ = 73,5 ± 1,0 (73,5 ± 1,1), w = −0,91 ± 0,15 (−0,90 ± 0,14), DESI Ω_m = 0,298 ± 0,008 (0,2975 ± 0,0086).**
- **Ascolta l'espansione**: un suono (WAV, 42 s) in cui la nota segue la velocità di espansione: scende finché la materia frena, risale quando vince l'energia oscura.
- **Poster** in inglese (PNG 4680 × 3300, A2 a 200 dpi), PDF con tutti i grafici, CSV delle supernove, JSON dei risultati.
- Pagina: trascina = gira, rotella o frecce su/giù = avvicinarsi, frecce sinistra/destra = spostarsi di lato, doppio clic = torna al centro, spazio = pausa, H = nasconde i riquadri, 1/2 = le due sezioni. `universo.html?modo=salvaschermo` = senza riquadri, le due sezioni si alternano.

## Uso
    python3 energia_oscura.py                 finestra
    python3 energia_oscura.py --autotest      prove dei calcoli e della finestra
    python3 energia_oscura.py --viaggio       solo la pagina (senza finestra)
    python3 energia_oscura.py --gonfia        la pagina aperta sull'universo che si gonfia
    python3 energia_oscura.py --salvaschermo  a tutto schermo
    python3 energia_oscura.py --poster        poster + PDF + CSV + JSON (senza finestra)
    bash crea_eseguibile_ubuntu.sh            autotest, compilazione, installazione (menu e Scrivania)

I dati sono in `~/Scrivania/Astronomia/Energia_oscura/` (`pantheon_plus/`, `confronti/desi_dr2/`): li ha scaricati la prova di rete
(`../prova_rete/prova_rete_energia_oscura.py`); se mancano il programma li scarica da GitHub. La covarianza letta una volta va in
`cache/covarianza.npy`. Risultati in `~/Scrivania/Astronomia/Energia_oscura/Risultati/<data>/`, la pagina in `…/Energia_oscura/pagina/`.
Solo numpy, matplotlib e Pillow (niente astropy né scipy).

## Dati (da citare)
- Pantheon+: Scolnic et al. 2022, ApJ 938, 113; Brout et al. 2022, ApJ 938, 110 – github.com/PantheonPlusSH0ES/DataRelease
- Distanze delle Cefeidi SH0ES: Riess et al. 2022, ApJL 934, L7
- DESI DR2 BAO: DESI Collaboration 2025 (file gaussiani di github.com/CobayaSampler/bao_data)
- Planck 2018 VI: Planck Collaboration 2020, A&A 641, A6
- Immagini: DESI Legacy Imaging Surveys DR10; DSS2 tramite SkyView
