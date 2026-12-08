#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
L'universo che accelera 1.5 – le supernove di Pantheon+ e l'energia oscura: vederla, ascoltarla, misurarla
© 2026 Edoardo Battistel · licenza BSD-3

Finestra costruita con la libreria comune finestra_comune.py 1.1.
Uso:
    python3 energia_oscura.py                  finestra
    python3 energia_oscura.py --autotest       prove dei calcoli + finestra (controlla_finestra)
    python3 energia_oscura.py --scala 200      dimensione del testo all'avvio
    python3 energia_oscura.py --viaggio        prepara e apre «Il viaggio tra le supernove», senza finestra
    python3 energia_oscura.py --gonfia         apre direttamente «L'universo che si gonfia»
    python3 energia_oscura.py --salvaschermo   viaggio e universo che si gonfia a tutto schermo, senza riquadri
    python3 energia_oscura.py --poster         poster + PDF + CSV + JSON, senza finestra
    python3 energia_oscura.py --video          video MP4 di 60 s con il suono (--lingua en per l'inglese)
    python3 energia_oscura.py --sfondo         pagina unica per lo sfondo animato (Lively, Hidamari)
    (con --dati CARTELLA per usare un'altra cartella dei dati)
"""
import argparse
import os
import shutil
import sys
import tempfile
import time
import traceback
from pathlib import Path

import motore_eo as me

VERSIONE = me.VERSIONE
NOME = "L'universo che accelera"
PASSI_MCMC = ["10000", "20000", "50000", "100000"]
LINGUE_VIDEO = {"Italiano": "it", "English": "en"}
BASE = dict(passi_mcmc="20000", cartella_dati="", lingua_video="Italiano")
SFONDO = Path.home() / "Immagini" / "Universo_sfondo"

NOTE = (
    ("La scoperta", "Nel 1998 due gruppi di astronomi (Perlmutter; Schmidt e Riess) misurarono la luce di supernove di "
     "tipo Ia lontane per capire quanto stesse rallentando l'espansione dell'universo. Trovarono il contrario: le "
     "supernove lontane sono più deboli, quindi più lontane, di quanto permetterebbe un universo che frena. "
     "L'espansione accelera. Premio Nobel per la fisica 2011."),
    ("Perché le supernove Ia", "Sono nane bianche che esplodono quando superano una massa limite: tutte con quasi la "
     "stessa luminosità vera. Dopo una correzione per la forma della curva di luce e per il colore (formula di Tripp) "
     "sono «candele standard»: dalla luce che arriva si ricava la distanza (modulo di distanza μ). Il redshift z dice "
     "di quanto si è stirata la luce durante il viaggio, cioè di quanto si è espanso l'universo nel frattempo."),
    ("I dati", "Pantheon+ riunisce 1701 curve di luce di 1550 supernove (18 sondaggi diversi, z da 0,001 a 2,26) con "
     "una matrice di covarianza che contiene tutti gli errori sistematici. Il programma la usa intera: è il modo giusto "
     "(il README di Pantheon+ avverte di non usare solo gli errori diagonali). Le 77 curve nelle galassie con le "
     "Cefeidi tarano la luminosità vera e quindi H₀."),
    ("I calcoli", "Universo piatto con energia oscura (ΛCDM), Ω_m e Ω_Λ liberi, energia oscura con w libero, H₀ con le "
     "Cefeidi (minimi quadrati generalizzati esatti), BAO di DESI DR2 sulla stessa griglia, MCMC (Metropolis adattivo "
     "con numpy) su Ω_m e Ω_Λ, età dell'universo e storia dell'espansione a(t) risolvendo l'equazione di Friedmann. "
     "Dalla 1.4: gli stessi conti con Union3 e DES-Dovekie e la griglia w0–wa (31 × 33 punti, per ognuno il miglior "
     "Ω_m e H₀) con fondo cosmico + DESI, da soli e con ciascun campione di supernove: circa un minuto in più, "
     "poi i risultati restano nella cache."),
    ("Tre campioni di supernove", "Dalla 1.4 il programma rifà i conti anche con Union3 (Rubin e altri 2023: 2087 "
     "supernove riassunte in 22 punti) e con DES-Dovekie (Popovic e altri 2025: le 1600 supernove della Dark Energy "
     "Survey ricalibrate, più 200 vicine). Sono misure in buona parte indipendenti, con tarature diverse: nella scheda "
     "«Confronto» le tre zone colorate del triangolo si sovrappongono. Anche questi campioni dicono che l'espansione "
     "accelera."),
    ("L'energia oscura cambia?", "Se l'energia oscura fosse la costante cosmologica Λ, la sua pressione sarebbe sempre "
     "w = −1. Il modello più semplice che la lascia cambiare è w(a) = w0 + wa (1 − a): w0 è il valore di oggi, wa dice "
     "come cambiava nel passato. Le supernove da sole non bastano: il programma le unisce ai BAO di DESI DR2 (con "
     "l'orizzonte sonoro calcolato) e al fondo cosmico di Planck riassunto in tre numeri (l'angolo θ* sotto cui "
     "vediamo l'orizzonte sonoro e le densità di barioni e di materia), come fa DESI. Con tutti e tre i campioni il "
     "miglior modello sta con w0 > −1 e wa < 0, come trovato da DESI nel 2025, a 2–3 σ dalla costante cosmologica: un "
     "indizio, non ancora una scoperta (servono 5 σ). I valori di w0 e wa tornano con quelli pubblicati, i σ vengono "
     "circa mezzo punto più bassi: DESI usa anche la lente gravitazionale del fondo cosmico, che non sposta w0 e wa "
     "ma rende più netta la differenza dalla costante cosmologica."),
    ("Due futuri", "Con la costante cosmologica l'universo accelera per sempre: fra 100 miliardi di anni sarà 500 volte "
     "più grande e le altre galassie saranno sparite dal cielo. Se l'energia oscura continuasse a cambiare come dicono "
     "i dati, l'accelerazione finirebbe fra circa una decina di miliardi di anni e l'espansione tornerebbe a rallentare. "
     "È un'estrapolazione: la formula w0–wa descrive bene il passato misurato, non è detto che valga per il futuro. "
     "Dalla 1.5 lo si vede nella pagina («Due futuri», tasto 3): un messaggio di luce partito oggi da noi, che con "
     "Λ non supera mai 15 miliardi di anni luce mentre l'orizzonte si stringe, e con l'energia oscura che cambia "
     "prima o poi raggiunge tutte le galassie. Anche il video finisce con questo capitolo."),
    ("La tensione di Hubble", "Le supernove tarate con le Cefeidi danno H₀ ≈ 73 km/s/Mpc; il fondo cosmico (Planck), "
     "con il modello ΛCDM, ne prevede ≈ 67. La differenza è di circa 5 deviazioni standard e non è ancora spiegata: "
     "potrebbe essere un errore sistematico in uno dei metodi o un segno di fisica nuova. Il programma mostra "
     "entrambe le età che ne seguono (circa 12,5 e 13,6–13,8 miliardi di anni)."),
    ("Limiti di questa versione", "Le supernove con z < 0,01 sono escluse dalla cosmologia (velocità proprie delle "
     "galassie). Nella storia dell'espansione non c'è la radiazione (conta solo nei primi centomila anni). Le distanze "
     "del viaggio 3D usano Ω_m misurato e H₀ delle Cefeidi. Le immagini delle galassie (Legacy Survey, DSS) servono "
     "la rete e mostrano il campo attorno alla supernova, di solito dopo che si è spenta."),
    ("Da citare", "\n".join(me.FONTI)),
)


class Programma:
    def __init__(self, autotest=False, scala=None, cartella_dati=None):
        import finestra_comune as fc
        from tkinter import ttk
        import tkinter as tk
        self.fc, self.tk, self.ttk = fc, tk, ttk
        self.autotest = autotest
        f = self.f = fc.Finestra("EnergiaOscura", f"{NOME} {VERSIONE} – supernove ed energia oscura",
                                 programma="energia_oscura", icona="energia_oscura.png", versione=VERSIONE,
                                 impostazioni_base=BASE, autotest=autotest, scala=scala)
        self.imp = f.impostazioni
        f.stato = lambda testo, _orig=fc.Finestra.stato: _orig(f, self.breve(testo))
        self.cartella_dati = Path(cartella_dati or self.imp.get("cartella_dati") or me.DATI)
        self.d = None
        self.ris = None
        self.mc = None
        self.cartella = None
        self.pagina = None
        self.suono = None
        self.ultimo_wav = None
        self.errori = []
        self.lavoro_carica = None
        self.lavoro_mcmc = None
        self.lavoro_salva = None
        self.lavoro_pagina = None
        self.lavoro_suono = None
        self.lavoro_video = None
        self.lavoro_sfondo = None
        self.ultimo_video = None
        self.ultimo_sfondo = None
        self._costruisci()
        f.alla_chiusura(self.chiudendo)
        f.radice.after(200, lambda: self.carica(rete=True))   # scarica solo ciò che manca (1.4: Union3, DES-Dovekie)

    # ------------------------------------------------------------------ finestra
    def _costruisci(self):
        fc, ttk, tk, f = self.fc, self.ttk, self.tk, self.f
        pannello = fc.PannelloDiviso(f.corpo)
        pannello.pack(fill="both", expand=True)
        col = self.colonna = fc.ColonnaScorrevole(pannello)
        destra = ttk.Frame(pannello)
        pannello.metti(col, destra)
        i = col.interno
        intro = fc.Etichetta(i, "Le supernove lontane sono più deboli del previsto: l'universo accelera. "
                                "Rifai la scoperta del Nobel 2011 con 1550 supernove vere.", style="Piccolo.TLabel")
        col.aggiungi(intro)
        f.nascondi_da_scala(intro)
        riga = fc.RigaPulsanti(i)
        self.b_viaggio = riga.pulsante("Il viaggio tra le supernove", lambda: self.apri_pagina("viaggio"), grande=True)
        col.aggiungi(riga)
        riga = fc.RigaPulsanti(i)
        self.b_gonfia = riga.pulsante("L'universo che si gonfia", lambda: self.apri_pagina("gonfia"), grande=True)
        col.aggiungi(riga)
        self.info = col.aggiungi(fc.Etichetta(i, "Carico i dati…"))
        riga_a = fc.RigaPulsanti(i)
        self.b_ascolta = riga_a.pulsante("Ascolta l'espansione", self.ascolta)
        self.b_ferma = riga_a.pulsante("Ferma", self.ferma_suono)
        col.aggiungi(riga_a)
        lv = self.imp.get("lingua_video") if self.imp.get("lingua_video") in LINGUE_VIDEO else BASE["lingua_video"]
        self.t_lingua = col.aggiungi(fc.RigaTendina(i, "Lingua del video", list(LINGUE_VIDEO), tk.StringVar(f.radice, value=lv),
                                                    comando=lambda v: self.imp.imposta("lingua_video", v)))
        riga_v = fc.RigaPulsanti(i)
        self.b_video = riga_v.pulsante("Crea il video (MP4)", self.crea_video)
        self.b_ferma_video = riga_v.pulsante("Ferma il video", self.ferma_video)
        col.aggiungi(riga_v)
        riga_s = fc.RigaPulsanti(i)
        self.b_sfondo = riga_s.pulsante("Sfondo animato…", self.crea_sfondo)
        col.aggiungi(riga_s)
        passi = self.imp.get("passi_mcmc") if self.imp.get("passi_mcmc") in PASSI_MCMC else BASE["passi_mcmc"]
        self.t_passi = col.aggiungi(fc.RigaTendina(i, "Passi dell'MCMC", PASSI_MCMC, tk.StringVar(f.radice, value=passi),
                                                   comando=lambda v: self.imp.imposta("passi_mcmc", v)))
        riga_m = fc.RigaPulsanti(i)
        self.b_mcmc = riga_m.pulsante("Avvia l'MCMC", self.avvia_mcmc)
        self.b_ferma_mcmc = riga_m.pulsante("Ferma l'MCMC", self.ferma_mcmc)
        col.aggiungi(riga_m)
        self.suggerimento = col.aggiungi(fc.Suggerimento(i))
        riga2 = fc.RigaPulsanti(i)
        self.b_aggiorna = riga2.pulsante("Aggiorna i dati", lambda: self.carica(rete=True, riscarica=True))
        self.b_cartella_dati = riga2.pulsante("Cartella dei dati…", self.scegli_cartella_dati)
        col.aggiungi(riga2)
        col.aggiungi(f.tendina_scala(i))
        # schede (nomi corti, regola 19)
        sc = self.schede = fc.Schede(destra)
        sc.pack(fill="both", expand=True)
        self.grafici = {}
        for chiave, nome, file in (("hubble", "Hubble", "hubble_diagram"), ("triangolo", "Triangolo", "omega_m_omega_lambda"),
                                   ("espansione", "Espansione", "expansion_history"), ("w", "w", "dark_energy_w"),
                                   ("mcmc", "MCMC", "mcmc"),
                                   ("confronto", "Confronto", "comparison_evolving_dark_energy")):
            g = fc.Grafico(sc.aggiungi(nome), nome_file=file)
            g.pack(fill="both", expand=True)
            self.grafici[chiave] = g
        pag = sc.aggiungi("Risultati", padding=8)
        pag.columnconfigure(0, weight=1)
        pag.rowconfigure(0, weight=1)
        self.testo = tk.Text(pag, wrap="word", font="TkDefaultFont", width=1, height=1, padx=10, pady=8,
                             relief="flat", state="disabled")
        sb = ttk.Scrollbar(pag, orient="vertical", command=self.testo.yview)
        self.testo.configure(yscrollcommand=sb.set)
        self.testo.grid(row=0, column=0, sticky="nsew")
        sb.grid(row=0, column=1, sticky="ns")
        self.testo.tag_configure("titolo", font="FCTitolo", spacing1=10, spacing3=4)
        self.testo.tag_configure("risultato", foreground="#92400e", spacing3=6)
        self._scrivi_testo()
        self.registro = fc.Registro(sc.aggiungi("Registro"))
        self.registro.pack(fill="both", expand=True)
        b = f.barra
        self.b_salva = b.pulsante("Salva poster e risultati", self.salva, grande=True)
        self.b_viaggio2 = b.pulsante("Apri il viaggio", lambda: self.apri_pagina("viaggio"))
        b.pulsante("Apri la cartella dei risultati", self.apri_cartella)
        b.pulsante("Esci", f.chiudi)
        self.da_accendere = [self.b_viaggio, self.b_gonfia, self.b_viaggio2, self.b_salva, self.b_ascolta, self.b_mcmc,
                             self.b_video, self.b_sfondo]
        for w in self.da_accendere + [self.b_ferma_mcmc, self.b_ferma_video]:
            w.state(["disabled"])

    def _scrivi_testo(self):
        t = self.testo
        t.configure(state="normal")
        t.delete("1.0", "end")
        if self.ris is not None:
            t.insert("end", "Risultati\n", "titolo")
            for riga in me.testo_risultati(self.d, self.ris, "it", self.mc).split("\n"):
                t.insert("end", "• " + riga + "\n", "risultato")
        for titolo, testo in NOTE:
            t.insert("end", titolo + "\n", "titolo")
            t.insert("end", testo + "\n")
        t.configure(state="disabled")

    # ------------------------------------------------------------------ messaggi
    def avvisa(self, testo):
        self.registro.scrivi(f"{time.strftime('%H:%M:%S')}  {testo}")
        self.f.stato(self.breve(testo))
        if self.autotest:
            print("   ·", testo, flush=True)

    @staticmethod
    def breve(testo, massimo=90):
        """Riga di stato corta (regola 22a): una riga, percorsi ridotti al nome del file."""
        riga = str(testo).splitlines()[0] if str(testo).strip() else ""
        riga = " ".join(Path(p).name if "/" in p and len(p) > 25 else p for p in riga.split(" "))
        return riga if len(riga) <= massimo else riga[:massimo - 1] + "…"

    def _errore(self, titolo, testo):
        self.errori.append(f"{titolo}: {testo[-500:]}")
        self.registro.scrivi(testo)
        self.f.errore(titolo, testo[-3000:])

    # ------------------------------------------------------------------ dati e calcoli
    def carica(self, rete=True, riscarica=False):
        cartella = self.cartella_dati
        self.avvisa(f"carico i dati da {cartella}…")
        if riscarica:
            for nome in (me.FILE_DAT, me.FILE_COV):
                p = cartella / "pantheon_plus" / nome
                if p.exists():
                    p.rename(p.with_suffix(p.suffix + ".vecchio"))

        def lavoro(avvisa, fermo):
            try:
                d = me.carica_tutto(cartella, avvisa, rete=rete)
            finally:
                if riscarica:          # se lo scaricamento è fallito rimette i file vecchi
                    for nome in (me.FILE_DAT, me.FILE_COV):
                        p = cartella / "pantheon_plus" / nome
                        v = p.with_suffix(p.suffix + ".vecchio")
                        if v.exists():
                            v.replace(p) if not p.exists() else v.unlink()
            ris = me.calcola_tutto(d, avvisa) if self.autotest else me.calcola_con_cache(d, avvisa)
            return d, ris
        self.lavoro_carica = self.fc.Lavoro(self.f, lavoro, al_termine=self._caricato,
                                            al_errore=lambda t: self._errore("Dati non caricati", t),
                                            al_messaggio=self.avvisa, pulsanti=[self.b_cartella_dati, self.b_aggiorna])

    def _caricato(self, valore):
        self.d, self.ris = valore
        self.mc = None
        for w in self.da_accendere:
            w.state(["!disabled"])
        self._mostra()
        self.avvisa("pronto: " + self.d.riassunto())

    def _mostra(self):
        d, ris = self.d, self.ris
        righe = me.tabella_supernove(d, ris)
        self.grafici["hubble"].disegna(lambda fig: me.disegna_hubble(fig, d, ris, righe))
        self.grafici["triangolo"].disegna(lambda fig: me.disegna_triangolo(fig, d, ris, self.mc))
        self.grafici["espansione"].disegna(lambda fig: me.disegna_espansione(fig, d, ris))
        self.grafici["w"].disegna(lambda fig: me.disegna_w(fig, d, ris))
        self.grafici["mcmc"].disegna(lambda fig: me.disegna_mcmc(fig, d, ris, self.mc))
        self.grafici["confronto"].disegna(lambda fig: me.disegna_confronto(fig, d, ris))
        p, h, der = ris["piatto"], ris["h0"], ris["derivate"]
        v = me._v
        self.info.configure(text="\n".join([
            f"{len(righe)} supernove, {ris['n_sn']} curve di luce usate",
            f"energia oscura: {v(100 * p['ol'], 1)} %, materia {v(100 * p['om'], 1)} %",
            f"H₀ = {v(h['h0'], 1)} ± {v(h['h0_err'], 1)} km/s/Mpc",
            f"accelera da {v(der['t_transizione_fa'], 1)} miliardi di anni",
            f"età: {v(der['eta'], 1)} miliardi di anni"]))
        mancano = [m for m in d.mancano if m in me.DESI_FILE]
        self.suggerimento.mostra("Mancano i file di DESI: «Aggiorna i dati» prova a scaricarli." if mancano else "")
        self._scrivi_testo()

    def scegli_cartella_dati(self):
        p = self.f.scegli_cartella("Cartella dei dati (quella della prova di rete)", self.cartella_dati)
        if not p:
            return
        self.cartella_dati = Path(p)
        self.imp.imposta("cartella_dati", p)
        self.carica()

    # ------------------------------------------------------------------ MCMC
    def avvia_mcmc(self, passi=None):
        if self.d is None:
            return
        passi = passi or int(self.t_passi.get())
        d = self.d
        self.b_ferma_mcmc.state(["!disabled"])

        def fine(mc):
            self.mc = mc
            self.b_ferma_mcmc.state(["disabled"])
            self.avvisa(f"MCMC finito: {mc['passi']} passi, Ω_m = {mc['om'][0]:.3f} ± {mc['om'][1]:.3f}, "
                        f"Ω_Λ = {mc['ol'][0]:.3f} ± {mc['ol'][1]:.3f}")
            self._mostra()
            self.schede.select(self.schede.tabs()[4])

        def errore(t):
            self.b_ferma_mcmc.state(["disabled"])
            self._errore("MCMC non riuscito", t)
        self.avvisa(f"MCMC con {passi} passi…")
        self.lavoro_mcmc = self.fc.Lavoro(self.f, lambda avvisa, fermo: me.mcmc(d, passi, avvisa, fermo), al_termine=fine,
                                          al_errore=errore, al_messaggio=self.avvisa,
                                          pulsanti=[self.b_mcmc, self.b_aggiorna, self.b_cartella_dati])

    def ferma_mcmc(self):
        if self.lavoro_mcmc is not None and self.lavoro_mcmc.attivo:
            self.lavoro_mcmc.ferma()
            self.avvisa("fermo l'MCMC (tengo i passi fatti)…")

    # ------------------------------------------------------------------ suono
    def ascolta(self):
        if self.ris is None:
            return
        self.ferma_suono()
        cartella = (me.DATI / "pagina" / "suoni") if not self.autotest else Path(tempfile.mkdtemp(prefix="eo_suoni_"))
        ris = self.ris

        def fine(info):
            self.ultimo_wav = cartella / info["wav"]
            self.avvisa(f"suono pronto: {info['durata']:.0f} s dal Big Bang a {info['t_max']:.0f} miliardi di anni")
            if not self.autotest:
                self.suona(self.ultimo_wav)
        self.avvisa("preparo il suono dell'espansione…")
        self.lavoro_suono = self.fc.Lavoro(self.f, lambda avvisa, fermo: me.suono_espansione(ris, cartella), al_termine=fine,
                                           al_errore=lambda t: self._errore("Suono non preparato", t),
                                           al_messaggio=self.avvisa, pulsanti=[self.b_ascolta])

    def suona(self, wav):
        import subprocess
        for prog in (["pw-play"], ["paplay"], ["aplay", "-q"], ["ffplay", "-nodisp", "-autoexit", "-loglevel", "quiet"]):
            if shutil.which(prog[0]):
                self.suono = self.fc.avvia_esterno(prog + [str(wav)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                self.f.messaggio("Ascolta l'espansione",
                                 "La nota segue la velocità di espansione dell'universo, dal Big Bang al futuro lontano: "
                                 "scende finché la materia frena, poi risale quando vince l'energia oscura. "
                                 "Un rintocco segna il momento più lento, uno acuto segna oggi.")
                return True
        self.f.messaggio("Ascolta", f"Non trovo un programma per suonare il file:\n{wav}")
        return False

    def ferma_suono(self):
        if self.suono is not None and self.suono.poll() is None:
            try:
                self.suono.terminate()
            except Exception:  # noqa: BLE001
                pass
        self.suono = None

    def chiudendo(self):
        self.ferma_suono()
        for lav in (self.lavoro_mcmc, self.lavoro_video):
            if lav is not None:
                lav.ferma()

    # ------------------------------------------------------------------ video e sfondo animato (1.3)
    def crea_video(self, secondi=60, fps=25):
        if self.ris is None:
            return
        lingua = LINGUE_VIDEO.get(self.t_lingua.get(), "it")
        self.cartella = me.cartella_risultati()
        dest = self.cartella / ("universo_che_accelera.mp4" if lingua == "it" else "accelerating_universe.mp4")
        ris, env = self.ris, self.fc.ambiente_esterno()
        self.b_ferma_video.state(["!disabled"])

        def fine(p):
            self.ultimo_video = p
            self.b_ferma_video.state(["disabled"])
            self.avvisa(f"video pronto: {p.name} ({p.stat().st_size / 1e6:.1f} MB)")
            if not self.autotest:
                self.f.messaggio("Video pronto", f"Ho salvato il video (1920 × 1080, {secondi} s, con il suono):\n{p}")
                self.fc.apri_con_sistema(p)

        def errore(t):
            self.b_ferma_video.state(["disabled"])
            if "video interrotto" in t:
                self.avvisa("video fermato")
            else:
                self._errore("Video non creato", t)
        self.avvisa(f"creo il video ({secondi} s, {secondi * fps} fotogrammi): ci vuole qualche minuto…")
        self.lavoro_video = self.fc.Lavoro(self.f, lambda avvisa, fermo: me.video(ris, dest, secondi, fps, lingua, avvisa, fermo, env),
                                           al_termine=fine, al_errore=errore, al_messaggio=self.avvisa,
                                           pulsanti=[self.b_video, self.b_aggiorna, self.b_cartella_dati])

    def ferma_video(self):
        if self.lavoro_video is not None and self.lavoro_video.attivo:
            self.lavoro_video.ferma()
            self.avvisa("fermo il video…")

    def crea_sfondo(self, cartella=None):
        if self.ris is None:
            return
        cartella = Path(cartella) if cartella else SFONDO
        d, ris = self.d, self.ris

        def fine(p):
            self.ultimo_sfondo = p
            self.avvisa(f"sfondo animato pronto: {p.name}")
            if not self.autotest:
                self.f.messaggio("Sfondo animato",
                                 f"Ho preparato la pagina per lo sfondo animato del desktop:\n{p}\n\n"
                                 "Ubuntu: in Hidamari scegli «Pagina web» e questo file. Windows: in Lively Wallpaper "
                                 "(da scaricare da GitHub, non dal Microsoft Store) trascina il file nella finestra. "
                                 "Le due scene si alternano da sole, senza riquadri.")
        self.lavoro_sfondo = self.fc.Lavoro(self.f, lambda avvisa, fermo: me.esporta_sfondo(d, ris, cartella, risorsa("universo.html"), avvisa),
                                            al_termine=fine, al_errore=lambda t: self._errore("Sfondo non preparato", t),
                                            al_messaggio=self.avvisa, pulsanti=[self.b_sfondo])

    # ------------------------------------------------------------------ pagina e salvataggi
    def apri_pagina(self, sezione="viaggio", apri=True):
        if self.ris is None:
            return
        dest = me.DATI / "pagina" if not self.autotest else Path(tempfile.mkdtemp(prefix="eo_pagina_"))
        d, ris = self.d, self.ris

        def fine(v):
            self.pagina, n = v
            self.avvisa(f"pagina pronta: {n} supernove in {self.pagina.name}")
            if apri and not self.autotest:
                if not apri_nel_browser(self.pagina, sezione=sezione):
                    self.f.messaggio(NOME, f"Apri questo file nel browser:\n{self.pagina}")
        self.lavoro_pagina = self.fc.Lavoro(self.f, lambda avvisa, fermo: me.prepara_pagina(d, ris, dest, risorsa("universo.html"), avvisa),
                                            al_termine=fine, al_errore=lambda t: self._errore("Pagina non preparata", t),
                                            al_messaggio=self.avvisa, pulsanti=[self.b_viaggio, self.b_gonfia, self.b_viaggio2])

    def salva(self):
        if self.ris is None:
            return
        self.cartella = me.cartella_risultati()
        d, ris, mc, cartella = self.d, self.ris, self.mc, self.cartella

        def fine(file):
            self.avvisa(f"salvati {len(file)} file in {cartella.name}")
            if not self.autotest:
                self.f.messaggio("Poster e risultati salvati", "Ho salvato:\n" + "\n".join(str(p) for p in file))
        self.avvisa("salvo poster, PDF, CSV e JSON…")
        self.lavoro_salva = self.fc.Lavoro(self.f, lambda avvisa, fermo: me.salva_risultati(d, ris, cartella, mc), al_termine=fine,
                                           al_errore=lambda t: self._errore("Risultati non salvati", t),
                                           al_messaggio=self.avvisa, pulsanti=[self.b_salva])

    def apri_cartella(self):
        p = self.cartella or me.RISULTATI
        p.mkdir(parents=True, exist_ok=True)
        if not self.fc.apri_con_sistema(p):
            self.f.messaggio("Cartella dei risultati", str(p))

    def avvia(self):
        self.f.avvia()


# =========================================================================== utilità
def risorsa(nome):
    base = getattr(sys, "_MEIPASS", None) or os.path.dirname(os.path.abspath(__file__))
    return os.path.join(base, nome)


def apri_nel_browser(pagina, schermo_intero=False, modo="", sezione=""):
    """Chromium/Chrome in modalità app (finestra senza barre), altrimenti Firefox, altrimenti xdg-open."""
    import subprocess
    try:
        import finestra_comune as fc
        env = fc.ambiente_esterno()
    except Exception:  # noqa: BLE001
        env = dict(os.environ)
        if "LD_LIBRARY_PATH_ORIG" in env:
            env["LD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH_ORIG"]
        elif getattr(sys, "frozen", False):
            env.pop("LD_LIBRARY_PATH", None)
    q = [f"modo={modo}"] if modo else []
    if sezione:
        q.append(f"sezione={sezione}")
    url = Path(pagina).resolve().as_uri() + ("?" + "&".join(q) if q else "")
    for prog in ("chromium", "chromium-browser", "google-chrome", "google-chrome-stable"):
        if shutil.which(prog):
            arg = [prog, f"--app={url}", "--allow-file-access-from-files", "--autoplay-policy=no-user-gesture-required"]
            if schermo_intero:
                arg.insert(1, "--start-fullscreen")
            subprocess.Popen(arg, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return True
    if shutil.which("firefox"):
        subprocess.Popen(["firefox", "--new-window", url], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return True
    if shutil.which("xdg-open"):
        subprocess.Popen(["xdg-open", url], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return True
    return False


# =========================================================================== senza finestra
def senza_finestra(args):
    import matplotlib
    matplotlib.use("Agg")
    d = me.carica_tutto(args.dati or me.DATI, print, rete=True)
    ris = me.calcola_con_cache(d, print)
    print(me.testo_risultati(d, ris, "it"))
    if args.poster:
        for p in me.salva_risultati(d, ris, me.cartella_risultati()):
            print("salvato:", p)
    if args.video:
        p = me.video(ris, me.cartella_risultati() / ("universo_che_accelera.mp4" if args.lingua == "it" else "accelerating_universe.mp4"),
                     lingua=args.lingua, fps=25, avvisa=print)
        print("video:", p)
    if args.sfondo:
        print("sfondo animato:", me.esporta_sfondo(d, ris, SFONDO, risorsa("universo.html"), print))
    if args.viaggio or args.gonfia or args.salvaschermo:
        pagina, n = me.prepara_pagina(d, ris, me.DATI / "pagina", risorsa("universo.html"))
        print(f"pagina: {pagina} ({n} supernove)")
        apri_nel_browser(pagina, schermo_intero=args.salvaschermo, modo="salvaschermo" if args.salvaschermo else "",
                         sezione="gonfia" if args.gonfia else "")
    return 0


# =========================================================================== autotest
def autotest(scala=None, cartella_dati=None):
    print(f"=== AUTOTEST {NOME} {VERSIONE} – {time.strftime('%d/%m/%Y %H:%M:%S')}")
    import numpy as np
    import matplotlib
    print(f"Python {sys.version.split()[0]}, numpy {np.__version__}, matplotlib {matplotlib.__version__}")
    esiti = []
    print("--- 1. Calcoli di cosmologia (senza dati)")
    ok, n = me.autotest_motore()
    esiti.append(("cosmologia di prova", ok == n, f"{ok}/{n}"))
    temp = Path(tempfile.mkdtemp(prefix="eo_autotest_"))
    me.RISULTATI = temp
    print("--- 2. Finestra e dati veri")
    p = Programma(autotest=True, scala=scala, cartella_dati=cartella_dati)
    import finestra_comune as fc
    r = p.f.radice
    r.deiconify()

    def attendi(condizione, secondi, nome):
        fine = time.time() + secondi
        while time.time() < fine:
            r.update()
            if condizione():
                return True
            time.sleep(0.03)
        print(f"  NO   tempo scaduto: {nome}")
        return False
    if not attendi(lambda: p.ris is not None or p.errori, 300, "dati e calcoli") or p.ris is None:
        esiti.append(("dati e calcoli", False, "; ".join(p.errori)))
    else:
        esiti.append(("dati caricati", p.d.n == 1701 and p.d.desi is not None, p.d.riassunto()))
        esiti.append(("Union3 e DES-Dovekie (1.4)", p.d.altri.get("Union3") is not None and p.d.altri["Union3"].n == 22 and
                      p.d.altri.get("DES-Dovekie") is not None and p.d.altri["DES-Dovekie"].n == 1820 and
                      len(p.ris.get("w0wa", {})) == 4, ", ".join(p.ris.get("w0wa", {}))))
        ok, n = me.autotest_motore(p.d, p.ris)
        esiti.append(("calcoli sui dati veri come la letteratura", ok == n, f"{ok}/{n}"))
        print(me.testo_risultati(p.d, p.ris, "it"))
        for t in p.schede.tabs()[:6]:
            p.schede.select(t)
            fc.aspetta(r, 0.8)
        nomi = [k for k, g in p.grafici.items() if g.disegnato_a is None]
        esiti.append(("tutti i grafici disegnati", not nomi, ", ".join(nomi)))
        # MCMC corto
        p.avvia_mcmc(3000)
        attendi(lambda: p.lavoro_mcmc is not None and not p.lavoro_mcmc.attivo, 240, "MCMC")
        mc = p.mc
        esiti.append(("MCMC (3000 passi)", mc is not None and abs(mc["om"][0] - p.ris["libero"]["om"]) < 0.08 and
                      mc["p_accelera"] > 0.99, f"Ω_m {mc['om'][0]:.2f}, Ω_Λ {mc['ol'][0]:.2f}, "
                      f"accettati {100 * mc['accettati']:.0f} %" if mc else "nessun risultato"))
        # suono
        p.ascolta()
        attendi(lambda: p.lavoro_suono is not None and not p.lavoro_suono.attivo, 120, "suono")
        esiti.append(("suono dell'espansione", bool(p.ultimo_wav) and p.ultimo_wav.exists() and
                      p.ultimo_wav.stat().st_size > 3_000_000, f"{p.ultimo_wav.stat().st_size // 1024} kB" if p.ultimo_wav else ""))
        # poster e risultati
        p.salva()
        attendi(lambda: p.lavoro_salva is not None and not p.lavoro_salva.attivo, 300, "poster")
        c = p.cartella
        poster = c / "accelerating_universe_poster.png" if c else None
        esiti.append(("poster, PDF, CSV, JSON", bool(c) and poster.exists() and poster.stat().st_size > 400_000 and
                      (c / "accelerating_universe.pdf").exists() and (c / "pantheon_plus_supernovae.csv").exists() and
                      (c / "results.json").exists(), f"poster {poster.stat().st_size // 1024} kB" if c and poster.exists() else ""))
        # pagina (senza aprire il browser)
        p.apri_pagina(apri=False)
        attendi(lambda: p.lavoro_pagina is not None and not p.lavoro_pagina.attivo, 120, "pagina")
        js = p.pagina.parent / "dati_universo.js" if p.pagina else None
        esiti.append(("pagina WebGL", bool(js) and js.exists() and js.stat().st_size > 200_000 and
                      "DATI_UNIVERSO" in js.read_text("utf-8")[:100] and '"futuri":' in js.read_text("utf-8") and
                      p.pagina.exists(),
                      f"{js.stat().st_size // 1024} kB" if js and js.exists() else ""))
        # video corto (4 s) e sfondo animato
        p.t_lingua.set("English")
        p.crea_video(secondi=4, fps=10)
        attendi(lambda: p.lavoro_video is not None and not p.lavoro_video.attivo, 300, "video")
        v = p.ultimo_video
        durata = 0.0
        try:
            import subprocess
            r_ = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(v)],
                                capture_output=True, text=True, env=fc.ambiente_esterno())
            durata = float(r_.stdout.strip() or 0)
        except Exception:  # noqa: BLE001
            durata = -1.0
        esiti.append(("video MP4 (prova di 4 s + «Due futuri», inglese)", bool(v) and v.exists() and
                      v.stat().st_size > 100_000 and v.name == "accelerating_universe.mp4" and
                      (durata < 0 or abs(durata - 4 * 4 / 3) < 0.6),
                      (f"{v.stat().st_size // 1024} kB, {durata:.1f} s" if v and v.exists() else "")))
        p.t_lingua.set(BASE["lingua_video"])
        p.crea_sfondo(cartella=temp / "sfondo")
        attendi(lambda: p.lavoro_sfondo is not None and not p.lavoro_sfondo.attivo, 120, "sfondo")
        sf = p.ultimo_sfondo
        testo_sf = sf.read_text("utf-8") if sf and sf.exists() else ""
        esiti.append(("sfondo animato (file unico)", "MODO_FORZATO" in testo_sf and "const DATI_UNIVERSO" in testo_sf and
                      'src="dati_universo.js"' not in testo_sf, f"{len(testo_sf) // 1024} kB"))
        print("--- 3. Controllo della finestra (libreria comune)")
        p.schede.select(p.schede.tabs()[0])
        fc.aspetta(r, 0.5)
        try:
            r.attributes("-topmost", True)
            r.lift()
            r.focus_force()
        except Exception:  # noqa: BLE001
            pass
        controlli, problemi = fc.controlla_finestra(p.f)
        try:
            r.attributes("-topmost", False)
        except Exception:  # noqa: BLE001
            pass
        esiti.append(("finestra", not problemi, f"{controlli} controlli, {len(problemi)} problemi"))
    esiti.append(("nessun errore nella finestra", not p.errori, "; ".join(p.errori)[:300]))
    print("--- RIASSUNTO")
    for nome, ok, nota in esiti:
        print(f"  {'OK  ' if ok else 'NO  '} {nome}" + (f"  – {nota}" if nota else ""))
    tutti_ok = all(e[1] for e in esiti)
    print(f"{sum(e[1] for e in esiti)}/{len(esiti)} – " + ("AUTOTEST SUPERATO" if tutti_ok else "AUTOTEST NON SUPERATO"))
    try:
        p.f.chiudi()
    except Exception:  # noqa: BLE001
        pass
    return 0 if tutti_ok else 1


def main():
    ap = argparse.ArgumentParser(description=f"{NOME} {VERSIONE} – © 2026 Edoardo Battistel")
    ap.add_argument("--autotest", action="store_true")
    ap.add_argument("--scala", type=int, choices=(100, 125, 150, 175, 200))
    ap.add_argument("--viaggio", action="store_true", help="prepara e apre il viaggio tra le supernove, senza finestra")
    ap.add_argument("--gonfia", action="store_true", help="apre «L'universo che si gonfia», senza finestra")
    ap.add_argument("--salvaschermo", action="store_true", help="a tutto schermo senza riquadri")
    ap.add_argument("--poster", action="store_true", help="poster + PDF + CSV + JSON, senza finestra")
    ap.add_argument("--video", action="store_true", help="video MP4 di 60 s con il suono, senza finestra")
    ap.add_argument("--lingua", choices=("it", "en"), default="it", help="lingua del video")
    ap.add_argument("--sfondo", action="store_true", help="pagina unica per lo sfondo animato, senza finestra")
    ap.add_argument("--dati", help="cartella dei dati (predefinita ~/Scrivania/Astronomia/Energia_oscura)")
    args = ap.parse_args()
    scala = args.scala / 100 if args.scala else None
    if args.autotest:
        try:
            return autotest(scala, args.dati)
        except Exception:  # noqa: BLE001
            traceback.print_exc()
            print("AUTOTEST NON SUPERATO (eccezione)")
            return 1
    if args.viaggio or args.gonfia or args.poster or args.salvaschermo or args.video or args.sfondo:
        return senza_finestra(args)
    Programma(scala=scala, cartella_dati=args.dati).avvia()
    return 0


if __name__ == "__main__":
    sys.exit(main())
