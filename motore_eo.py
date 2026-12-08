# -*- coding: utf-8 -*-
"""
L'universo che accelera 1.5 – motore dei calcoli (senza finestra)
© 2026 Edoardo Battistel · licenza BSD-3

Dati: Pantheon+ (Scolnic et al. 2022, Brout et al. 2022) con la matrice di covarianza STAT+SYS;
DESI DR2 BAO (file gaussiani distribuiti con Cobaya). Dalla 1.4 anche Union3, DES-Dovekie e il fondo cosmico
compresso (θ*, ω_b, ω_bc, come DESI DR2) per l'energia oscura che cambia (w0–wa). Solo numpy (+ matplotlib per i grafici).
Risultati scientifici e grafici in inglese; messaggi in italiano.
"""
import csv
import json
import math
import shutil
import time
import urllib.request
import wave
from pathlib import Path

import numpy as np

VERSIONE = "1.5"
FIRMA = "© 2026 Edoardo Battistel"
DATI = Path.home() / "Scrivania" / "Astronomia" / "Energia_oscura"
RISULTATI = DATI / "Risultati"
UA = "Astropy-EnergiaOscura/1.5 (programma personale)"
C_KMS = 299792.458
GYR = 977.792          # 1/(km/s/Mpc) in miliardi di anni
REPO = "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/"
FILE_DAT = "Pantheon+SH0ES.dat"
FILE_COV = "Pantheon+SH0ES_STAT+SYS.cov"
DESI_URL = "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/"
DESI_FILE = ("desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt")
SN_URL = "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/"
# altri campioni di supernove (1.4): nome → (sottocartella di confronti, file nel deposito sn_data di Cobaya)
ALTRI_SN = {
    "Union3": ("union3", ("Union3/lcparam_full.txt", "Union3/mag_covmat.txt")),
    "DES-Dovekie": ("des_dovekie", ("DES-Dovekie/DES-Dovekie_HD.csv", "DES-Dovekie/covtot_inv_000.npz")),
}
COLORI_SN = {"Pantheon+": "#f59e0b", "Union3": "#22c55e", "DES-Dovekie": "#a855f7"}
Z_MIN = 0.01           # come Brout+2022 per la cosmologia con le sole supernove

SONDAGGI = {1: "SDSS", 4: "SNLS", 5: "CSP", 10: "DES", 15: "Pan-STARRS1", 18: "CNIa0.02", 50: "LOWZ/JRK07",
            51: "LOSS1", 56: "SOUSA", 57: "LOSS2", 61: "CfA1", 62: "CfA2", 63: "CfA3S", 64: "CfA3K", 65: "CfA4p2",
            66: "CfA4p3", 100: "HST", 101: "SNAP", 106: "CANDELS", 150: "Foundation"}

# valori pubblicati per il confronto (autotest e testi)
PUBBLICATI = {
    "om_piatto": (0.334, 0.018, "Brout et al. 2022, flat ΛCDM, SNe only"),
    "w_piatto": (-0.90, 0.14, "Brout et al. 2022, flat wCDM, SNe only"),
    "h0": (73.5, 1.1, "Brout et al. 2022, with SH0ES Cepheid hosts"),
    "h0_planck": (67.4, 0.5, "Planck 2018 VI, flat ΛCDM"),
    "om_planck": (0.315, 0.007, "Planck 2018 VI, flat ΛCDM"),
    "om_union3": (0.356, 0.027, "Rubin et al. 2023 (Union3/UNITY1.5), flat ΛCDM"),
    "om_dovekie": (0.330, 0.015, "Popovic et al. 2025 (DES-Dovekie), flat ΛCDM"),
    # w0–wa piatto, DESI + CMB + supernove (DESI DR2 II, tabella V; DES-Dovekie: Popovic et al. 2025)
    "w0wa_Pantheon+": ((-0.838, 0.055), (-0.62, 0.21), "DESI DR2 + CMB + Pantheon+ (DESI 2025, Table V)"),
    "w0wa_Union3": ((-0.667, 0.088), (-1.09, 0.29), "DESI DR2 + CMB + Union3 (DESI 2025, Table V)"),
    "w0wa_DES-Dovekie": ((-0.803, 0.054), (-0.72, 0.21), "DESI DR2 + CMB (Planck+ACT+SPT) + DES-Dovekie (Popovic 2025)"),
    "w0wa_cmb": ((-0.42, 0.21), (-1.75, 0.58), "DESI DR2 + CMB (DESI 2025, Table V)"),
}
FONTI = [
    "Pantheon+: Scolnic et al. 2022, ApJ 938, 113; Brout et al. 2022, ApJ 938, 110 (github.com/PantheonPlusSH0ES/DataRelease)",
    "SH0ES Cepheid distances: Riess et al. 2022, ApJL 934, L7",
    "DESI DR2 BAO: DESI Collaboration 2025 (Gaussian likelihood files from github.com/CobayaSampler/bao_data)",
    "Planck 2018 results VI: Planck Collaboration 2020, A&A 641, A6",
    "Union3: Rubin et al. 2023, arXiv:2311.12098; DES-Dovekie: Popovic et al. 2025, MNRAS (arXiv:2511.07517) "
    "(files from github.com/CobayaSampler/sn_data)",
    "Compressed CMB (θ*, ω_b, ω_bc) from Planck PR4: DESI DR2 Results II, Appendix A; Lemos & Lewis 2023, PRD 107, 103505",
    "BAO sound horizon fit r_d(ω_b, ω_cb): DESI DR2 Results II (2025)",
    "Host images: DESI Legacy Imaging Surveys DR10 (Dey et al. 2019); DSS2 via SkyView",
]
# Ω_tot misurato da Edoardo con «Le note del Big Bang» 1.4 (picchi dello spettro di Planck)
OMEGA_TOT_NOTE = (0.988, 0.030)


def _avvisa_nulla(*_):
    pass


# ======================================================================= scaricamento
def _scarica(url, dest, avvisa, timeout=120):
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".parziale")
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    tmp.replace(dest)
    avvisa(f"scaricato {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")


def controlla_file(cartella, avvisa=print, rete=True):
    """Pantheon+ in cartella/pantheon_plus, DESI in cartella/confronti/desi_dr2; scarica ciò che manca."""
    cartella = Path(cartella)
    mancano = []
    for nome in (FILE_DAT, FILE_COV):
        p = cartella / "pantheon_plus" / nome
        if not p.exists() or p.stat().st_size < 1000:
            if rete:
                try:
                    avvisa(f"scarico {nome} da GitHub…")
                    _scarica(REPO + nome.replace("+", "%2B"), p, avvisa)
                    continue
                except Exception as e:  # noqa: BLE001
                    avvisa(f"{nome}: {type(e).__name__}: {e}")
            mancano.append(nome)
    for nome in DESI_FILE:
        p = cartella / "confronti" / "desi_dr2" / nome
        if not p.exists():
            if rete:
                try:
                    _scarica(DESI_URL + nome, p, avvisa, timeout=60)
                    continue
                except Exception as e:  # noqa: BLE001
                    avvisa(f"{nome}: {type(e).__name__}: {e}")
            mancano.append(nome)
    for nome_c, (sotto, files) in ALTRI_SN.items():
        for rel in files:
            p = cartella / "confronti" / sotto / Path(rel).name
            if not p.exists() or p.stat().st_size < 500:
                if rete:
                    try:
                        _scarica(SN_URL + rel, p, avvisa, timeout=90)
                        continue
                    except Exception as e:  # noqa: BLE001
                        avvisa(f"{nome_c}: {type(e).__name__}: {e}")
                mancano.append(Path(rel).name)
    return mancano


# ======================================================================= dati
class Dati:
    """Le 1701 righe di Pantheon+ (una per curva di luce) e la covarianza."""

    def __init__(self):
        self.n = 0
        self.col = {}
        self.C = None
        self.desi = None
        self.altri = {}          # 1.4: Union3, DES-Dovekie (oggetti Campione)
        self.cartella = None
        self.mancano = []

    def __getitem__(self, k):
        return self.col[k]

    def riassunto(self):
        nu = len(set(self.col["CID"])) if self.n else 0
        return (f"{self.n} curve di luce di {nu} supernove, z {self['zHD'].min():.4f}–{self['zHD'].max():.2f}, "
                f"{int(self['IS_CALIBRATOR'].sum())} con le Cefeidi" + (", DESI BAO" if self.desi else "") +
                "".join(f", {k} ({v.n})" for k, v in self.altri.items()))


def leggi_dat(p):
    with open(p, encoding="utf-8", errors="replace") as f:
        righe = [r.split() for r in f if r.strip() and not r.startswith("#")]
    nomi = righe[0]
    corpo = [r for r in righe[1:] if len(r) == len(nomi)]
    col = {}
    for j, n in enumerate(nomi):
        v = [r[j] for r in corpo]
        if n == "CID":
            col[n] = np.array(v)
        else:
            try:
                col[n] = np.array(v, float)
            except ValueError:
                col[n] = np.array(v)
    return col


def leggi_cov(p, cache=None):
    p = Path(p)
    if cache is not None:
        cache = Path(cache)
        if cache.exists() and cache.stat().st_mtime >= p.stat().st_mtime:
            return np.load(cache)
    with open(p) as f:
        n = int(f.readline())
        v = np.array(f.read().split(), float)
    if v.size != n * n:
        raise ValueError(f"covarianza: {v.size} valori invece di {n}x{n}")
    C = v.reshape(n, n)
    C = 0.5 * (C + C.T)       # nel file la simmetria è al livello dell'arrotondamento (3e-8)
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        np.save(cache, C)
    return C


def leggi_desi(cartella):
    cartella = Path(cartella)
    pm, pc = (cartella / n for n in DESI_FILE)
    if not (pm.exists() and pc.exists()):
        return None
    z, val, tipo = [], [], []
    for r in pm.read_text().splitlines():
        s = r.split()
        if len(s) == 3 and not r.startswith("#"):
            z.append(float(s[0]))
            val.append(float(s[1]))
            tipo.append(s[2])
    C = np.loadtxt(pc)
    if C.shape != (len(z), len(z)):
        return None
    return {"z": np.array(z), "val": np.array(val), "tipo": tipo, "C": C, "Ci": np.linalg.inv(C)}


class Campione:
    """Un campione di supernove già ridotto a moduli di distanza (o magnitudini) con l'inversa della covarianza.
    Lo zero (M, oppure H0 supposto dagli autori) si marginalizza analiticamente come per Pantheon+."""

    def __init__(self, nome, z, zh, m, Ci):
        self.nome, self.z, self.zh, self.m, self.Ci = nome, np.asarray(z, float), np.asarray(zh, float), \
            np.asarray(m, float), Ci
        self.somma = float(Ci.sum())
        self.n = len(self.z)

    def chi2_dm(self, dm):
        """dm: distanze trasverse in unità di c/H0, (n,) oppure (k, n) per k modelli insieme."""
        with np.errstate(invalid="ignore", divide="ignore"):
            r = self.m - 5 * np.log10((1 + self.zh) * dm)
        if r.ndim == 1:
            if not np.all(np.isfinite(r)):
                return np.inf
            a = self.Ci @ r
            return float(r @ a - a.sum() ** 2 / self.somma)
        a = r @ self.Ci
        c = np.einsum("ij,ij->i", r, a) - a.sum(1) ** 2 / self.somma
        return np.where(np.all(np.isfinite(r), axis=1), c, np.inf)

    def chi2(self, om, ol, w=-1.0):
        return self.chi2_dm(distanza_trasversa(self.z, om, ol, w))


def leggi_union3(cartella):
    """Union3 (Rubin+2023): 22 punti «spline» in z con la loro covarianza 22×22."""
    cartella = Path(cartella)
    pl, pc = cartella / "lcparam_full.txt", cartella / "mag_covmat.txt"
    if not (pl.exists() and pc.exists()):
        return None
    r = [x.split() for x in pl.read_text().splitlines() if x.strip() and not x.startswith("#")]
    z = [float(x[1]) for x in r]
    zh = [float(x[2]) for x in r]
    mb = [float(x[4]) for x in r]
    dmb = np.array([float(x[5]) for x in r])
    v = np.array(pc.read_text().split(), float)
    n = int(v[0])
    if n != len(z) or v.size != n * n + 1:
        raise ValueError(f"Union3: {len(z)} punti, covarianza {v.size - 1} valori")
    C = v[1:].reshape(n, n) + np.diag(dmb ** 2)
    return Campione("Union3", z, zh, mb, np.linalg.inv(C))


def leggi_dovekie(cartella):
    """DES-Dovekie (Popovic+2025): 1820 supernove, inversa della covarianza totale (triangolo superiore)."""
    cartella = Path(cartella)
    ph, pc = cartella / "DES-Dovekie_HD.csv", cartella / "covtot_inv_000.npz"
    if not (ph.exists() and pc.exists()):
        return None
    with open(ph, encoding="utf-8") as f:
        righe = list(csv.DictReader(f))
    z = [float(x["zHD"]) for x in righe]
    zh = [float(x["zHEL"]) for x in righe]
    mu = [float(x["MU"]) for x in righe]
    with np.load(pc) as f:
        n = int(np.asarray(f["nsn"]).ravel()[0])
        tri = np.asarray(f["cov"], float)
    if n != len(z) or tri.size != n * (n + 1) // 2:
        raise ValueError(f"DES-Dovekie: {len(z)} righe, covarianza per {n}")
    Ci = np.zeros((n, n))
    Ci[np.triu_indices(n)] = tri
    Ci = Ci + np.triu(Ci, 1).T
    return Campione("DES-Dovekie", z, zh, mu, Ci)


def carica_tutto(cartella=None, avvisa=print, rete=True):
    cartella = Path(cartella or DATI)
    d = Dati()
    d.cartella = cartella
    d.mancano = controlla_file(cartella, avvisa, rete)
    if FILE_DAT in d.mancano or FILE_COV in d.mancano:
        raise FileNotFoundError("Mancano i file di Pantheon+ in " + str(cartella / "pantheon_plus") +
                                " (lancia la prova di rete o «Aggiorna i dati» con la rete).")
    avvisa("leggo Pantheon+…")
    d.col = leggi_dat(cartella / "pantheon_plus" / FILE_DAT)
    d.n = len(d.col["CID"])
    avvisa("leggo la matrice di covarianza (1701 × 1701)…")
    d.C = leggi_cov(cartella / "pantheon_plus" / FILE_COV, cache=cartella / "cache" / "covarianza.npy")
    if d.C.shape[0] != d.n:
        raise ValueError(f"la covarianza è {d.C.shape[0]}x{d.C.shape[0]} ma le righe sono {d.n}")
    d.desi = leggi_desi(cartella / "confronti" / "desi_dr2")
    for nome_c, lettore in (("Union3", leggi_union3), ("DES-Dovekie", leggi_dovekie)):
        try:
            c = lettore(cartella / "confronti" / ALTRI_SN[nome_c][0])
            if c is not None:
                d.altri[nome_c] = c
        except Exception as e:  # noqa: BLE001
            avvisa(f"{nome_c} non letto: {type(e).__name__}: {e}")
    avvisa("dati pronti: " + d.riassunto())
    return d


# ======================================================================= cosmologia
_ZG = np.linspace(0.0, 2.6, 5201)


def E(z, om, ol, w=-1.0):
    ok = 1.0 - om - ol
    z = np.asarray(z, float)
    de = ol * (1 + z) ** (3 * (1 + w)) if w != -1.0 else ol
    with np.errstate(invalid="ignore"):
        return np.sqrt(om * (1 + z) ** 3 + ok * (1 + z) ** 2 + de)


def distanza_trasversa(z, om, ol, w=-1.0):
    """D_M in unità di c/H0 (vettoriale). NaN se l'universo non arriva a quel z (rimbalzo)."""
    e = E(_ZG, om, ol, w)
    if not np.all(np.isfinite(e)) or np.any(e <= 0):
        return np.full(np.shape(z), np.nan)
    integ = np.concatenate([[0.0], np.cumsum(0.5 * (1 / e[1:] + 1 / e[:-1]) * np.diff(_ZG))])
    dc = np.interp(z, _ZG, integ)
    ok = 1.0 - om - ol
    if abs(ok) < 1e-8:
        return dc
    s = math.sqrt(abs(ok))
    dm = np.sinh(s * dc) / s if ok > 0 else np.sin(s * dc) / s
    return np.where(dm > 0, dm, np.nan)


def tempo_ritardo(z, om, ol, h0, w=-1.0):
    """Tempo di viaggio della luce (miliardi di anni) da redshift z."""
    zg = np.linspace(0, max(float(np.max(z)), 1e-6) * 1.0001, 4001)
    f = 1 / ((1 + zg) * E(zg, om, ol, w))
    integ = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(zg))])
    return np.interp(z, zg, integ) * GYR / h0


def eta_universo(om, ol, h0, w=-1.0):
    a = np.linspace(1e-7, 1, 200001)
    with np.errstate(invalid="ignore", divide="ignore"):
        ad = np.sqrt(om / a + (1 - om - ol) + ol * a ** (-1 - 3 * w))
    if not np.all(np.isfinite(ad)) or np.any(ad <= 0):
        return float("nan")
    return float(np.trapezoid(1 / ad, a) * GYR / h0)


def redshift_transizione(om, ol):
    """z in cui l'espansione smette di rallentare (ä = 0), per w = -1."""
    if ol <= 0:
        return float("nan")
    return (2 * ol / om) ** (1 / 3) - 1


# ======================================================================= verosimiglianza delle supernove
class Supernove:
    """χ² con M marginalizzato analiticamente (Goliath et al. 2001) sulle righe con z_HD > Z_MIN."""

    def __init__(self, d, zmin=Z_MIN):
        self.sel = d["zHD"] > zmin
        self.z = d["zHD"][self.sel]
        self.zh = d["zHEL"][self.sel]
        self.m = d["m_b_corr"][self.sel]
        self.Ci = np.linalg.inv(d.C[np.ix_(self.sel, self.sel)])
        self.somma = float(self.Ci.sum())
        self.n = int(self.sel.sum())

    def chi2(self, om, ol, w=-1.0):
        dm = distanza_trasversa(self.z, om, ol, w)
        if not np.all(np.isfinite(dm)):
            return np.inf
        r = self.m - 5 * np.log10((1 + self.zh) * dm)
        a = self.Ci @ r
        return float(r @ a - a.sum() ** 2 / self.somma)

    def offset(self, om, ol, w=-1.0):
        """M + 5 log10(c/H0) + 25 migliore (per i grafici)."""
        r = self.m - 5 * np.log10((1 + self.zh) * distanza_trasversa(self.z, om, ol, w))
        return float((self.Ci @ r).sum() / self.somma)


class DistanzaCefeidi:
    """Supernove + Cefeidi (come SH0ES/Brout): calibratori con CEPH_DIST, flusso di Hubble z > Z_MIN.
    Per Ω_m fisso il modello è lineare in M e 5 log10 H0: minimi quadrati generalizzati esatti."""

    def __init__(self, d, zmin=Z_MIN):
        cal = d["IS_CALIBRATOR"] == 1
        self.sel = cal | (d["zHD"] > zmin)
        self.cal = cal[self.sel]
        self.z = d["zHD"][self.sel]
        self.zh = d["zHEL"][self.sel]
        self.m = d["m_b_corr"][self.sel]
        self.ceph = d["CEPH_DIST"][self.sel]
        self.Ci = np.linalg.inv(d.C[np.ix_(self.sel, self.sel)])
        self.n_cal = int(self.cal.sum())
        self.n = int(self.sel.sum())

    def adatta(self, om, ol=None, w=-1.0):
        ol = 1 - om if ol is None else ol
        dm = distanza_trasversa(self.z, om, ol, w)
        mu0 = np.where(self.cal, self.ceph, 5 * np.log10((1 + self.zh) * dm * C_KMS) + 25)
        y = self.m - mu0
        # y = M - h * [flusso di Hubble], h = 5 log10 H0
        X = np.column_stack([np.ones_like(y), -(~self.cal).astype(float)])
        F = X.T @ self.Ci @ X
        cov = np.linalg.inv(F)
        beta = cov @ (X.T @ self.Ci @ y)
        r = y - X @ beta
        h0 = 10 ** (beta[1] / 5)
        return {"M": float(beta[0]), "h0": float(h0), "h0_err": float(h0 * math.log(10) / 5 * math.sqrt(cov[1, 1])),
                "M_err": float(math.sqrt(cov[0, 0])), "chi2": float(r @ self.Ci @ r)}


# ======================================================================= BAO di DESI
def chi2_desi(desi, om, ol, w=-1.0):
    """Le misure sono D/r_d = (c/(H0 r_d)) × g(z): la scala s = c/(H0 r_d) si toglie analiticamente."""
    z = desi["z"]
    dm = distanza_trasversa(z, om, ol, w)
    if not np.all(np.isfinite(dm)):
        return np.inf
    dh = 1 / E(z, om, ol, w)
    g = np.empty_like(z)
    for i, t in enumerate(desi["tipo"]):
        if t == "DM_over_rs":
            g[i] = dm[i]
        elif t == "DH_over_rs":
            g[i] = dh[i]
        elif t == "DV_over_rs":
            g[i] = (z[i] * dm[i] ** 2 * dh[i]) ** (1 / 3)
        else:
            return np.inf
    Ci, v = desi["Ci"], desi["val"]
    s = (g @ Ci @ v) / (g @ Ci @ g)
    r = v - s * g
    return float(r @ Ci @ r)


# ======================================================================= energia oscura che cambia (1.4, 1.5)
# w(a) = w0 + wa (1 − a)  (Chevallier-Polarski-Linder). Fondo cosmico (dalla 1.5): la compressione usata da DESI DR2
# (Appendice A, da Lemos & Lewis 2023 con Planck PR4 CamSpec, senza ISW e lente gravitazionale): θ* = r_s(z*)/D_M(z*),
# ω_b e ω_bc con la loro covarianza. Qui ω_b è fissato al valore medio e si usano θ* e ω_bc (covarianza marginale).
# (1.4 usava R e l_A di Planck 2018, Chen, Huang & Wang 2019: w0–wa praticamente uguali.)
OMEGA_G = 2.4728e-5                       # ω_γ dei fotoni (T = 2,7255 K)
OMEGA_R = OMEGA_G * (1 + 0.22711 * 3.044)  # + neutrini (senza massa)
OMEGA_NU = 0.00064                        # neutrini massicci (Σm = 0,06 eV): in ω_m ma non in ω_bc
OMEGA_B = 0.02223
CMB_MEDIA = (0.0104110, 0.02223, 0.14208)                 # θ*, ω_b, ω_bc (DESI DR2, App. A)
_CMB_COV3 = 1e-9 * np.array([[0.006621, 0.12444, -1.1929],
                             [0.12444, 21.344, -94.001],
                             [-1.1929, -94.001, 1488.4]])
CMB_CI = np.linalg.inv(_CMB_COV3[np.ix_([0, 2], [0, 2])])
_Z_TAGLIO = 100.0                         # oltre z = 100 l'energia oscura non conta: integrale esatto materia + radiazione


def z_stella(wm, wb=OMEGA_B):
    """Redshift dell'ultima diffusione (formula di Hu & Sugiyama 1996)."""
    g1 = 0.0783 * wb ** -0.238 / (1 + 39.5 * wb ** 0.763)
    g2 = 0.560 / (1 + 21.1 * wb ** 1.81)
    return 1048 * (1 + 0.00124 * wb ** -0.738) * (1 + g1 * wm ** g2)


def _orizzonte_sonoro(wm, wb=OMEGA_B):
    """r_s(z*) in Mpc: ∫ c_s dt/a fino all'ultima diffusione (prima di z* l'energia oscura è trascurabile)."""
    a_s = 1 / (1 + z_stella(wm, wb))
    a = np.linspace(0, 1, 4001) * a_s
    Rb = 3 * wb / (4 * OMEGA_G) * a
    g = 1 / (np.sqrt(wm * a + OMEGA_R) * np.sqrt(3 * (1 + Rb)))
    return C_KMS / 100 * float(np.trapezoid(g, a))


_WM = np.linspace(0.06, 0.25, 381)


def _tabelle(wb):
    return np.array([_orizzonte_sonoro(w, wb) for w in _WM]), z_stella(_WM, wb)


_RS, _ZSTELLA = _tabelle(OMEGA_B)
_XC = np.linspace(0, math.log(1 + _Z_TAGLIO), 401)
_ZC = np.expm1(_XC)
_TARA_TH = 1.0


def densita_cpl(z, w0, wa):
    """ρ_DE(z)/ρ_DE(0) per w(a) = w0 + wa (1 − a)."""
    a = 1 / (1 + np.asarray(z, float))
    return a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))


def _dm_stella(om, h, w0, wa, zs):
    """D_M(z*) in unità di c/H0 (vettoriale) con materia, radiazione ed energia oscura CPL."""
    orr = OMEGA_R / h ** 2
    o, r = om[..., None], orr[..., None]
    with np.errstate(invalid="ignore", over="ignore"):
        e2 = o * (1 + _ZC) ** 3 + r * (1 + _ZC) ** 4 + (1 - o - r) * densita_cpl(_ZC, w0, wa)
        f = (1 + _ZC) / np.sqrt(e2)
    i1 = np.sum(0.5 * (f[..., 1:] + f[..., :-1]) * np.diff(_XC), axis=-1)
    i2 = 2 / om * (np.sqrt(om / (1 + _Z_TAGLIO) + orr) - np.sqrt(om / (1 + zs) + orr))
    return i1 + i2


def cmb_theta(om, h, w0=-1.0, wa=0.0, tabelle=None):
    """θ* = r_s(z*)/D_M(z*) (vettoriale in Ω_m e h), tarato sul miglior modello di Planck 2018."""
    om = np.asarray(om, float)
    h = np.asarray(h, float)
    rs_t, zs_t = tabelle or (_RS, _ZSTELLA)
    wm = om * h ** 2
    rs = np.interp(wm, _WM, rs_t)
    zs = np.interp(wm, _WM, zs_t)
    return rs / (C_KMS / (100 * h) * _dm_stella(om, h, w0, wa, zs)) * _TARA_TH


def chi2_cmb(om, h, w0=-1.0, wa=0.0):
    om = np.asarray(om, float)
    h = np.asarray(h, float)
    a = cmb_theta(om, h, w0, wa) - CMB_MEDIA[0]
    b = om * h * h - OMEGA_NU - CMB_MEDIA[2]
    c = CMB_CI[0, 0] * a * a + 2 * CMB_CI[0, 1] * a * b + CMB_CI[1, 1] * b * b
    return np.where(np.isfinite(c), c, np.inf)


# con le formule di Hu-Sugiyama θ* esce più piccolo dello 0,2 %: si tara una volta sul miglior modello di Planck 2018
# (ω_b 0,02237, ω_c 0,1200, H0 67,36, Σm_ν 0,06 eV → 100 θ* = 1,04110, Planck 2018 VI, tabella 2).
_H18 = 0.6736
_OM18 = (0.02237 + 0.1200 + OMEGA_NU) / _H18 ** 2
_TARA_TH = float(0.0104110 / cmb_theta(_OM18, _H18, tabelle=_tabelle(0.02237)))

_ZB = np.linspace(0.0, 2.6, 2601)


def distanze_cpl(z, oms, w0, wa):
    """D_M e D_H (unità c/H0) per più Ω_m insieme (forma (k, n)); universo piatto, energia oscura CPL."""
    oms = np.atleast_1d(np.asarray(oms, float))[:, None]
    with np.errstate(invalid="ignore", over="ignore"):
        e = np.sqrt(oms * (1 + _ZB) ** 3 + (1 - oms) * densita_cpl(_ZB, w0, wa))
    integ = np.concatenate([np.zeros((len(oms), 1)),
                            np.cumsum(0.5 * (1 / e[:, 1:] + 1 / e[:, :-1]) * np.diff(_ZB), axis=1)], axis=1)
    z = np.asarray(z, float)
    idx = z / _ZB[1]
    i0 = np.minimum(idx.astype(int), len(_ZB) - 2)
    fr = idx - i0
    dm = integ[:, i0] * (1 - fr) + integ[:, i0 + 1] * fr
    with np.errstate(invalid="ignore", over="ignore"):
        dh = 1 / np.sqrt(oms * (1 + z) ** 3 + (1 - oms) * densita_cpl(z, w0, wa))
    return dm, dh


def r_drag(om, h):
    """Orizzonte sonoro al «drag» (Mpc), formula di fit di DESI DR2 (N_eff = 3,044)."""
    return 147.05 * ((om * h * h - OMEGA_NU) / 0.1432) ** -0.23 * (OMEGA_B / 0.02236) ** -0.13


def chi2_desi_h(desi, oms, H, w0, wa):
    """BAO di DESI con r_d e H0 espliciti (serve quando c'è anche il fondo cosmico). oms (k,), H (k, j)."""
    z = desi["z"]
    dm, dh = distanze_cpl(z, oms, w0, wa)
    g = np.empty_like(dm)
    for i, t in enumerate(desi["tipo"]):
        g[:, i] = dm[:, i] if t == "DM_over_rs" else dh[:, i] if t == "DH_over_rs" else \
            np.cbrt(z[i] * dm[:, i] ** 2 * dh[:, i])
    s = C_KMS / (100 * H * r_drag(oms[:, None], H))
    r = desi["val"] - s[..., None] * g[:, None, :]
    return np.einsum("kjn,nm,kjm->kj", r, desi["Ci"], r)


def profilo_w0wa(w0, wa, desi, cam=None, centro=(0.31, 0.68), passi=(0.012, 0.012), n=9, livelli=4):
    """Miglior χ² (fondo cosmico + DESI [+ supernove]) per w0, wa fissi, cercando Ω_m e h con griglie che si stringono."""
    om0, h0 = centro
    dom, dh = passi
    best = (np.inf, om0, h0)
    k = np.arange(-(n // 2), n // 2 + 1)
    for _ in range(livelli + 6):
        oms = om0 + dom * k
        oms = oms[(oms > 0.05) & (oms < 0.75)]
        hs = h0 + dh * k
        hs = hs[(hs > 0.35) & (hs < 1.05)]
        if not len(oms) or not len(hs):
            break
        O, H = np.meshgrid(oms, hs, indexing="ij")
        tot = chi2_cmb(O, H, w0, wa)
        if desi is not None:
            tot = tot + chi2_desi_h(desi, oms, H, w0, wa)
        if cam is not None:
            tot = tot + np.asarray(cam.chi2_dm(distanze_cpl(cam.z, oms, w0, wa)[0]))[:, None]
        tot = np.where(np.isfinite(tot), tot, np.inf)
        i, j = np.unravel_index(int(np.argmin(tot)), tot.shape)
        if not np.isfinite(tot[i, j]):
            break
        best = (float(tot[i, j]), float(oms[i]), float(hs[j]))
        bordo = i in (0, len(oms) - 1) or j in (0, len(hs) - 1)
        om0, h0 = best[1], best[2]
        if not bordo:
            dom, dh = dom / 3, dh / 3
            livelli -= 1
            if livelli <= 0:
                break
    return best


def sigma_da_dchi2(dchi2, gdl=2):
    """Δχ² con gdl parametri in più → «sigma» equivalenti (come fa DESI)."""
    if not dchi2 > 0:
        return 0.0
    if gdl == 2:
        p = math.exp(-dchi2 / 2)
    else:
        p = math.erfc(math.sqrt(dchi2 / 2))
    a, b = 0.0, 40.0
    for _ in range(100):
        m = (a + b) / 2
        if math.erfc(m / math.sqrt(2)) > p:
            a = m
        else:
            b = m
    return (a + b) / 2


def griglia_w0wa(desi, cam=None, avvisa=_avvisa_nulla, nome=""):
    gw0 = np.linspace(-1.45, 0.05, 31)
    gwa = np.linspace(-3.8, 1.0, 33)
    G = np.full((len(gwa), len(gw0)), np.inf)
    OM = np.full_like(G, np.nan)
    HH = np.full_like(G, np.nan)
    centro = (0.31, 0.68)
    for a_, wa in enumerate(gwa):
        for b_, w0 in enumerate(gw0):
            if w0 + wa >= -0.05:      # energia oscura che a z alti pesa come la materia: niente fondo cosmico
                continue
            c, om, h = profilo_w0wa(w0, wa, desi, cam, centro=centro)
            G[a_, b_], OM[a_, b_], HH[a_, b_] = c, om, h
            if np.isfinite(c):
                centro = (om, h)
        if a_ % 8 == 0:
            avvisa(f"w0–wa {nome}: riga {a_ + 1}/{len(gwa)}")
    G2 = np.where(np.isfinite(G), G, np.nan)
    mx, sx, my, sy = _medie_griglia(gw0, gwa, G2)
    a_, b_ = np.unravel_index(int(np.nanargmin(G2)), G.shape)
    lcdm = profilo_w0wa(-1.0, 0.0, desi, cam)
    dchi = float(lcdm[0] - np.nanmin(G2))
    return {"w0": mx, "w0_err": sx, "wa": my, "wa_err": sy, "chi2": float(np.nanmin(G2)),
            "w0_min": float(gw0[b_]), "wa_min": float(gwa[a_]), "om": float(OM[a_, b_]), "h": float(HH[a_, b_]),
            "chi2_lcdm": float(lcdm[0]), "om_lcdm": lcdm[1], "h_lcdm": lcdm[2], "dchi2": dchi,
            "sigma": sigma_da_dchi2(dchi),
            "griglia": {"w0": gw0.tolist(), "wa": gwa.tolist(), "chi2": np.where(np.isfinite(G), G, 1e9).tolist()}}


# ======================================================================= adattamenti
def _parabola(x, y, i):
    j = slice(max(i - 5, 0), min(i + 6, len(x)))
    p = np.polyfit(x[j], y[j], 2)
    if p[0] <= 0:
        return float(x[i]), float("nan"), float(y[i])
    xm = -p[1] / (2 * p[0])
    return float(xm), float(1 / math.sqrt(p[0])), float(np.polyval(p, xm))


def _livelli(chi2):
    """Δχ² a 68 % e 95 % per due parametri."""
    m = np.nanmin(chi2)
    return m + 2.30, m + 6.18


def _medie_griglia(x, y, chi2):
    """Media e deviazione standard dalla verosimiglianza sulla griglia (priori piatti)."""
    L = np.exp(-0.5 * (chi2 - np.nanmin(chi2)))
    L = np.where(np.isfinite(L), L, 0)
    L /= L.sum()
    px, py = L.sum(axis=0), L.sum(axis=1)
    mx, my = float((px * x).sum()), float((py * y).sum())
    return mx, float(math.sqrt((px * (x - mx) ** 2).sum())), my, float(math.sqrt((py * (y - my) ** 2).sum()))


def calcola_tutto(d, avvisa=print, griglia=61):
    t0 = time.time()
    ris = {"versione": VERSIONE}
    sn = Supernove(d)
    ris["n_sn"] = sn.n
    # 1. ΛCDM piatto
    avvisa("1/8 universo piatto con energia oscura (ΛCDM)…")
    oms = np.linspace(0.05, 0.75, 141)
    c2 = np.array([sn.chi2(o, 1 - o) for o in oms])
    om, om_err, c2min = _parabola(oms, c2, int(np.argmin(c2)))
    ris["piatto"] = {"om": om, "om_err": om_err, "ol": 1 - om, "chi2": c2min, "gdl": sn.n - 2,
                     "scansione": [oms.tolist(), c2.tolist()]}
    # universi «sbagliati»
    ris["solo_materia"] = {"chi2": sn.chi2(1.0, 0.0)}
    ris["solo_materia"]["delta"] = ris["solo_materia"]["chi2"] - c2min
    oms2 = np.linspace(0.0, 1.0, 101)
    c2b = np.array([sn.chi2(o, 0.0) for o in oms2])
    i = int(np.argmin(c2b))
    ris["senza_lambda"] = {"om": float(oms2[i]), "chi2": float(c2b[i]), "delta": float(c2b[i] - c2min)}
    ris["vuoto"] = {"chi2": sn.chi2(0.0, 0.0), "delta": sn.chi2(0.0, 0.0) - c2min}
    # 2. H0 con le Cefeidi
    avvisa("2/8 costante di Hubble con le Cefeidi…")
    cef = DistanzaCefeidi(d)
    sc = [(o, cef.adatta(o)) for o in np.linspace(0.2, 0.5, 31)]
    c2h = np.array([s[1]["chi2"] for s in sc])
    i = int(np.argmin(c2h))
    om_h, om_h_err, _ = _parabola(np.array([s[0] for s in sc]), c2h, i)
    a = cef.adatta(om_h)
    # errore di H0 che comprende l'incertezza di Ω_m (per Ω_m ± σ l'H0 cambia poco)
    dh = abs(cef.adatta(om_h + om_h_err)["h0"] - cef.adatta(om_h - om_h_err)["h0"]) / 2 if om_h_err == om_h_err else 0
    ris["h0"] = {"h0": a["h0"], "h0_err": math.hypot(a["h0_err"], dh), "M": a["M"], "M_err": a["M_err"],
                 "om": om_h, "om_err": om_h_err, "chi2": a["chi2"], "n": cef.n, "n_cal": cef.n_cal}
    h0 = a["h0"]
    # 3. Ω_m–Ω_Λ liberi
    avvisa("3/8 Ω_m e Ω_Λ liberi (griglia)…")
    gom = np.linspace(0.0, 1.0, griglia)
    gol = np.linspace(0.0, 1.5, int(griglia * 1.5) - (1 if griglia % 2 == 0 else 0))
    m = np.array([[sn.chi2(o, l) for o in gom] for l in gol])
    mx, sx, my, sy = _medie_griglia(gom, gol, np.where(np.isfinite(m), m, np.nan))
    a_, b_ = np.unravel_index(np.nanargmin(np.where(np.isfinite(m), m, np.nan)), m.shape)
    ris["libero"] = {"om": mx, "om_err": sx, "ol": my, "ol_err": sy, "om_min": float(gom[b_]), "ol_min": float(gol[a_]),
                     "chi2": float(np.nanmin(m)),
                     "prob_accelera": float(_prob(gom, gol, m, lambda O, L: L > O / 2)),
                     "prob_lambda_positivo": float(_prob(gom, gol, m, lambda O, L: L > 0.02))}
    ris["griglia_sn"] = {"om": gom.tolist(), "ol": gol.tolist(), "chi2": np.where(np.isfinite(m), m, 1e9).tolist()}
    # 4. BAO di DESI sulla stessa griglia
    if d.desi is not None:
        avvisa("4/8 BAO di DESI…")
        mb = np.array([[chi2_desi(d.desi, o, l) for o in gom] for l in gol])
        ris["griglia_desi"] = {"chi2": np.where(np.isfinite(mb), mb, 1e9).tolist()}
        c2d = np.array([chi2_desi(d.desi, o, 1 - o) for o in oms])
        omd, omd_err, _ = _parabola(oms, c2d, int(np.argmin(c2d)))
        ris["desi_piatto"] = {"om": omd, "om_err": omd_err}
        tot = m + mb
        mx2, sx2, my2, sy2 = _medie_griglia(gom, gol, np.where(np.isfinite(tot), tot, np.nan))
        ris["sn_desi"] = {"om": mx2, "om_err": sx2, "ol": my2, "ol_err": sy2, "ok": 1 - mx2 - my2}
    # 5. wCDM piatto
    avvisa("5/8 energia oscura con w libero…")
    gw = np.linspace(-2.0, -0.3, 69)
    gom2 = np.linspace(0.02, 0.6, 59)
    mw = np.array([[sn.chi2(o, 1 - o, w) for o in gom2] for w in gw])
    mxw, sxw, myw, syw = _medie_griglia(gom2, gw, np.where(np.isfinite(mw), mw, np.nan))
    a_, b_ = np.unravel_index(np.nanargmin(np.where(np.isfinite(mw), mw, np.nan)), mw.shape)
    ris["w"] = {"om": mxw, "om_err": sxw, "w": myw, "w_err": syw, "w_min": float(gw[a_]), "om_min": float(gom2[b_])}
    ris["griglia_w"] = {"om": gom2.tolist(), "w": gw.tolist(), "chi2": np.where(np.isfinite(mw), mw, 1e9).tolist()}
    # 6. (1.4) gli altri campioni di supernove: universo piatto e Ω_m–Ω_Λ liberi sulla stessa griglia
    ris["altri"] = {}
    for nome, cam in d.altri.items():
        avvisa(f"6/8 confronto con {nome} ({cam.n} punti)…")
        c2o = np.array([cam.chi2(o, 1 - o) for o in oms])
        o_, oe_, cm_ = _parabola(oms, c2o, int(np.argmin(c2o)))
        mm = np.array([[cam.chi2(o, l) for o in gom] for l in gol])
        mm = np.where(np.isfinite(mm), mm, np.nan)
        mxo, sxo, myo, syo = _medie_griglia(gom, gol, mm)
        c2w = np.array([[cam.chi2(o, 1 - o, w) for o in gom2[::2]] for w in gw[::2]])
        c2w = np.where(np.isfinite(c2w), c2w, np.nan)
        _, _, mw_, sw_ = _medie_griglia(gom2[::2], gw[::2], c2w)
        ris["altri"][nome] = {"n": cam.n, "om": o_, "om_err": oe_, "chi2": cm_, "om_l": mxo, "om_l_err": sxo,
                              "ol_l": myo, "ol_l_err": syo, "w": mw_, "w_err": sw_,
                              "prob_accelera": float(_prob(gom, gol, mm, lambda O, L: L > O / 2)),
                              "griglia": np.where(np.isfinite(mm), mm, 1e9).tolist()}
    # 7. (1.4) energia oscura che cambia: w0–wa con fondo cosmico + DESI, da soli e con ogni campione
    ris["w0wa"] = {}
    if d.desi is not None:
        campioni = [("cmb", None), ("Pantheon+", Campione("Pantheon+", sn.z, sn.zh, sn.m, sn.Ci))] + \
                   [(k, v) for k, v in d.altri.items()]
        for nome, cam in campioni:
            avvisa("7/8 energia oscura che cambia: fondo cosmico + DESI" + ("" if cam is None else f" + {nome}") + "…")
            ris["w0wa"][nome] = griglia_w0wa(d.desi, cam, avvisa, nome)
    # 8. grandezze derivate e storia dell'espansione
    avvisa("8/8 età dell'universo e storia dell'espansione…")
    om, ol = ris["piatto"]["om"], ris["piatto"]["ol"]
    ris["derivate"] = {
        "q0": om / 2 - ol,
        "z_transizione": redshift_transizione(om, ol),
        "eta": eta_universo(om, ol, h0),
        "eta_h0_planck": eta_universo(om, ol, PUBBLICATI["h0_planck"][0]),
        "eta_planck": eta_universo(PUBBLICATI["om_planck"][0], 1 - PUBBLICATI["om_planck"][0], PUBBLICATI["h0_planck"][0]),
        "t_transizione_fa": float(tempo_ritardo(redshift_transizione(om, ol), om, ol, h0)),
    }
    ris["cambia"] = _modello_cambia(ris)
    ris["storia"] = storie(om, h0, cambia=ris["cambia"])
    ris["sn_offset"] = sn.offset(om, ol)
    ris["secondi"] = time.time() - t0
    avvisa(f"calcoli finiti in {ris['secondi']:.0f} s")
    return ris


def _impronta(d):
    """Versione del programma + misura e data dei file usati: se cambia qualcosa si ricalcola."""
    parti = [VERSIONE]
    for p in [d.cartella / "pantheon_plus" / FILE_DAT, d.cartella / "pantheon_plus" / FILE_COV] + \
             [d.cartella / "confronti" / "desi_dr2" / n for n in DESI_FILE] + \
             [d.cartella / "confronti" / sotto / Path(f).name for sotto, fs in ALTRI_SN.values() for f in fs]:
        parti.append(f"{p.name}:{p.stat().st_size}:{int(p.stat().st_mtime)}" if p.exists() else f"{p.name}:-")
    return "|".join(parti)


def calcola_con_cache(d, avvisa=print):
    """Come calcola_tutto, ma tiene i risultati in cartella/cache/risultati.pkl (sul PC il calcolo dura ~60 s)."""
    import pickle
    p = Path(d.cartella) / "cache" / "risultati.pkl"
    chiave = _impronta(d)
    try:
        with open(p, "rb") as f:
            salvato = pickle.load(f)
        if salvato.get("impronta") == chiave:
            avvisa("risultati presi dalla cache (calcolati il " + salvato.get("quando", "?") + ")")
            return salvato["ris"]
    except Exception:  # noqa: BLE001
        pass
    ris = calcola_tutto(d, avvisa)
    try:
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".tmp")
        with open(tmp, "wb") as f:
            pickle.dump({"impronta": chiave, "quando": time.strftime("%d/%m/%Y %H:%M"), "ris": ris}, f)
        tmp.replace(p)
    except Exception as e:  # noqa: BLE001
        avvisa(f"cache non salvata: {e}")
    return ris


def _prob(gx, gy, chi2, condizione):
    L = np.exp(-0.5 * (chi2 - np.nanmin(np.where(np.isfinite(chi2), chi2, np.nan))))
    L = np.where(np.isfinite(L), L, 0)
    O, Lm = np.meshgrid(gx, gy)
    return (L * condizione(O, Lm)).sum() / L.sum()


# ======================================================================= MCMC (Metropolis adattivo, numpy)
def mcmc(d, passi=20000, avvisa=print, fermo=None, seme=11):
    """Ω_m, Ω_Λ (M marginalizzato) con le sole supernove; priori piatti 0 < Ω_m < 1.5, -0.5 < Ω_Λ < 2."""
    sn = Supernove(d)
    rng = np.random.default_rng(seme)
    x = np.array([0.33, 0.67])
    c = sn.chi2(*x)
    passo = np.array([[0.06 ** 2, 0.04 * 0.06 * 0.9], [0.04 * 0.06 * 0.9, 0.09 ** 2]])
    catena = np.empty((passi, 2))
    acc = 0
    t0 = time.time()
    for k in range(passi):
        y = rng.multivariate_normal(x, passo)
        if 0 < y[0] < 1.5 and -0.5 < y[1] < 2.0:
            cy = sn.chi2(*y)
            if np.isfinite(cy) and math.log(rng.random() + 1e-300) < -0.5 * (cy - c):
                x, c = y, cy
                acc += 1
        catena[k] = x
        if k in (1000, 3000) or (k > 3000 and k % 5000 == 0):
            parte = catena[k // 2:k + 1]
            passo = np.cov(parte.T) * 2.38 ** 2 / 2 + np.eye(2) * 1e-8
        if k % 1000 == 0 and k:
            avvisa(f"MCMC: {k}/{passi} passi, accettati {100 * acc / k:.0f} % "
                   f"({(time.time() - t0) / k * (passi - k):.0f} s alla fine)")
            if fermo is not None and fermo.is_set():
                catena = catena[:k]
                break
    buona = catena[len(catena) // 4:]
    om, ol = buona[:, 0], buona[:, 1]
    q0 = om / 2 - ol
    # R̂ di Gelman-Rubin con la catena divisa in 4
    parti = np.array_split(buona, 4)
    medie = np.array([p.mean(0) for p in parti])
    var_in = np.array([p.var(0, ddof=1) for p in parti]).mean(0)
    nn = len(parti[0])
    var_tra = nn * medie.var(0, ddof=1)
    rhat = np.sqrt(((nn - 1) / nn * var_in + var_tra / nn) / var_in)
    return {"passi": len(catena), "accettati": acc / max(len(catena), 1), "catena": catena,
            "om": (float(om.mean()), float(om.std())), "ol": (float(ol.mean()), float(ol.std())),
            "q0": (float(q0.mean()), float(q0.std())), "p_accelera": float((q0 < 0).mean()),
            "p_lambda": float((ol > 0).mean()), "rhat": rhat.tolist()}


# ======================================================================= storia dell'espansione a(t)
MODELLI = [
    # chiave, nome italiano, nome inglese, Ω_m, Ω_Λ, colore
    ("nostro", "Il nostro universo (misurato)", "Our universe (measured)", None, None, "#fbbf24"),
    ("materia", "Solo materia (piatto)", "Matter only (flat)", 1.0, 0.0, "#60a5fa"),
    ("chiuso", "Molta materia: si richiude", "Lots of matter: recollapses", 3.0, 0.0, "#f87171"),
    ("vuoto", "Universo vuoto", "Empty universe", 0.0, 0.0, "#a3a3a3"),
]


def storia(om, ol, h0, t_futuro=45.0, passo=0.005, w0=-1.0, wa=0.0, a_max=60.0):
    """Integra ä = H0² (-Ω_m/(2a²) + Ω_Λ a) all'indietro fino al Big Bang e in avanti.
    Con w0, wa (1.4) l'energia oscura cambia: ä/a = −H0²/2 [Ω_m a⁻³ + Ω_DE ρ(a) (1 + 3w(a))].
    Restituisce tempi dal Big Bang (miliardi di anni), a(t), ȧ (in unità di H0 di oggi), t di oggi."""
    H = h0 / GYR

    def acc(a):
        if w0 == -1.0 and wa == 0.0:
            return H * H * (-om / (2 * a * a) + ol * a)
        w = w0 + wa * (1 - a)
        rho = a ** (-3 * (1 + w0 + wa)) * math.exp(-3 * wa * (1 - a))
        return H * H * (-om / (2 * a * a) - 0.5 * ol * rho * (1 + 3 * w) * a)

    def integra(verso, t_max):
        t, a, v = 0.0, 1.0, H
        ts, as_, vs = [0.0], [1.0], [v]
        while abs(t) < t_max:
            dt = verso * passo * min(1.0, a / 0.05) if verso < 0 else passo
            # RK4 su (a, v)
            k1a, k1v = v, acc(a)
            a2 = a + 0.5 * dt * k1a
            if a2 <= 0:
                break
            k2a, k2v = v + 0.5 * dt * k1v, acc(a2)
            a3 = a + 0.5 * dt * k2a
            if a3 <= 0:
                break
            k3a, k3v = v + 0.5 * dt * k2v, acc(a3)
            a4 = a + dt * k3a
            if a4 <= 0:
                break
            k4a, k4v = v + dt * k3v, acc(a4)
            a_n = a + dt / 6 * (k1a + 2 * k2a + 2 * k3a + k4a)
            v_n = v + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
            if a_n <= 1e-3 or not math.isfinite(a_n):
                break
            t, a, v = t + dt, a_n, v_n
            ts.append(t)
            as_.append(a)
            vs.append(v)
            if a > a_max:
                break
        return ts, as_, vs

    tb, ab, vb = integra(-1, 40.0)
    # ultimo pezzo fino ad a = 0: a ∝ t^(2/3) (materia) o ∝ t (vuoto)
    t0_bb = -tb[-1] + (ab[-1] / vb[-1]) * (2 / 3 if om > 0 else 1.0)
    tf, af, vf = integra(1, t_futuro)
    t = np.array(tb[::-1][:-1] + tf) + t0_bb
    a = np.array(ab[::-1][:-1] + af)
    v = np.array(vb[::-1][:-1] + vf) / H
    t = np.concatenate([[0.0], t])
    a = np.concatenate([[0.0], a])
    v = np.concatenate([[v[0] * 3 if om > 0 else v[0]], v])
    return {"t": t, "a": a, "adot": v, "oggi": float(t0_bb)}


def _modello_cambia(ris):
    """Il modello con l'energia oscura che cambia usato nei «due futuri»: fondo cosmico + DESI + Pantheon+."""
    m = ris.get("w0wa", {}).get("Pantheon+")
    if not m:
        return None
    return {"om": m["om"], "w0": m["w0_min"], "wa": m["wa_min"], "w0_media": m["w0"], "wa_media": m["wa"],
            "sigma": m["sigma"], "fonte": "CMB + DESI DR2 + Pantheon+"}


def storie(om, h0, t_futuro=None, cambia=None):
    out = {}
    for chiave, it, en, o, l, col in MODELLI:
        if chiave == "nostro":
            o, l = om, 1 - om
        s = storia(o, l, h0, t_futuro=t_futuro or 45.0)
        # ricampiona a passo fisso di tempo (0,05 miliardi di anni) per la pagina
        tt = np.arange(0, s["t"].max(), 0.05)
        out[chiave] = {"nome": it, "nome_en": en, "om": o, "ol": l, "colore": col, "oggi": s["oggi"],
                       "t": tt.round(3).tolist(), "a": np.interp(tt, s["t"], s["a"]).round(4).tolist(),
                       "adot": np.interp(tt, s["t"], s["adot"]).round(4).tolist(),
                       "fine": float(s["t"].max()), "richiude": bool(s["adot"][-1] < 0 and s["a"][-1] < 1)}
    if cambia:
        # stessa H0 e stessa Ω_m del nostro universo: cambia solo il comportamento dell'energia oscura
        s = storia(om, 1 - om, h0, t_futuro=t_futuro or 45.0, w0=cambia["w0"], wa=cambia["wa"])
        tt = np.arange(0, s["t"].max(), 0.05)
        out["cambia"] = {"nome": "Energia oscura che cambia (DESI)", "nome_en": "Evolving dark energy (DESI)",
                         "om": om, "ol": 1 - om, "w0": cambia["w0"], "wa": cambia["wa"], "colore": "#c084fc",
                         "oggi": s["oggi"], "t": tt.round(3).tolist(), "a": np.interp(tt, s["t"], s["a"]).round(4).tolist(),
                         "adot": np.interp(tt, s["t"], s["adot"]).round(4).tolist(), "fine": float(s["t"].max()),
                         "richiude": False}
    return out


def due_futuri(ris, h0=None, anni=200.0):
    """a(t) fino a «anni» miliardi di anni da oggi: costante cosmologica contro energia oscura che cambia."""
    c = ris.get("cambia")
    om = ris["piatto"]["om"]
    h0 = h0 or ris["h0"]["h0"]
    out = {"lcdm": storia(om, 1 - om, h0, t_futuro=anni, passo=0.02, a_max=1e4)}
    if c:
        out["cambia"] = storia(om, 1 - om, h0, t_futuro=anni, passo=0.02, w0=c["w0"], wa=c["wa"], a_max=1e4)
    return out


# ======================================================================= tabella delle supernove
def anno_da_mjd(mjd):
    return 1858.8767 + np.asarray(mjd, float) / 365.2425


def tabella_supernove(d, ris):
    """Una riga per supernova (le curve di luce doppie, da sondaggi diversi, si uniscono)."""
    om, h0, M = ris["piatto"]["om"], ris["h0"]["h0"], ris["h0"]["M"]
    cid = d["CID"]
    gruppi = {}
    for i, c in enumerate(cid):
        gruppi.setdefault(c, []).append(i)
    righe = []
    for c, idx in gruppi.items():
        idx = np.array(idx)
        Ci = np.linalg.inv(d.C[np.ix_(idx, idx)])
        w = Ci.sum(axis=1)
        mb = float((w * d["m_b_corr"][idx]).sum() / w.sum())
        err = float(1 / math.sqrt(Ci.sum()))
        i0 = idx[0]
        righe.append({"cid": c, "z": float(d["zHD"][i0]), "zhel": float(d["zHEL"][i0]), "ra": float(d["RA"][i0]),
                      "dec": float(d["DEC"][i0]), "mb": mb, "err": err, "cal": bool(d["IS_CALIBRATOR"][i0] == 1),
                      "ceph": float(d["CEPH_DIST"][i0]) if d["IS_CALIBRATOR"][i0] == 1 else None,
                      "sondaggi": sorted({SONDAGGI.get(int(d["IDSURVEY"][j]), str(int(d["IDSURVEY"][j]))) for j in idx}),
                      "anno": float(np.nanmedian(anno_da_mjd(d["PKMJD"][idx]))),
                      "massa_ospite": float(d["HOST_LOGMASS"][i0]) if d["HOST_LOGMASS"][i0] > 0 else None,
                      "x1": float(d["x1"][i0]), "c": float(d["c"][i0]), "n_curve": len(idx)})
    z = np.array([r["z"] for r in righe])
    zh = np.array([r["zhel"] for r in righe])
    dm = distanza_trasversa(z, om, 1 - om) * C_KMS / h0
    dm_vuoto = distanza_trasversa(z, 0.0, 0.0) * C_KMS / h0
    dm_mat = distanza_trasversa(z, 1.0, 0.0) * C_KMS / h0
    tl = tempo_ritardo(z, om, 1 - om, h0)
    for k, r in enumerate(righe):
        r["mu"] = r["mb"] - M
        r["dc_mpc"] = float(dm[k])
        r["tempo_fa"] = float(tl[k])
        r["mu_lcdm"] = float(5 * np.log10((1 + zh[k]) * dm[k]) + 25)
        r["mu_vuoto"] = float(5 * np.log10((1 + zh[k]) * dm_vuoto[k]) + 25)
        r["mu_materia"] = float(5 * np.log10((1 + zh[k]) * dm_mat[k]) + 25)
    righe.sort(key=lambda r: r["z"])
    return righe


# ======================================================================= testi
def _v(x, cifre=3):
    return f"{x:.{cifre}f}".replace(".", ",")


def testo_risultati(d, ris, lingua="it", mc=None):
    p, h, l, w, der = ris["piatto"], ris["h0"], ris["libero"], ris["w"], ris["derivate"]
    sig_mat = math.sqrt(max(ris["solo_materia"]["delta"], 0))
    sig_lam = math.sqrt(max(ris["senza_lambda"]["delta"], 0))
    if lingua == "it":
        r = [
            f"Supernove usate: {ris['n_sn']} curve di luce con z > {_v(Z_MIN, 2)} (covarianza completa STAT+SYS)",
            f"Universo piatto: Ω_m = {_v(p['om'])} ± {_v(p['om_err'])}, Ω_Λ = {_v(p['ol'])}  (Brout 2022: 0,334 ± 0,018)",
            f"Senza energia oscura il miglior universo (Ω_m = {_v(ris['senza_lambda']['om'], 2)}) va peggio: Δχ² = "
            f"{ris['senza_lambda']['delta']:.0f} (~{sig_lam:.0f} σ); solo materia Δχ² = {ris['solo_materia']['delta']:.0f}",
            f"Ω_m e Ω_Λ liberi: Ω_m = {_v(l['om'], 2)} ± {_v(l['om_err'], 2)}, Ω_Λ = {_v(l['ol'], 2)} ± {_v(l['ol_err'], 2)}; "
            f"probabilità che l'espansione acceleri oggi: " + (f"{100 * l['prob_accelera']:.2f} %".replace(".", ",")
                                                              if l['prob_accelera'] < 0.9999 else "oltre il 99,99 %"),
            f"H₀ con le Cefeidi ({h['n_cal']} calibratori): {_v(h['h0'], 2)} ± {_v(h['h0_err'], 2)} km/s/Mpc "
            f"(Brout 2022: 73,5 ± 1,1; Planck: 67,4 ± 0,5)",
            f"Energia oscura con w libero: w = {_v(w['w'], 2)} ± {_v(w['w_err'], 2)} (Brout 2022: −0,90 ± 0,14; "
            f"costante cosmologica: −1)",
            f"Parametro di decelerazione oggi q₀ = {_v(der['q0'], 2)} (negativo = accelera); l'accelerazione è "
            f"cominciata a z = {_v(der['z_transizione'], 2)}, {_v(der['t_transizione_fa'], 1)} miliardi di anni fa",
            f"Età dell'universo: {_v(der['eta'], 2)} miliardi di anni con H₀ = {_v(h['h0'], 1)}; "
            f"{_v(der['eta_h0_planck'], 2)} con H₀ di Planck; Planck da solo {_v(der['eta_planck'], 2)}",
        ]
        if "desi_piatto" in ris:
            r.append(f"BAO di DESI DR2 (universo piatto): Ω_m = {_v(ris['desi_piatto']['om'])} ± "
                     f"{_v(ris['desi_piatto']['om_err'])}; supernove + DESI: curvatura Ω_K = {_v(ris['sn_desi']['ok'], 2)}")
        for nome, a in ris.get("altri", {}).items():
            pub = PUBBLICATI.get("om_union3" if nome == "Union3" else "om_dovekie")
            r.append(f"{nome} ({a['n']} punti): Ω_m = {_v(a['om'])} ± {_v(a['om_err'])} nell'universo piatto "
                     f"(pubblicato {_v(pub[0])} ± {_v(pub[1])}); w = {_v(a['w'], 2)} ± {_v(a['w_err'], 2)}")
        ww = ris.get("w0wa", {})
        for nome, m in ww.items():
            chi = "fondo cosmico + DESI" + ("" if nome == "cmb" else f" + {nome}")
            pub = PUBBLICATI.get(f"w0wa_{nome}")
            r.append(f"Energia oscura che cambia ({chi}): w0 = {_v(m['w0'], 2)} ± {_v(m['w0_err'], 2)}, "
                     f"wa = {_v(m['wa'], 2)} ± {_v(m['wa_err'], 2)}; lontano dalla costante cosmologica "
                     f"{_v(m['sigma'], 1)} σ" + (f" (pubblicato w0 {_v(pub[0][0], 2)}, wa {_v(pub[1][0], 2)})" if pub else ""))
        c = ris.get("cambia")
        if c and "cambia" in ris.get("storia", {}):
            tf = _fine_accelerazione(ris["storia"]["cambia"])
            r.append("Se l'energia oscura continuasse a cambiare così, l'accelerazione finirebbe " +
                     (f"fra circa {_v(tf, 0)} miliardi di anni" if tf else "nel futuro") +
                     "; con la costante cosmologica invece accelera per sempre")
        if mc:
            r.append(f"MCMC ({mc['passi']} passi, R̂ {max(mc['rhat']):.3f}): Ω_m = {_v(mc['om'][0], 2)} ± {_v(mc['om'][1], 2)}, "
                     f"Ω_Λ = {_v(mc['ol'][0], 2)} ± {_v(mc['ol'][1], 2)}, q₀ = {_v(mc['q0'][0], 2)} ± {_v(mc['q0'][1], 2)}")
        return "\n".join(r).replace("R̂", "indice R")
    r = [
        f"Supernovae used: {ris['n_sn']} light curves with z > {Z_MIN} (full STAT+SYS covariance)",
        f"Flat ΛCDM: Ωm = {p['om']:.3f} ± {p['om_err']:.3f}, ΩΛ = {p['ol']:.3f}  (Brout+2022: 0.334 ± 0.018)",
        f"Best universe without dark energy (Ωm = {ris['senza_lambda']['om']:.2f}): Δχ² = {ris['senza_lambda']['delta']:.0f} "
        f"(~{sig_lam:.0f}σ); matter only Δχ² = {ris['solo_materia']['delta']:.0f} (~{sig_mat:.0f}σ)",
        f"Free Ωm, ΩΛ: Ωm = {l['om']:.2f} ± {l['om_err']:.2f}, ΩΛ = {l['ol']:.2f} ± {l['ol_err']:.2f}",
        f"H0 with Cepheid hosts ({h['n_cal']} calibrators): {h['h0']:.2f} ± {h['h0_err']:.2f} km/s/Mpc "
        f"(Brout+2022: 73.5 ± 1.1; Planck 2018: 67.4 ± 0.5)",
        f"Flat wCDM: w = {w['w']:.2f} ± {w['w_err']:.2f} (Brout+2022: −0.90 ± 0.14)",
        f"Deceleration parameter q0 = {der['q0']:.2f}; acceleration began at z = {der['z_transizione']:.2f}, "
        f"{der['t_transizione_fa']:.1f} Gyr ago",
        f"Age of the Universe: {der['eta']:.2f} Gyr (H0 = {h['h0']:.1f}); {der['eta_h0_planck']:.2f} Gyr with Planck H0",
    ]
    if "desi_piatto" in ris:
        r.append(f"DESI DR2 BAO (flat): Ωm = {ris['desi_piatto']['om']:.3f} ± {ris['desi_piatto']['om_err']:.3f}; "
                 f"SNe + DESI: ΩK = {ris['sn_desi']['ok']:.2f}")
    for nome, a in ris.get("altri", {}).items():
        r.append(f"{nome} ({a['n']} points): flat Ωm = {a['om']:.3f} ± {a['om_err']:.3f}; w = {a['w']:.2f} ± {a['w_err']:.2f}")
    for nome, m in ris.get("w0wa", {}).items():
        chi = "CMB + DESI" + ("" if nome == "cmb" else f" + {nome}")
        r.append(f"Evolving dark energy ({chi}): w0 = {m['w0']:.2f} ± {m['w0_err']:.2f}, wa = {m['wa']:.2f} ± "
                 f"{m['wa_err']:.2f}; {m['sigma']:.1f}σ from a cosmological constant")
    if mc:
        r.append(f"MCMC ({mc['passi']} steps, R̂ {max(mc['rhat']):.3f}): Ωm = {mc['om'][0]:.2f} ± {mc['om'][1]:.2f}, "
                 f"ΩΛ = {mc['ol'][0]:.2f} ± {mc['ol'][1]:.2f}, q0 = {mc['q0'][0]:.2f} ± {mc['q0'][1]:.2f}")
    return "\n".join(r)


# ======================================================================= pagina WebGL
def esporta_pagina(d, ris, cartella, avvisa=print):
    cartella = Path(cartella)
    cartella.mkdir(parents=True, exist_ok=True)
    righe = tabella_supernove(d, ris)
    sn = []
    for r in righe:
        sn.append([r["cid"], round(r["z"], 5), round(r["ra"], 5), round(r["dec"], 5), round(r["dc_mpc"], 2),
                   round(r["tempo_fa"], 4), round(r["mu"], 3), round(r["err"], 3), round(r["mu_lcdm"], 3),
                   round(r["mu_vuoto"], 3), round(r["mu_materia"], 3), round(r["anno"], 2), "/".join(r["sondaggi"]),
                   1 if r["cal"] else 0, r["massa_ospite"] and round(r["massa_ospite"], 2), r["n_curve"]])
    om, h0 = ris["piatto"]["om"], ris["h0"]["h0"]
    # curve del diagramma di Hubble per la pagina
    zc = np.geomspace(0.001, 2.4, 200)
    curve = {}
    for chiave, o, l in (("lcdm", om, 1 - om), ("vuoto", 0.0, 0.0), ("materia", 1.0, 0.0)):
        curve[chiave] = (5 * np.log10((1 + zc) * distanza_trasversa(zc, o, l) * C_KMS / h0) + 25).round(4).tolist()
    # gusci del tempo per il viaggio: raggio comovente a 1, 2, … miliardi di anni fa
    zz = np.linspace(0, 3.5, 3501)
    tl = tempo_ritardo(zz, om, 1 - om, h0)
    dcz = distanza_trasversa(zz, om, 1 - om) * C_KMS / h0
    gusci = []
    for g in range(1, int(tl.max())):
        zg = float(np.interp(g, tl, zz))
        gusci.append([g, round(zg, 4), round(float(np.interp(zg, zz, dcz)), 1)])
    # tabella t(D) per l'orologio del volo
    dd = np.geomspace(1, dcz.max(), 300)
    dati = {
        "versione": VERSIONE, "firma": FIRMA, "creato": time.strftime("%Y-%m-%d %H:%M"),
        "colonne": ["cid", "z", "ra", "dec", "dc", "fa", "mu", "err", "mu_lcdm", "mu_vuoto", "mu_materia", "anno",
                    "sondaggi", "cal", "massa", "n_curve"],
        "sn": sn,
        "zc": zc.round(5).tolist(), "curve": curve,
        "gusci": gusci,
        "orologio": {"d": dd.round(2).tolist(), "fa": np.interp(dd, dcz, tl).round(4).tolist(),
                     "z": np.interp(dd, dcz, zz).round(4).tolist()},
        "par": {"om": om, "om_err": ris["piatto"]["om_err"], "ol": 1 - om, "h0": h0, "h0_err": ris["h0"]["h0_err"],
                "M": ris["h0"]["M"], "eta": ris["derivate"]["eta"], "eta_h0_planck": ris["derivate"]["eta_h0_planck"],
                "eta_planck": ris["derivate"]["eta_planck"], "q0": ris["derivate"]["q0"],
                "z_t": ris["derivate"]["z_transizione"], "t_t_fa": ris["derivate"]["t_transizione_fa"],
                "w": ris["w"]["w"], "w_err": ris["w"]["w_err"],
                "dchi2_materia": ris["solo_materia"]["delta"], "dchi2_senza_lambda": ris["senza_lambda"]["delta"],
                "h0_planck": PUBBLICATI["h0_planck"][0], "om_planck": PUBBLICATI["om_planck"][0]},
        "storie": {k: v for k, v in ris["storia"].items()},
        "storie_planck": storie(PUBBLICATI["om_planck"][0], PUBBLICATI["h0_planck"][0], cambia=ris.get("cambia")),
    }
    futuri = dati_futuri(ris)
    if futuri:
        dati["futuri"] = futuri
    if ris.get("cambia") and "cambia" in ris["storia"]:
        c = ris["cambia"]
        dati["cambia"] = {"w0": c["w0"], "wa": c["wa"], "sigma": c["sigma"], "fonte": c["fonte"],
                          "fine_acc": _fine_accelerazione(ris["storia"]["cambia"])}
    p = cartella / "dati_universo.js"
    testo = json.dumps(dati, ensure_ascii=False, separators=(",", ":"))
    p.write_text("const DATI_UNIVERSO = " + testo + ";\n", encoding="utf-8")
    avvisa(f"pagina: {len(sn)} supernove, {p.stat().st_size // 1024} kB di dati")
    return p, len(sn)


def prepara_pagina(d, ris, cartella, sorgente_html, avvisa=print):
    cartella = Path(cartella)
    p, n = esporta_pagina(d, ris, cartella, avvisa)
    dest = cartella / "universo.html"
    shutil.copyfile(sorgente_html, dest)
    return dest, n


# ======================================================================= suono
def suono_espansione(ris, cartella, chiave="nostro", durata=42.0, frequenza=44100, t_max=None):
    """La velocità di espansione ȧ(t) diventa l'altezza di una nota: scende mentre la materia frena,
    risale quando vince l'energia oscura. Un rintocco segna «oggi», uno la fine della frenata."""
    s = ris["storia"][chiave]
    t = np.array(s["t"])
    v = np.array(s["adot"])
    t_max = t_max or min(t.max(), s["oggi"] + 30.0)
    m = t <= t_max
    t, v = t[m], v[m]
    n = int(durata * frequenza)
    tt = np.linspace(t[1], t[-1], n)
    vv = np.interp(tt, t, v)
    # altezza: log della velocità; 0,6 ȧ0 → 220 Hz circa, 3 ȧ0 → ~800 Hz
    lv = np.log(np.clip(vv, 0.05, 50))
    f = 330 * np.exp(0.8 * lv)
    f = np.clip(f, 80, 1600)
    fase = 2 * np.pi * np.cumsum(f) / frequenza
    seg = 0.55 * np.sin(fase) + 0.18 * np.sin(2 * fase) + 0.08 * np.sin(3 * fase)
    # rintocchi
    for t_evento, alt in ((s["oggi"], 1320.0), (tt[np.argmin(vv)] if np.argmin(vv) not in (0, n - 1) else None, 990.0)):
        if t_evento is None or not (tt[0] < t_evento < tt[-1]):
            continue
        k = int(np.searchsorted(tt, t_evento))
        lun = int(1.6 * frequenza)
        x = np.arange(min(lun, n - k)) / frequenza
        seg[k:k + len(x)] += 0.45 * np.sin(2 * np.pi * alt * x) * np.exp(-x * 2.6)
    inv = np.minimum(1, np.minimum(np.arange(n), n - np.arange(n)) / (0.4 * frequenza))
    seg *= inv
    seg /= max(1e-9, np.abs(seg).max()) / 0.8
    cartella = Path(cartella)
    cartella.mkdir(parents=True, exist_ok=True)
    p = cartella / f"espansione_{chiave}.wav"
    with wave.open(str(p), "wb") as w:
        w.setnchannels(1)
        w.setsampwidth(2)
        w.setframerate(frequenza)
        w.writeframes((seg * 32767).astype("<i2").tobytes())
    return {"wav": p.name, "durata": durata, "nome": s["nome"], "t_max": float(t_max)}


# ======================================================================= grafici (inglese)
NERO = "#070b1a"


def _cubica_1d(y, fattore, asse):
    """Ricampiona lungo un asse con la cubica di Catmull-Rom (passa per i punti calcolati)."""
    y = np.moveaxis(np.asarray(y, float), asse, 0)
    n = y.shape[0]
    x = np.linspace(0, n - 1, (n - 1) * fattore + 1)
    i = np.clip(np.floor(x).astype(int), 0, n - 2)
    t = (x - i)[(...,) + (None,) * (y.ndim - 1)]
    p0, p1, p2, p3 = y[np.maximum(i - 1, 0)], y[i], y[i + 1], y[np.minimum(i + 2, n - 1)]
    r = 0.5 * (2 * p1 + (p2 - p0) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t ** 2 + (3 * p1 - p0 - 3 * p2 + p3) * t ** 3)
    return np.moveaxis(r, 0, asse)


def _liscia(gx, gy, z, fattore=4):
    z = np.array(z, float)
    m = np.nanmin(z)
    z = np.minimum(np.where(np.isfinite(z), z, m + 60), m + 60)      # niente salti enormi vicino ai bordi
    z = _cubica_1d(_cubica_1d(z, fattore, 0), fattore, 1)
    gx = np.linspace(gx[0], gx[-1], (len(gx) - 1) * fattore + 1)
    gy = np.linspace(gy[0], gy[-1], (len(gy) - 1) * fattore + 1)
    return gx, gy, z


def _contorni(ax, gx, gy, chi2, colore, nome, riempi=True, liscia=False):
    import matplotlib.colors as mc
    z = np.array(chi2)
    if liscia:
        gx, gy, z = _liscia(np.asarray(gx), np.asarray(gy), z)
    l1, l2 = _livelli(z)
    if riempi:
        base = np.array(mc.to_rgb(colore))
        ax.contourf(gx, gy, z, levels=[np.nanmin(z) - 1, l1, l2], colors=[(*base, 0.55), (*base, 0.25)])
    ax.contour(gx, gy, z, levels=[l1, l2], colors=[colore], linewidths=[1.4, 0.9])
    ax.plot([], [], color=colore, lw=6, alpha=0.5, label=nome)


def disegna_hubble(fig, d, ris, righe=None):
    righe = righe or tabella_supernove(d, ris)
    z = np.array([r["z"] for r in righe])
    mu = np.array([r["mu"] for r in righe])
    err = np.array([r["err"] for r in righe])
    cal = np.array([r["cal"] for r in righe])
    om, h0 = ris["piatto"]["om"], ris["h0"]["h0"]
    gs = fig.add_gridspec(2, 1, height_ratios=[2.2, 1], hspace=0.02)
    ax = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1], sharex=ax)
    zc = np.geomspace(0.001, 2.4, 300)
    mod = {}
    for chiave, o, l, col, nome in (("lcdm", om, 1 - om, "#d97706", f"ΛCDM fit (Ωm = {om:.3f}, ΩΛ = {1 - om:.3f})"),
                                    ("vuoto", 0, 0, "#6b7280", "empty universe (coasting)"),
                                    ("materia", 1, 0, "#2563eb", "matter only (Ωm = 1)")):
        mod[chiave] = 5 * np.log10((1 + zc) * distanza_trasversa(zc, o, l) * C_KMS / h0) + 25
        ax.plot(zc, mod[chiave], color=col, lw=1.6 if chiave == "lcdm" else 1.1, label=nome,
                ls="-" if chiave == "lcdm" else "--", zorder=3)
    ax.errorbar(z[~cal], mu[~cal], yerr=err[~cal], fmt="o", ms=2.2, color="#64748b", ecolor="#cbd5e1", elinewidth=0.5,
                alpha=0.7, label=f"Pantheon+ SNe Ia ({(~cal).sum()})", zorder=2)
    ax.errorbar(z[cal], mu[cal], yerr=err[cal], fmt="D", ms=3.4, color="#be185d", ecolor="#f9a8d4", elinewidth=0.6,
                label=f"in Cepheid hosts ({cal.sum()})", zorder=4)
    ax.set_xscale("log")
    ax.set_ylabel("distance modulus μ (mag)")
    ax.set_title(f"Hubble diagram – brighter ↑ fainter ↓ (H0 = {h0:.1f} km/s/Mpc from the Cepheid calibration)",
                 fontsize="medium")
    ax.legend(loc="upper left", fontsize="small")
    ax.tick_params(labelbottom=False)
    # residui rispetto all'universo vuoto, con medie per intervalli di log z
    zv = 5 * np.log10((1 + z) * distanza_trasversa(z, 0, 0) * C_KMS / h0) + 25
    res = mu - zv
    ax2.axhline(0, color="#6b7280", ls="--", lw=1)
    ax2.scatter(z, res, s=3, color="#94a3b8", alpha=0.45, lw=0)
    bordi = np.geomspace(0.01, 2.3, 16)
    zb, rb, eb = [], [], []
    for a_, b_ in zip(bordi[:-1], bordi[1:]):
        m = (z >= a_) & (z < b_)
        if m.sum() >= 3:
            wgt = 1 / err[m] ** 2
            zb.append(np.exp(np.mean(np.log(z[m]))))
            rb.append((wgt * res[m]).sum() / wgt.sum())
            eb.append(max(1 / math.sqrt(wgt.sum()), res[m].std() / math.sqrt(m.sum())))
    ax2.errorbar(zb, rb, yerr=eb, fmt="o", color="#b45309", ms=5, capsize=2, label="binned", zorder=4)
    for chiave, col in (("lcdm", "#d97706"), ("materia", "#2563eb")):
        ax2.plot(zc, mod[chiave] - mod["vuoto"], color=col, lw=1.4 if chiave == "lcdm" else 1.1,
                 ls="-" if chiave == "lcdm" else "--")
    ax2.set_ylim(-0.9, 0.6)
    ax2.set_xlabel("redshift z")
    ax2.set_ylabel("μ − μ(empty) (mag)")
    ax2.text(0.012, 0.42, "farther than expected → acceleration", fontsize="small", color="#92400e")
    ax2.text(0.012, -0.75, "matter only: closer → deceleration", fontsize="small", color="#1d4ed8")
    ax2.invert_yaxis()


def disegna_triangolo(fig, d, ris, mc=None):
    ax = fig.add_subplot(111)
    g = ris["griglia_sn"]
    gx, gy = np.array(g["om"]), np.array(g["ol"])
    # zone di sfondo
    O = np.linspace(0, 1, 200)
    ax.fill_between(O, O / 2, -0.2, color="#dbeafe", alpha=0.5, lw=0)
    ax.text(0.80, 0.18, "decelerating", color="#1d4ed8", fontsize="small", rotation=20)
    ax.text(0.62, 0.55, "accelerating", color="#92400e", fontsize="small", rotation=20)
    ax.plot(O, O / 2, color="#93c5fd", lw=1)
    ax.plot(O, 1 - O, color="#334155", lw=0.9, ls=":")
    ax.text(0.05, 0.97, "flat", color="#334155", fontsize="small", rotation=-40)
    # Ω_tot dalla CMB (Le note del Big Bang)
    t, e = OMEGA_TOT_NOTE
    ax.fill_between(O, t - e - O, t + e - O, color="#a78bfa", alpha=0.35, lw=0)
    ax.plot([], [], color="#a78bfa", lw=6, alpha=0.6,
            label=f"CMB peaks, Ωtot = {t:.3f} ± {e:.3f} ('Le note del Big Bang')")
    if "griglia_desi" in ris:
        _contorni(ax, gx, gy, ris["griglia_desi"]["chi2"], "#16a34a", "DESI DR2 BAO (this program)")
    _contorni(ax, gx, gy, g["chi2"], "#d97706", f"Pantheon+ SNe Ia (this program)")
    if mc is not None:
        c = mc["catena"][len(mc["catena"]) // 4::7]
        ax.scatter(c[:, 0], c[:, 1], s=1, color="#7c2d12", alpha=0.25, lw=0, label=f"MCMC samples ({mc['passi']})")
    ax.plot(PUBBLICATI["om_planck"][0], 1 - PUBBLICATI["om_planck"][0], "*", color="#7c3aed", ms=11,
            label="Planck 2018 (flat ΛCDM)")
    ax.plot(1, 0, "s", color="#2563eb", ms=6)
    ax.text(0.97, 0.03, "matter only", ha="right", color="#2563eb", fontsize="small")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.5)
    ax.set_xlabel("Ωm (matter)")
    ax.set_ylabel("ΩΛ (dark energy)")
    ax.set_title("What is the Universe made of? 68% and 95% regions", fontsize="medium")
    ax.legend(loc="upper right", fontsize="x-small")


def disegna_espansione(fig, d, ris, chiavi=None):
    ax = fig.add_subplot(121)
    ax2 = fig.add_subplot(122)
    st = ris["storia"]
    oggi = st["nostro"]["oggi"]
    for chiave, it, en, *_ , col in MODELLI:
        if chiavi and chiave not in chiavi:
            continue
        s = st[chiave]
        t = np.array(s["t"]) - s["oggi"]
        ax.plot(t, s["a"], color=col, lw=2 if chiave == "nostro" else 1.2, label=en)
        ax2.plot(t, s["adot"], color=col, lw=2 if chiave == "nostro" else 1.2)
    for a in (ax, ax2):
        a.axvline(0, color="#374151", lw=0.8, ls=":")
        a.set_xlabel("time from today (billion years)")
        a.set_xlim(-16, 22)
    ax.set_ylim(0, 4)
    ax.set_ylabel("size of the Universe a(t) (today = 1)")
    ax.legend(loc="upper left", fontsize="x-small")
    ax.set_title("How the Universe grows", fontsize="medium")
    ax2.set_ylim(0, 3)
    ax2.set_ylabel("expansion speed da/dt (today = 1)")
    s = st["nostro"]
    i = int(np.argmin(s["adot"]))
    ti = s["t"][i] - s["oggi"]
    ax2.annotate(f"slowest: {-ti:.1f} Gyr ago\n(dark energy takes over)", (ti, s["adot"][i]), (ti - 9, 2.2),
                 arrowprops=dict(arrowstyle="->", color="#92400e"), color="#92400e", fontsize="small")
    ax2.set_title("Braking, then accelerating", fontsize="medium")


LUCE_GPC = 0.306601          # distanza percorsa dalla luce in un miliardo di anni, in Gpc


def dati_futuri(ris, anni=100.0, passo=0.25):
    """1.5: i «due futuri» da oggi: a(t), ȧ, fronte di un messaggio di luce partito oggi (distanza comovente,
    Gpc) e orizzonte degli eventi (solo con Λ: con l'energia oscura che cambia non c'è)."""
    c = ris.get("cambia")
    if not c:
        return None
    om = ris["piatto"]["om"]
    h0 = ris["h0"]["h0"]
    tt = np.arange(0.0, anni + 1e-9, passo)
    out = {"t": tt.round(3).tolist(), "w0": c["w0"], "wa": c["wa"], "sigma": c["sigma"], "fonte": c["fonte"]}
    for k, w0, wa in (("lcdm", -1.0, 0.0), ("cambia", c["w0"], c["wa"])):
        s = storia(om, 1 - om, h0, t_futuro=max(anni, 160.0), passo=0.02, w0=w0, wa=wa, a_max=2e4)
        t = np.asarray(s["t"]) - s["oggi"]
        a = np.asarray(s["a"])
        m = t >= 0
        t, a, v = t[m], a[m], np.asarray(s["adot"])[m]
        luce = np.concatenate([[0.0], np.cumsum(0.5 * (1 / a[1:] + 1 / a[:-1]) * np.diff(t))]) * LUCE_GPC
        d = {"a": np.interp(tt, t, a).round(4).tolist(), "adot": np.interp(tt, t, v).round(4).tolist(),
             "luce": np.interp(tt, t, luce).round(4).tolist()}
        if k == "lcdm":
            # orizzonte degli eventi: luce che parte al tempo t e arriva all'infinito; coda esatta a(t) ∝ e^{H∞ t}
            h_inf = h0 / GYR * math.sqrt(1 - om)
            coda = LUCE_GPC / (a[-1] * h_inf)
            oriz = luce[-1] + coda - luce
            d["orizzonte"] = np.interp(tt, t, oriz).round(4).tolist()
        else:
            d["fine_acc"] = _fine_accelerazione({"t": list(t + s["oggi"]), "adot": list(v), "oggi": s["oggi"]})
        out[k] = d
    return out


def _fine_accelerazione(s):
    """Tempo da oggi (miliardi di anni) in cui la velocità di espansione è massima (dopo oggi), o None."""
    t = np.asarray(s["t"]) - s["oggi"]
    v = np.asarray(s["adot"])
    m = t > 0.5
    if not m.any():
        return None
    i = int(np.argmax(v[m]))
    return float(t[m][i]) if i < m.sum() - 1 else None


def disegna_confronto(fig, d, ris):
    """1.4: tre campioni di supernove, l'energia oscura che cambia (w0–wa) e i due futuri."""
    sx = fig.add_subplot(131)
    cx = fig.add_subplot(132)
    dx = fig.add_subplot(133)
    # --- 1. Ω_m–Ω_Λ con tre campioni
    g = ris["griglia_sn"]
    gx, gy = np.array(g["om"]), np.array(g["ol"])
    O = np.linspace(0, 1, 200)
    sx.fill_between(O, O / 2, -0.2, color="#dbeafe", alpha=0.5, lw=0)
    sx.plot(O, O / 2, color="#93c5fd", lw=1)
    sx.plot(O, 1 - O, color="#334155", lw=0.9, ls=":")
    sx.text(0.80, 0.18, "decelerating", color="#1d4ed8", fontsize="x-small", rotation=20)
    if "griglia_desi" in ris:
        _contorni(sx, gx, gy, ris["griglia_desi"]["chi2"], "#0ea5e9", "DESI DR2 BAO")
    for nome, a in ris.get("altri", {}).items():
        _contorni(sx, gx, gy, a["griglia"], COLORI_SN[nome], f"{nome} ({a['n']})")
    _contorni(sx, gx, gy, g["chi2"], COLORI_SN["Pantheon+"], f"Pantheon+ ({ris['n_sn']})")
    sx.set_xlim(0, 1)
    sx.set_ylim(0, 1.5)
    sx.set_xlabel("Ωm (matter)")
    sx.set_ylabel("ΩΛ (dark energy)")
    sx.set_title("Three supernova samples agree", fontsize="medium")
    sx.legend(loc="upper right", fontsize="x-small")
    # --- 2. w0–wa
    ww = ris.get("w0wa", {})
    for nome, colore, etichetta in (("cmb", "#94a3b8", "CMB + DESI"), ("Pantheon+", COLORI_SN["Pantheon+"], "+ Pantheon+"),
                                    ("Union3", COLORI_SN["Union3"], "+ Union3"),
                                    ("DES-Dovekie", COLORI_SN["DES-Dovekie"], "+ DES-Dovekie")):
        if nome not in ww:
            continue
        m = ww[nome]
        gg = m["griglia"]
        _contorni(cx, np.array(gg["w0"]), np.array(gg["wa"]), np.array(gg["chi2"]), colore,
                  f"{etichetta}: {m['sigma']:.1f}σ from Λ", riempi=nome != "cmb", liscia=True)
        pub = PUBBLICATI.get(f"w0wa_{nome}")
        if pub:
            cx.errorbar(pub[0][0], pub[1][0], xerr=pub[0][1], yerr=pub[1][1], fmt="o", ms=3.5, color=colore, mec="k",
                        mew=0.5, elinewidth=0.8, capsize=0)
    cx.plot(-1, 0, "*", color="#111827", ms=13, zorder=5)
    cx.annotate("cosmological\nconstant Λ", (-1, 0), (-1.38, 0.55), fontsize="x-small", color="#111827",
                arrowprops=dict(arrowstyle="->", color="#111827", lw=0.8))
    cx.axhline(0, color="#cbd5e1", lw=0.7)
    cx.axvline(-1, color="#cbd5e1", lw=0.7)
    cx.set_xlim(-1.45, 0.05)
    cx.set_ylim(-3.8, 1.0)
    cx.set_xlabel("w0 (dark energy today)")
    cx.set_ylabel("wa (how it changes)")
    cx.set_title("Is dark energy changing?", fontsize="medium")
    cx.legend(loc="lower left", fontsize="x-small")
    cx.text(0.99, 0.99, "dots: published\n(DESI 2025, Popovic 2025)", transform=cx.transAxes, ha="right", va="top",
            fontsize="xx-small", color="#475569")
    # --- 3. due futuri
    f = due_futuri(ris, anni=100.0)
    for k, colore, nome in (("lcdm", COLORI_SN["Pantheon+"], "constant dark energy (Λ)"),
                            ("cambia", "#a855f7", "evolving dark energy (best fit)")):
        if k not in f:
            continue
        s = f[k]
        t = np.asarray(s["t"]) - s["oggi"]
        m = t <= 100
        dx.plot(t[m], np.asarray(s["a"])[m], color=colore, lw=2.2, label=nome)
        tf = _fine_accelerazione(s)
        if tf is not None:
            af = float(np.interp(tf, t, s["a"]))
            dx.plot(tf, af, "o", color=colore, ms=6, mec="k", mew=0.6)
            dx.annotate(f"acceleration ends\nin {tf:.0f} Gyr", (tf, af), (tf + 12, af * 0.35), fontsize="x-small",
                        color="#6b21a8", arrowprops=dict(arrowstyle="->", color="#6b21a8", lw=0.8))
    dx.axvline(0, color="#64748b", lw=0.8, ls=":")
    dx.set_yscale("log")
    dx.set_xlim(-14, 100)
    dx.set_ylim(0.05, 2000)
    dx.set_xlabel("billion years from today")
    dx.set_ylabel("size of the Universe a(t) (today = 1)")
    dx.set_title("Two possible futures", fontsize="medium")
    dx.legend(loc="upper left", fontsize="x-small")
    c = ris.get("cambia")
    if c:
        dx.text(0.98, 0.03, f"w0 = {c['w0']:.2f}, wa = {c['wa']:.2f} ({c['fonte']})\nif the trend continued unchanged",
                transform=dx.transAxes, ha="right", va="bottom", fontsize="xx-small", color="#475569")


def disegna_w(fig, d, ris):
    ax = fig.add_subplot(111)
    g = ris["griglia_w"]
    _contorni(ax, np.array(g["om"]), np.array(g["w"]), g["chi2"], "#d97706", "Pantheon+ SNe Ia, flat wCDM")
    ax.axhline(-1, color="#7c3aed", lw=1, ls="--", label="cosmological constant (w = −1)")
    w0, e0, _ = PUBBLICATI["w_piatto"]
    ax.errorbar([0.309], [w0], yerr=[e0], fmt="o", color="#111827", capsize=3, label="Brout+2022 (SNe only)")
    ax.set_xlabel("Ωm")
    ax.set_ylabel("dark-energy equation of state w")
    ax.set_title(f"Is dark energy constant? w = {ris['w']['w']:.2f} ± {ris['w']['w_err']:.2f}", fontsize="medium")
    ax.legend(loc="lower right", fontsize="x-small")


def disegna_mcmc(fig, d, ris, mc):
    if mc is None:
        ax = fig.add_subplot(111)
        ax.axis("off")
        ax.text(0.5, 0.5, "Press 'Avvia l'MCMC' to sample Ωm and ΩΛ", ha="center", va="center", fontsize="large",
                color="#6b7280")
        return
    c = mc["catena"]
    gs = fig.add_gridspec(2, 2, width_ratios=[1.4, 1])
    a1 = fig.add_subplot(gs[0, 0])
    a2 = fig.add_subplot(gs[1, 0], sharex=a1)
    a3 = fig.add_subplot(gs[:, 1])
    a1.plot(c[:, 0], lw=0.4, color="#2563eb")
    a1.set_ylabel("Ωm")
    a2.plot(c[:, 1], lw=0.4, color="#d97706")
    a2.set_ylabel("ΩΛ")
    a2.set_xlabel("step")
    for a in (a1, a2):
        a.axvline(len(c) // 4, color="#9ca3af", ls=":", lw=1)
    a1.set_title(f"MCMC chain ({mc['passi']} steps, acceptance {100 * mc['accettati']:.0f} %, "
                 f"R̂ ≤ {max(mc['rhat']):.3f})", fontsize="small")
    q = c[len(c) // 4:, 0] / 2 - c[len(c) // 4:, 1]
    a3.hist(q, bins=60, color="#f59e0b", alpha=0.8)
    a3.axvline(0, color="#1d4ed8", lw=1.2)
    a3.set_xlabel("deceleration parameter q0 = Ωm/2 − ΩΛ")
    a3.set_title(f"q0 = {mc['q0'][0]:.2f} ± {mc['q0'][1]:.2f}\nP(accelerating) = {100 * mc['p_accelera']:.3f} %",
                 fontsize="small")
    a3.text(0.02, 0.95, "← accelerating", transform=a3.transAxes, color="#92400e", fontsize="small", va="top")


# ======================================================================= poster e risultati
def cartella_risultati():
    c = RISULTATI / time.strftime("%Y-%m-%d_%H%M")
    c.mkdir(parents=True, exist_ok=True)
    return c


def poster(d, ris, percorso, mc=None, dpi=200):
    """Poster A2 orizzontale in inglese, fondo scuro."""
    import matplotlib
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    righe = tabella_supernove(d, ris)
    stile = {"font.size": 13, "axes.facecolor": "#0b1226", "figure.facecolor": NERO, "axes.edgecolor": "#64748b",
             "axes.labelcolor": "#e2e8f0", "xtick.color": "#cbd5e1", "ytick.color": "#cbd5e1", "text.color": "#e2e8f0",
             "legend.facecolor": "#0f172a", "legend.edgecolor": "#334155", "legend.labelcolor": "#e2e8f0"}
    with matplotlib.rc_context(stile):
        fig = Figure(figsize=(23.4, 16.5))
        FigureCanvasAgg(fig)
        testa, corpo = fig.subfigures(2, 1, height_ratios=[0.095, 0.905])
        for s_ in (testa, corpo):
            s_.set_facecolor(NERO)
        testa.text(0.03, 0.62, "The accelerating Universe", fontsize=46, weight="bold", color="#fde68a", va="center")
        testa.text(0.03, 0.12, f"{len(righe)} type Ia supernovae from Pantheon+ (z = 0.001 – 2.26) show that the expansion "
                   "of the Universe is speeding up", fontsize=19, color="#cbd5e1", va="center")
        sub = corpo.subfigures(1, 2, width_ratios=[1.35, 1], wspace=0.02)
        for s_ in sub:
            s_.set_facecolor(NERO)
        s0 = sub[0].subfigures(2, 1, height_ratios=[1.45, 1])
        for s_ in s0:
            s_.set_facecolor(NERO)
        _poster_hubble(s0[0], righe, ris)
        _poster_espansione(s0[1], ris)
        s1 = sub[1].subfigures(2, 1, height_ratios=[1.25, 1])
        for s_ in s1:
            s_.set_facecolor(NERO)
        _poster_triangolo(s1[0], ris, mc)
        _poster_numeri(s1[1], ris, mc)
        fig.text(0.985, 0.006, f"L'universo che accelera {VERSIONE} · {FIRMA} · data: Pantheon+ (Scolnic+2022, "
                 "Brout+2022), Union3, DES-Dovekie, DESI DR2 BAO, Planck 2018", ha="right", fontsize=11, color="#94a3b8")
        fig.savefig(percorso, dpi=dpi, facecolor=NERO)
    return percorso


def _poster_hubble(sf, righe, ris):
    z = np.array([r["z"] for r in righe])
    mu = np.array([r["mu"] for r in righe])
    om, h0 = ris["piatto"]["om"], ris["h0"]["h0"]
    zv = 5 * np.log10((1 + z) * distanza_trasversa(z, 0, 0) * C_KMS / h0) + 25
    ax = sf.add_axes([0.08, 0.12, 0.88, 0.76])
    import matplotlib
    cm = matplotlib.colormaps["plasma"]
    ax.scatter(z, mu - zv, c=np.log10(z), cmap=cm, s=9, alpha=0.75, lw=0, vmin=-3, vmax=0.4)
    zc = np.geomspace(0.002, 2.4, 300)
    vu = 5 * np.log10((1 + zc) * distanza_trasversa(zc, 0, 0) * C_KMS / h0) + 25
    for o, l, col, nome, lw in ((om, 1 - om, "#fbbf24", f"our Universe: {100 * om:.0f}% matter, {100 * (1 - om):.0f}% dark energy", 3.2),
                                (1, 0, "#60a5fa", "matter only: would be decelerating", 2),
                                (0, 0, "#94a3b8", "empty: coasting", 1.5)):
        y = 5 * np.log10((1 + zc) * distanza_trasversa(zc, o, l) * C_KMS / h0) + 25 - vu
        ax.plot(zc, y, color=col, lw=lw, label=nome)
    ax.set_xscale("log")
    ax.set_ylim(0.75, -0.95)
    ax.set_xlim(0.008, 2.5)
    ax.set_xlabel("redshift z  (how much the light has been stretched)", fontsize=15)
    ax.set_ylabel("Δ distance modulus (mag)\n↓ fainter = farther", fontsize=15)
    ax.legend(loc="lower left", fontsize=14)
    ax.set_title("Distant supernovae are fainter than any decelerating universe allows", fontsize=20, color="#fde68a",
                 loc="left")


def _poster_espansione(sf, ris):
    ax = sf.add_axes([0.08, 0.17, 0.88, 0.7])
    st = ris["storia"]
    for chiave, it, en, *_, col in MODELLI:
        s = st[chiave]
        ax.plot(np.array(s["t"]) - s["oggi"], s["a"], color=col, lw=3.4 if chiave == "nostro" else 1.8,
                label=en, alpha=1 if chiave == "nostro" else 0.85)
    if "cambia" in st:
        s = st["cambia"]
        ax.plot(np.array(s["t"]) - s["oggi"], s["a"], color=s["colore"], lw=2.4, ls="--",
                label=f"evolving dark energy (w0 = {s['w0']:.2f}, wa = {s['wa']:.2f})")
    ax.axvline(0, color="#e2e8f0", lw=1, ls=":")
    ax.text(0.3, 3.55, "today", color="#e2e8f0", fontsize=13)
    tt = -ris["derivate"]["t_transizione_fa"]
    ax.axvline(tt, color="#fbbf24", lw=1, ls="--")
    ax.text(tt + 0.3, 2.3, f"acceleration starts\n{-tt:.1f} Gyr ago", color="#fbbf24", fontsize=12, ha="left", va="top")
    oggi = ris["storia"]["nostro"]["oggi"]
    ax.text(-oggi, 0.12, " Big Bang\n " + f"{oggi:.1f} Gyr ago", color="#fde68a", fontsize=11, va="bottom")
    ax.set_xlim(-15, 20)
    ax.set_ylim(0, 3.8)
    ax.set_xlabel("billion years from today", fontsize=15)
    ax.set_ylabel("size of the Universe a(t)", fontsize=15)
    ax.legend(loc="upper left", fontsize=12)
    ax.set_title("The history of cosmic expansion", fontsize=20, color="#fde68a", loc="left")


def _poster_triangolo(sf, ris, mc):
    ax = sf.add_axes([0.13, 0.12, 0.82, 0.78])
    g = ris["griglia_sn"]
    gx, gy = np.array(g["om"]), np.array(g["ol"])
    O = np.linspace(0, 1, 200)
    ax.fill_between(O, O / 2, -0.2, color="#1e3a8a", alpha=0.35, lw=0)
    ax.text(0.75, 0.2, "decelerating", color="#93c5fd", fontsize=14, rotation=17)
    ax.text(0.55, 0.62, "accelerating", color="#fde68a", fontsize=14, rotation=17)
    t, e = OMEGA_TOT_NOTE
    ax.fill_between(O, t - e - O, t + e - O, color="#a78bfa", alpha=0.35, lw=0)
    ax.plot([], [], color="#a78bfa", lw=8, alpha=0.6, label="CMB peaks (Le note del Big Bang)")
    if "griglia_desi" in ris:
        _contorni(ax, gx, gy, ris["griglia_desi"]["chi2"], "#4ade80", "DESI DR2 BAO")
    _contorni(ax, gx, gy, g["chi2"], "#f59e0b", "Pantheon+ supernovae")
    ax.plot(PUBBLICATI["om_planck"][0], 1 - PUBBLICATI["om_planck"][0], "*", color="#f0abfc", ms=18, label="Planck 2018")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.5)
    ax.set_xlabel("Ωm  matter", fontsize=15)
    ax.set_ylabel("ΩΛ  dark energy", fontsize=15)
    ax.legend(loc="upper right", fontsize=12)
    ax.set_title("Three independent probes, one Universe", fontsize=20, color="#fde68a", loc="left")


def _poster_numeri(sf, ris, mc):
    p, h, der = ris["piatto"], ris["h0"], ris["derivate"]
    voci = [
        (f"{100 * p['ol']:.0f} %", "dark energy", f"ΩΛ = {p['ol']:.3f} ± {p['om_err']:.3f} (flat ΛCDM)"),
        (f"{h['h0']:.1f}", "km/s/Mpc", f"H0 = {h['h0']:.1f} ± {h['h0_err']:.1f}  ·  Planck: 67.4 ± 0.5 (Hubble tension)"),
        (f"{der['t_transizione_fa']:.1f}", "billion years ago", f"the expansion began to accelerate (z = {der['z_transizione']:.2f})"),
        (f"{math.sqrt(max(ris['senza_lambda']['delta'], 0)):.0f} σ", "without dark energy",
         f"no universe without dark energy fits (Δχ² = {ris['senza_lambda']['delta']:.0f})"),
        (f"{ris['w']['w']:.2f}", "w of dark energy", f"± {ris['w']['w_err']:.2f}: consistent with a cosmological constant (−1)"),
    ]
    ww = ris.get("w0wa", {})
    if "Pantheon+" in ww:
        m = ww["Pantheon+"]
        altri = ", ".join(f"{k} {v['sigma']:.1f}σ" for k, v in ww.items() if k not in ("cmb", "Pantheon+"))
        voci[-1] = (f"{m['sigma']:.1f} σ", "hint of evolving dark energy",
                    f"CMB + DESI + Pantheon+: w0 = {m['w0']:.2f} ± {m['w0_err']:.2f}, wa = {m['wa']:.2f} ± {m['wa_err']:.2f}"
                    + (f"\nwith the other samples: {altri}" if altri else ""))
    for k, (gr, un, sp) in enumerate(voci):
        y = 0.93 - k * 0.178
        sf.text(0.06, y, gr, fontsize=36, weight="bold", color="#fde68a", va="top")
        sf.text(0.36, y - 0.005, un, fontsize=18, color="#f8fafc", va="top")
        sf.text(0.36, y - 0.07, sp, fontsize=12.5, color="#94a3b8", va="top")


def salva_risultati(d, ris, cartella, mc=None):
    import matplotlib
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    cartella = Path(cartella)
    cartella.mkdir(parents=True, exist_ok=True)
    file = []
    p_poster = cartella / "accelerating_universe_poster.png"
    poster(d, ris, p_poster, mc)
    file.append(p_poster)
    pdf_p = cartella / "accelerating_universe.pdf"
    righe = tabella_supernove(d, ris)
    pagine = [("hubble_diagram", lambda f: disegna_hubble(f, d, ris, righe)),
              ("omega_m_omega_lambda", lambda f: disegna_triangolo(f, d, ris, mc)),
              ("expansion_history", lambda f: disegna_espansione(f, d, ris)),
              ("dark_energy_w", lambda f: disegna_w(f, d, ris))]
    if ris.get("w0wa") or ris.get("altri"):
        pagine.append(("comparison_evolving_dark_energy", lambda f: disegna_confronto(f, d, ris)))
    if mc is not None:
        pagine.append(("mcmc", lambda f: disegna_mcmc(f, d, ris, mc)))
    with matplotlib.rc_context({"font.size": 9}):
        with PdfPages(pdf_p) as pdf:
            fig = Figure(figsize=(11.7, 8.3))
            FigureCanvasAgg(fig)
            testo = ("The accelerating Universe – results\n\n" + testo_risultati(d, ris, "en", mc) + "\n\nData:\n" +
                     "\n".join("• " + f for f in FONTI))
            fig.text(0.05, 0.95, testo, va="top", ha="left", fontsize=9.5, wrap=True)
            fig.text(0.995, 0.003, f"L'universo che accelera {VERSIONE} · {FIRMA}", ha="right", va="bottom", fontsize=6,
                     color="#6b7280")
            pdf.savefig(fig)
            for nome, funz in pagine:
                fig = Figure(figsize=(11.7, 7.6), layout="constrained")
                FigureCanvasAgg(fig)
                fig.get_layout_engine().set(rect=(0, 0.025, 1, 0.975))
                funz(fig)
                fig.text(0.995, 0.003, f"L'universo che accelera {VERSIONE} · {FIRMA}", ha="right", va="bottom",
                         fontsize=6, color="#6b7280")
                pdf.savefig(fig)
                png = cartella / f"{nome}.png"
                fig.savefig(png, dpi=150)
                file.append(png)
    file.insert(0, pdf_p)
    # tabella delle supernove
    p_csv = cartella / "pantheon_plus_supernovae.csv"
    with open(p_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["name", "z_HD", "ra_deg", "dec_deg", "mu_mag", "mu_err_mag", "mu_LCDM_fit", "mu_empty", "mu_matter_only",
                    "comoving_distance_Mpc", "lookback_time_Gyr", "peak_year", "surveys", "cepheid_host", "n_lightcurves"])
        for r in righe:
            w.writerow([r["cid"], f"{r['z']:.5f}", f"{r['ra']:.5f}", f"{r['dec']:.5f}", f"{r['mu']:.4f}", f"{r['err']:.4f}",
                        f"{r['mu_lcdm']:.4f}", f"{r['mu_vuoto']:.4f}", f"{r['mu_materia']:.4f}", f"{r['dc_mpc']:.2f}",
                        f"{r['tempo_fa']:.4f}", f"{r['anno']:.2f}", "/".join(r["sondaggi"]), int(r["cal"]), r["n_curve"]])
    file.append(p_csv)
    # parametri in JSON
    pj = cartella / "results.json"
    uscita = {k: v for k, v in ris.items() if k not in ("griglia_sn", "griglia_desi", "griglia_w", "storia")}
    uscita["piatto"] = {k: v for k, v in ris["piatto"].items() if k != "scansione"}
    uscita["altri"] = {k: {a: b for a, b in v.items() if a != "griglia"} for k, v in ris.get("altri", {}).items()}
    uscita["w0wa"] = {k: {a: b for a, b in v.items() if a != "griglia"} for k, v in ris.get("w0wa", {}).items()}
    if mc is not None:
        uscita["mcmc"] = {k: v for k, v in mc.items() if k != "catena"}
    uscita["published"] = PUBBLICATI
    pj.write_text(json.dumps(uscita, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    file.append(pj)
    return file


# ======================================================================= autotest del motore
def autotest_motore(d=None, ris=None, stampa=print):
    """Senza dati: prove di cosmologia note. Con i dati veri: confronto con i valori pubblicati."""
    prove = []

    def prova(nome, ok, nota=""):
        prove.append(ok)
        stampa(f"  {'OK  ' if ok else 'NO  '} {nome}" + (f"  – {nota}" if nota else ""))

    # Einstein-de Sitter: D_M = 2(1 - 1/sqrt(1+z)); età = 2/3 / H0
    z = np.array([0.5, 1.0, 2.0])
    dm = distanza_trasversa(z, 1.0, 0.0)
    prova("distanza universo di sola materia", np.allclose(dm, 2 * (1 - 1 / np.sqrt(1 + z)), rtol=1e-4))
    prova("distanza universo vuoto", np.allclose(distanza_trasversa(z, 0, 0), z * (2 + z) / (2 * (1 + z)), rtol=1e-4))
    e = eta_universo(1.0, 0.0, 70.0)
    prova("età universo di sola materia", abs(e - 2 / 3 * GYR / 70) < 0.01, f"{e:.3f} Gyr")
    ep = eta_universo(0.315, 0.685, 67.4)
    prova("età con i parametri di Planck", abs(ep - 13.8) < 0.1, f"{ep:.2f} Gyr (Planck 13,80)")
    s = storia(1.0, 0.0, 70.0)
    prova("a(t) di sola materia: oggi a 2/3 dell'età di Hubble", abs(s["oggi"] - 2 / 3 * GYR / 70) < 0.05,
          f"{s['oggi']:.2f} Gyr")
    sc = storia(3.0, 0.0, 70.0)
    vita = math.pi * 3.0 / (2.0 ** 1.5) * GYR / 70       # durata esatta di un universo chiuso di sola materia
    prova("universo con molta materia si richiude", sc["adot"][-1] < 0 and abs(sc["t"][-1] - vita) < 0.3,
          f"fine a {sc['t'][-1]:.1f} Gyr (esatto {vita:.1f})")
    prova("redshift di transizione (Ω_m 0,3)", abs(redshift_transizione(0.3, 0.7) - 0.671) < 0.002)
    # 1.4: energia oscura che cambia e fondo cosmico
    dmc, _ = distanze_cpl(z, [0.3], -1.0, 0.0)
    prova("w0 = −1, wa = 0 è la costante cosmologica", np.allclose(dmc[0], distanza_trasversa(z, 0.3, 0.7), rtol=2e-4))
    th = float(cmb_theta(_OM18, _H18, tabelle=_tabelle(0.02237)))
    thp = float(cmb_theta((0.02223 + 0.1199 + OMEGA_NU) / 0.6737 ** 2, 0.6737))
    prova("fondo cosmico: θ* di Planck 2018 e di Planck PR4", abs(100 * th - 1.04110) < 1e-5 and
          abs(100 * thp - 1.0411) < 0.0006, f"100 θ* = {100 * th:.5f} e {100 * thp:.5f} (1,04110)")
    s1, s2 = storia(0.3, 0.7, 70.0), storia(0.3, 0.7, 70.0, w0=-1.0 + 1e-9, wa=0.0)
    prova("a(t) con w0–wa uguale a Λ per w = −1", abs(s1["oggi"] - s2["oggi"]) < 0.01 and
          abs(s1["a"][-1] - s2["a"][-1]) / s1["a"][-1] < 1e-3)
    prova("Δχ² → sigma come DESI (10,7 → 2,8σ)", abs(sigma_da_dchi2(10.7) - 2.8) < 0.05)
    if d is not None and ris is not None:
        p = ris["piatto"]
        prova("Ω_m universo piatto come Brout 2022", abs(p["om"] - 0.334) < 0.01, f"{p['om']:.3f} ± {p['om_err']:.3f}")
        prova("H0 con le Cefeidi come Brout 2022", abs(ris["h0"]["h0"] - 73.5) < 0.6,
              f"{ris['h0']['h0']:.2f} ± {ris['h0']['h0_err']:.2f}")
        prova("w come Brout 2022", abs(ris["w"]["w"] - (-0.90)) < 0.07, f"{ris['w']['w']:.2f} ± {ris['w']['w_err']:.2f}")
        prova("universo senza energia oscura escluso (> 5 σ)", ris["senza_lambda"]["delta"] > 25,
              f"Δχ² = {ris['senza_lambda']['delta']:.0f}")
        prova("accelerazione oggi", ris["derivate"]["q0"] < -0.3, f"q0 = {ris['derivate']['q0']:.2f}")
        if "desi_piatto" in ris:
            prova("DESI DR2 Ω_m piatto (pubblicato 0,2975 ± 0,0086)", abs(ris["desi_piatto"]["om"] - 0.2975) < 0.02,
                  f"{ris['desi_piatto']['om']:.3f} ± {ris['desi_piatto']['om_err']:.3f}")
        for nome, chiave in (("Union3", "om_union3"), ("DES-Dovekie", "om_dovekie")):
            a = ris.get("altri", {}).get(nome)
            if a:
                pub = PUBBLICATI[chiave]
                prova(f"{nome}: Ω_m piatto (pubblicato {pub[0]:.3f})".replace(".", ","), abs(a["om"] - pub[0]) < 0.01,
                      f"{a['om']:.3f} ± {a['om_err']:.3f}")
        for nome, m in ris.get("w0wa", {}).items():
            pub = PUBBLICATI.get(f"w0wa_{nome}")
            if not pub:
                continue
            tol = 0.5 * pub[0][1] if nome != "cmb" else 0.15
            ok = abs(m["w0"] - pub[0][0]) < max(tol, 0.03) and abs(m["wa"] - pub[1][0]) < max(0.6 * pub[1][1], 0.1)
            prova(f"w0–wa {('CMB + DESI' if nome == 'cmb' else 'CMB + DESI + ' + nome)} come la letteratura", ok,
                  f"w0 {m['w0']:.2f} (pubbl. {pub[0][0]:.2f}), wa {m['wa']:.2f} (pubbl. {pub[1][0]:.2f})")
    return sum(prove), len(prove)


# ======================================================================= video MP4 (1.3)
TESTI_VIDEO = {
    "it": {"titolo": "L'universo che accelera", "nostro": "Il nostro universo (misurato con 1550 supernove)",
           "confronto": "Solo materia, con la stessa espansione di oggi", "anni": "miliardi di anni dal Big Bang",
           "oggi": "OGGI", "fa": "{x} miliardi di anni fa", "fra": "fra {x} miliardi di anni",
           "bigbang": "Il Big Bang: gas caldissimo, ancora niente galassie",
           "spiega": "Le galassie non si muovono: è lo spazio tra loro che cresce. Stessa espansione di oggi, due storie diverse.",
           "frena": "Frena: la gravità della materia rallenta l'espansione",
           "accelera": "Accelera: vince l'energia oscura",
           "crunch": "Big Crunch",
           "grafico": "Grandezza dell'universo a(t)", "asse": "miliardi di anni dal Big Bang",
           "vuoto": "Il futuro: le altre galassie spariscono oltre l'orizzonte",
           "fine1": "{ol} % energia oscura · H₀ = {h0} km/s/Mpc",
           "fine2": "l'espansione accelera da {tt} miliardi di anni",
           "firma": "L'universo che accelera {v} · © 2026 Edoardo Battistel · dati: Pantheon+ (Scolnic+2022, Brout+2022)",
           "f_titolo": "Due futuri", "f_lcdm": "Costante cosmologica", "f_cambia": "Energia oscura che cambia",
           "f_spiega": "Ammassi di galassie nelle distanze di oggi. Anello azzurro: un messaggio di luce partito oggi da noi.",
           "f_mess": "messaggio: {x} miliardi di anni luce", "f_oriz": "orizzonte: {x} miliardi di anni luce",
           "f_nessun": "nessun orizzonte: prima o poi le raggiunge tutte",
           "f_fra": "fra {x} miliardi di anni", "f_asse": "miliardi di anni da oggi", "f_graf": "Grandezza a(t), oggi = 1",
           "f_fine": "con l'energia oscura che cambia l'accelerazione finisce fra {x} miliardi di anni",
           "f_nota": "se la tendenza di fondo cosmico + DESI + supernove continuasse ({s} σ): un'estrapolazione"},
    "en": {"titolo": "The accelerating Universe", "nostro": "Our Universe (measured with 1550 supernovae)",
           "confronto": "Matter only, with today's expansion rate", "anni": "billion years after the Big Bang",
           "oggi": "TODAY", "fa": "{x} billion years ago", "fra": "{x} billion years from now",
           "bigbang": "The Big Bang: hot dense gas, no galaxies yet",
           "spiega": "Galaxies do not move through space: the space between them grows. Same expansion today, two different histories.",
           "frena": "Braking: the gravity of matter slows the expansion",
           "accelera": "Accelerating: dark energy takes over",
           "crunch": "Big Crunch",
           "grafico": "Size of the Universe a(t)", "asse": "billion years after the Big Bang",
           "vuoto": "The future: other galaxies vanish beyond the horizon",
           "fine1": "{ol}% dark energy · H0 = {h0} km/s/Mpc",
           "fine2": "the expansion has been accelerating for {tt} billion years",
           "firma": "L'universo che accelera {v} · © 2026 Edoardo Battistel · data: Pantheon+ (Scolnic+2022, Brout+2022)",
           "f_titolo": "Two possible futures", "f_lcdm": "Cosmological constant", "f_cambia": "Evolving dark energy",
           "f_spiega": "Galaxy clusters at today's distances. Blue ring: a light signal we send today.",
           "f_mess": "signal: {x} billion light years", "f_oriz": "horizon: {x} billion light years",
           "f_nessun": "no horizon: the signal eventually reaches them all",
           "f_fra": "{x} billion years from now", "f_asse": "billion years from today", "f_graf": "Size a(t), today = 1",
           "f_fine": "with evolving dark energy the acceleration ends in {x} billion years",
           "f_nota": "if the trend of CMB + DESI + supernovae continued ({s} σ): an extrapolation"},
}


def _sprite_galassie(n=6, lato=64, seme=5):
    """Piccole immagini RGBA di galassie (spirali ed ellittiche) disegnate con numpy."""
    rng = np.random.default_rng(seme)
    y, x = np.mgrid[-1:1:lato * 1j, -1:1:lato * 1j]
    out = []
    for k in range(n):
        ang = rng.uniform(0, np.pi)
        inc = rng.uniform(0.35, 1.0)
        xr = x * np.cos(ang) + y * np.sin(ang)
        yr = (-x * np.sin(ang) + y * np.cos(ang)) / inc
        r = np.hypot(xr, yr)
        th = np.arctan2(yr, xr)
        ellittica = k % 3 == 2
        nucleo = np.exp(-(r / 0.12) ** 2)
        if ellittica:
            disco = np.exp(-(r / 0.45) ** 1.2)
            col = np.array([1.0, 0.82, 0.62])
        else:
            bracci = 0.5 + 0.5 * np.cos(2 * (th - 2.6 * np.log(r + 0.05)))
            disco = np.exp(-(r / 0.55) ** 1.5) * (0.35 + 0.65 * bracci ** 3)
            col = np.array([0.72, 0.8, 1.0])
        lum = np.clip(nucleo * 1.2 + disco, 0, 1)
        rgba = np.zeros((lato, lato, 4))
        rgba[..., :3] = col * (1 - nucleo[..., None]) + np.array([1, 0.95, 0.85]) * nucleo[..., None]
        rgba[..., 3] = np.clip(lum * 1.3, 0, 1) * (r < 1.0)
        out.append(rgba)
    return out


def _fotogrammi_futuri(fut, T, n, W, H, lingua, scrivi, fermo=None):
    """1.5: ultimo capitolo del video, «Due futuri» (da oggi a +100 miliardi di anni)."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.patches import Circle
    dpi = 100
    fig = Figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor=NERO)
    FigureCanvasAgg(fig)
    fmt = (lambda x, c=1: f"{x:.{c}f}".replace(".", ",")) if lingua == "it" else (lambda x, c=1: f"{x:.{c}f}")
    rng = np.random.default_rng(777)
    R = 6.5
    r = R * np.sqrt(rng.random(1500)) * 1.05
    th = rng.random(1500) * 2 * np.pi
    x, y = r * np.cos(th), r * np.sin(th)
    taglia = 4 + 14 * rng.random(1500) ** 2
    dist = np.hypot(x, y)
    hq = 0.285 * W / H
    tt = np.asarray(fut["t"])
    pannelli = []
    for i, (k, col, nome) in enumerate((("lcdm", "#fbbf24", T["f_lcdm"]), ("cambia", "#c084fc", T["f_cambia"]))):
        ax = fig.add_axes([0.03 + 0.305 * i, 0.13, 0.285, hq], facecolor="#03050f")
        ax.set_xlim(-R, R)
        ax.set_ylim(-R, R)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(col)
            sp.set_linewidth(2.5)
        ax.set_title(nome, color=col, fontsize=17, loc="left", pad=10)
        punti = ax.scatter(x, y, s=taglia, c=np.zeros((1500, 4)), linewidths=0)
        anello = Circle((0, 0), 0.01, fill=False, color="#7dd3fc", lw=2.5)
        ax.add_patch(anello)
        oriz = Circle((0, 0), 0.01, fill=False, color="#fbbf24", lw=2.5, ls="--") if k == "lcdm" else None
        if oriz is not None:
            ax.add_patch(oriz)
        ax.scatter([0], [0], s=160, c="#fff7e6", edgecolors="none", zorder=5)
        t1 = ax.text(0.03, 0.09, "", transform=ax.transAxes, color="#7dd3fc", fontsize=13,
                     bbox=dict(facecolor="#03050f", alpha=0.8, edgecolor="none"))
        t2 = ax.text(0.03, 0.03, "" if k == "lcdm" else T["f_nessun"], transform=ax.transAxes,
                     color="#fbbf24" if k == "lcdm" else "#d8b4fe", fontsize=13,
                     bbox=dict(facecolor="#03050f", alpha=0.8, edgecolor="none"))
        pannelli.append((k, punti, anello, oriz, t1, t2))
    ag = fig.add_axes([0.675, 0.19, 0.3, hq - 0.06], facecolor="#0b1226")
    for sp in ag.spines.values():
        sp.set_color("#475569")
    ag.tick_params(colors="#cbd5e1", labelsize=12)
    ag.set_yscale("log")
    ag.set_xlim(0, tt[-1])
    ag.set_ylim(0.8, 700)
    ag.set_yticks([1, 10, 100])
    ag.set_yticklabels(["1", "10", "100"])
    ag.minorticks_off()
    ag.set_xlabel(T["f_asse"], color="#cbd5e1", fontsize=13)
    ag.set_title(T["f_graf"], color="#e2e8f0", fontsize=16, loc="left")
    curve = {}
    for k, col, ls in (("lcdm", "#fbbf24", "-"), ("cambia", "#c084fc", "--")):
        a = np.asarray(fut[k]["a"])
        ag.plot(tt, a, color=col, lw=1, alpha=0.25, ls=ls)
        curve[k] = (ag.plot([], [], color=col, lw=3, ls=ls)[0], ag.plot([], [], "o", color=col, ms=9)[0], a)
    cursore = ag.axvline(0, color="#fde68a", lw=1.2, alpha=0.8)
    fig.text(0.03, 0.93, T["f_titolo"], color="#fde68a", fontsize=40, weight="bold", va="center")
    orologio = fig.text(0.97, 0.935, "", color="#fde68a", fontsize=40, weight="bold", ha="right", va="center")
    fig.text(0.03, 0.82, T["f_spiega"], color="#94a3b8", fontsize=18, va="center")
    fa = fut["cambia"].get("fine_acc")
    fine = fig.text(0.5, 0.075, "", color="#d8b4fe", fontsize=22, ha="center", va="center", weight="bold")
    fig.text(0.5, 0.038, T["f_nota"].format(s=fmt(fut["sigma"])), color="#94a3b8", fontsize=15, ha="center", va="center")
    fig.text(0.985, 0.006, T["firma"].format(v=VERSIONE), color="#64748b", fontsize=10, ha="right", va="bottom")
    tmax = tt[-1]
    for i in range(n):
        if fermo is not None and fermo.is_set():
            raise RuntimeError("video interrotto")
        t = tmax * min(1.0, i / max(n * 0.85 - 1, 1))        # l'ultimo 15 % resta fermo sul futuro lontano
        for k, punti, anello, oriz, t1, t2 in pannelli:
            m = fut[k]
            luce = float(np.interp(t, tt, m["luce"]))
            col = np.tile(np.array([1.0, 0.925, 0.78, 0.75]), (1500, 1))
            presa = dist <= luce
            col[presa] = (0.63, 0.9, 1.0, 0.95)
            anello.set_radius(max(luce, 0.01))
            t1.set_text(T["f_mess"].format(x=fmt(luce * 3.2616)))
            if oriz is not None:
                o = float(np.interp(t, tt, m["orizzonte"]))
                fuori = dist > o
                col[fuori & ~presa] = (0.59, 0.27, 0.24, 0.3)
                col[fuori & presa] = (0.35, 0.59, 0.73, 0.4)
                oriz.set_radius(max(o, 0.02))
                t2.set_text(T["f_oriz"].format(x=fmt(o * 3.2616)))
            punti.set_facecolors(col)
        for k, (lin, pto, a) in curve.items():
            msk = tt <= t
            lin.set_data(tt[msk], a[msk])
            pto.set_data([t], [float(np.interp(t, tt, a))])
        cursore.set_xdata([t, t])
        orologio.set_text(T["oggi"] if t < 0.1 else T["f_fra"].format(x=fmt(t, 0 if t >= 10 else 1)))
        fine.set_text(T["f_fine"].format(x=fmt(fa, 0)) if fa and t >= fa else "")
        fig.canvas.draw()
        scrivi(np.asarray(fig.canvas.buffer_rgba()).tobytes())


def _suono_futuri(fut, durata, frequenza=44100):
    """Due toni: la velocità di espansione con Λ (sale sempre) e con l'energia oscura che cambia (poi scende)."""
    n = int(durata * frequenza)
    tt = np.asarray(fut["t"])
    t = tt[-1] * np.minimum(1.0, np.arange(n) / max(n * 0.85 - 1, 1))
    seg = np.zeros(n)
    for k, peso in (("lcdm", 0.5), ("cambia", 0.5)):
        v = np.interp(t, tt, fut[k]["adot"])
        f = np.clip(330 * np.exp(0.8 * np.log(np.clip(v, 0.05, 50))), 80, 1600) * (1.0 if k == "lcdm" else 1.5)
        fase = 2 * np.pi * np.cumsum(f) / frequenza
        seg += peso * (0.55 * np.sin(fase) + 0.15 * np.sin(2 * fase))
    inv = np.minimum(1, np.minimum(np.arange(n), n - np.arange(n)) / (0.4 * frequenza))
    seg *= inv
    return seg / max(1e-9, np.abs(seg).max()) * 0.8


def video(ris, percorso, secondi=60, fps=30, lingua="it", avvisa=print, fermo=None, env=None, con_suono=True):
    """Video MP4 «dal Big Bang al futuro»: a sinistra la finestra di galassie del nostro universo, al centro
    quella di un universo di sola materia, a destra il grafico a(t); orologio, fasi e suono dell'espansione.
    Serve ffmpeg (lanciato con l'ambiente esterno `env`, per l'eseguibile PyInstaller)."""
    import subprocess
    import tempfile
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    T = TESTI_VIDEO.get(lingua, TESTI_VIDEO["it"])
    ffmpeg = shutil.which("ffmpeg")
    if not ffmpeg:
        raise RuntimeError("ffmpeg non trovato: installalo con «sudo apt install ffmpeg»")
    percorso = Path(percorso)
    percorso.parent.mkdir(parents=True, exist_ok=True)
    st = ris["storia"]
    nostro, mat = st["nostro"], st["materia"]
    oggi = nostro["oggi"]
    t_max = oggi + 20.0
    n = int(round(secondi * fps))
    W, H, dpi = 1920, 1080, 100
    fig = Figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor=NERO)
    FigureCanvasAgg(fig)
    # finestre delle galassie
    hq = 0.285 * W / H                         # cornici quadrate in pixel
    ass = [fig.add_axes([0.03, 0.13, 0.285, hq]), fig.add_axes([0.335, 0.13, 0.285, hq])]
    def _caso(i, j, k):                        # numero «casuale» fisso per ogni posto del reticolo (infinito)
        v = np.sin(i * 12.9898 + j * 78.233 + k * 37.719) * 43758.5453
        return v - np.floor(v)
    sprite = _sprite_galassie(lato=96)
    SCALE = (0.75, 0.9, 1.05, 1.2)
    LP = int(0.285 * W) - 6                    # pixel del quadro di ogni finestra (incollato nel fotogramma)
    lato = 0.42                                # lato di una galassia (unità della finestra, che è larga 5,5)
    from PIL import Image as _Img
    piccoli = {}                               # (tipo, scala) -> immagine alla misura fissa (le galassie non si espandono)
    for ti in range(len(sprite)):
        for si, sc in enumerate(SCALE):
            q = max(6, int(round(lato * sc / 5.5 * LP)))
            im = _Img.fromarray((sprite[ti] * 255).astype(np.uint8), "RGBA").resize((q, q), _Img.LANCZOS)
            piccoli[ti, si] = np.asarray(im).astype(np.float32) / 255
    immagini = []
    for ax, s, nome, col in ((ass[0], nostro, T["nostro"], s_col := "#fbbf24"), (ass[1], mat, T["confronto"], "#60a5fa")):
        ax.set_xlim(-2.75, 2.75)
        ax.set_ylim(-2.75, 2.75)
        ax.set_facecolor("#03050f")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(col)
            sp.set_linewidth(2.5)
        ax.set_title(nome, color=col, fontsize=17, loc="left", pad=10)
        yy, xx = np.mgrid[-1:1:LP * 1j, -1:1:LP * 1j]
        immagini.append((ax, s, None, None, np.hypot(xx, yy)))
    # grafico a(t)
    ag = fig.add_axes([0.675, 0.19, 0.3, hq - 0.06], facecolor="#0b1226")
    for sp in ag.spines.values():
        sp.set_color("#475569")
    ag.tick_params(colors="#cbd5e1", labelsize=12)
    ag.set_xlim(0, t_max)
    ag.set_ylim(0, 4)
    ag.set_xlabel(T["asse"], color="#cbd5e1", fontsize=13)
    ag.set_title(T["grafico"], color="#e2e8f0", fontsize=16, loc="left")
    ag.axvline(oggi, color="#e2e8f0", ls=":", lw=1)
    ag.text(oggi + 0.3, 3.75, T["oggi"].lower(), color="#e2e8f0", fontsize=12)
    linee = {}
    for chiave, col, lw in (("materia", "#60a5fa", 2.2), ("nostro", "#fbbf24", 3.2)):
        s = st[chiave]
        tt, aa = np.array(s["t"]), np.array(s["a"])
        m = tt <= t_max
        ag.plot(tt[m], np.minimum(aa[m], 4.2), color=col, lw=1, alpha=0.25)
        linee[chiave] = (ag.plot([], [], color=col, lw=lw)[0], ag.plot([], [], "o", color=col, ms=9)[0], tt[m], aa[m])
    cursore = ag.axvline(0, color="#fde68a", lw=1.2, alpha=0.8)
    # testi
    fig.text(0.03, 0.93, T["titolo"], color="#fde68a", fontsize=40, weight="bold", va="center")
    orologio = fig.text(0.97, 0.935, "", color="#fde68a", fontsize=40, weight="bold", ha="right", va="center")
    sotto = fig.text(0.97, 0.865, "", color="#cbd5e1", fontsize=18, ha="right", va="center")
    fase = fig.text(0.03, 0.82, "", color="#93c5fd", fontsize=24, va="center")
    fig.text(0.03, 0.745, T["spiega"], color="#94a3b8", fontsize=17, va="center")
    fine1 = fig.text(0.5, 0.075, "", color="#fde68a", fontsize=24, ha="center", va="center", weight="bold")
    fine2 = fig.text(0.5, 0.038, "", color="#cbd5e1", fontsize=16, ha="center", va="center")
    fig.text(0.985, 0.006, T["firma"].format(v=VERSIONE), color="#64748b", fontsize=10, ha="right", va="bottom")
    der, p, h = ris["derivate"], ris["piatto"], ris["h0"]
    fmt = (lambda x: f"{x:.1f}".replace(".", ",")) if lingua == "it" else (lambda x: f"{x:.1f}")
    # suono (stessa linea del tempo del video)
    tmp = Path(tempfile.mkdtemp(prefix="eo_video_"))
    wav = None
    fut = dati_futuri(ris)
    secondi_f = secondi / 3 if fut else 0          # 1.5: capitolo «Due futuri» alla fine
    n_f = int(round(secondi_f * fps))
    if con_suono:
        info = suono_espansione(ris, tmp, durata=secondi, t_max=t_max)
        wav = tmp / info["wav"]
        if n_f:
            with wave.open(str(wav), "rb") as wv:
                prima = np.frombuffer(wv.readframes(wv.getnframes()), "<i2").astype(float) / 32767
            tutto = np.concatenate([prima, _suono_futuri(fut, n_f / fps)])
            with wave.open(str(wav), "wb") as wv:
                wv.setnchannels(1)
                wv.setsampwidth(2)
                wv.setframerate(44100)
                wv.writeframes((tutto * 32767).astype("<i2").tobytes())
    muto = tmp / "muto.mp4"
    cmd = [ffmpeg, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", f"{W}x{H}", "-r", str(fps),
           "-i", "-", "-c:v", "libx264", "-preset", "veryfast", "-crf", "20", "-pix_fmt", "yuv420p", str(muto)]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    t0 = time.time()
    # dove incollare i quadri delle finestre (pixel del fotogramma) e la scritta «Big Crunch» già pronta
    fig.canvas.draw()
    posti = []
    for ax in ass:
        bb = ax.get_window_extent()
        cx_, cy_ = (bb.x0 + bb.x1) / 2, H - (bb.y0 + bb.y1) / 2
        posti.append((int(round(cy_ - LP / 2)), int(round(cx_ - LP / 2))))
    from PIL import ImageDraw as _Draw, ImageFont as _Font
    crunch_img = _Img.new("RGBA", (LP, LP), (0, 0, 0, 0))
    try:
        from matplotlib import font_manager as _fm
        _f = _Font.truetype(_fm.findfont(_fm.FontProperties(weight="bold")), int(LP / 9))
    except Exception:  # noqa: BLE001
        _f = _Font.load_default()
    _Draw.Draw(crunch_img).text((LP / 2, LP / 2), T["crunch"], fill=(255, 247, 237, 255), font=_f, anchor="mm")
    crunch_arr = np.asarray(crunch_img).astype(np.float32) / 255
    try:
        for k in range(n):
            if fermo is not None and fermo.is_set():
                raise RuntimeError("video interrotto")
            t = t_max * k / max(n - 1, 1)
            quadri = []
            for ax, s, _q, _t, rr in immagini:
                crunch = s["richiude"] and t > s["fine"]
                a = float(np.interp(t, s["t"], s["a"])) if t <= s["fine"] else (0.0 if s["richiude"] else s["a"][-1])
                calore = 1.0 if crunch else max(0.0, 1 - a / 0.12)
                img = np.zeros((LP, LP, 3), np.float32)
                img[...] = (0.012, 0.02, 0.06)
                if calore > 0:
                    g = (np.exp(-(rr / (0.9 + 0.3 * calore)) ** 2) * calore)[..., None]
                    img = img * (1 - g) + np.array([1.0, 0.75 + 0.2 * calore, 0.45 * calore + 0.2], np.float32) * g
                vis = min(1.0, max(0.0, (t - 0.4) / 1.2))
                if vis > 0:
                    m_ = int(np.ceil((2.75 + 0.6) / max(a, 0.1)))
                    gi, gj = np.meshgrid(np.arange(-m_, m_ + 1), np.arange(-m_, m_ + 1))
                    gi, gj = gi.ravel().astype(float), gj.ravel().astype(float)
                    px = gi + (_caso(gi, gj, 1) - 0.5) * 0.55
                    py = gj + (_caso(gi, gj, 2) - 0.5) * 0.55
                    tipo = (_caso(gi, gj, 3) * len(sprite)).astype(int)
                    scala = (_caso(gi, gj, 4) * len(SCALE)).astype(int)
                    cx = (px * a / 5.5 + 0.5) * LP
                    cy = (0.5 - py * a / 5.5) * LP
                    for i in np.nonzero((cx > -40) & (cx < LP + 40) & (cy > -40) & (cy < LP + 40))[0]:
                        sp = piccoli[tipo[i], scala[i]]
                        q = sp.shape[0]
                        x0, y0 = int(cx[i] - q / 2), int(cy[i] - q / 2)
                        xa, ya, xb, yb = max(x0, 0), max(y0, 0), min(x0 + q, LP), min(y0 + q, LP)
                        if xa >= xb or ya >= yb:
                            continue
                        pz = sp[ya - y0:yb - y0, xa - x0:xb - x0]
                        al = pz[..., 3:4] * vis
                        img[ya:yb, xa:xb] = img[ya:yb, xa:xb] * (1 - al) + pz[..., :3] * al
                if crunch:
                    al = crunch_arr[..., 3:4]
                    img = img * (1 - al) + crunch_arr[..., :3] * al
                quadri.append(np.clip(img, 0, 1))
            for chiave, (lin, pto, tt, aa) in linee.items():
                m = tt <= t
                lin.set_data(tt[m], np.minimum(aa[m], 4.2))
                fin = st[chiave]["fine"]
                if t <= fin and m.any():
                    pto.set_data([t], [min(float(np.interp(t, tt, aa)), 4.2)])
                else:
                    pto.set_data([], [])
            cursore.set_xdata([t, t])
            orologio.set_text(f"{fmt(t)}")
            if abs(t - oggi) < 0.35:
                sotto.set_text(f"{T['anni']} · {T['oggi']}")
            elif t < oggi:
                sotto.set_text(f"{T['anni']} · " + T["fa"].format(x=fmt(oggi - t)))
            else:
                sotto.set_text(f"{T['anni']} · " + T["fra"].format(x=fmt(t - oggi)))
            v = float(np.interp(t, nostro["t"], nostro["adot"]))
            v2 = float(np.interp(t + 0.3, nostro["t"], nostro["adot"]))
            if t < 0.5:
                fase.set_text(T["bigbang"])
                fase.set_color("#fde68a")
            elif v2 < v:
                fase.set_text(T["frena"])
                fase.set_color("#93c5fd")
            elif t < oggi + 8:
                fase.set_text(T["accelera"])
                fase.set_color("#fbbf24")
            else:
                fase.set_text(T["vuoto"])
                fase.set_color("#fbbf24")
            if t > oggi:
                fine1.set_text(T["fine1"].format(ol=f"{100 * p['ol']:.0f}", h0=fmt(h["h0"])))
                fine2.set_text(T["fine2"].format(tt=fmt(der["t_transizione_fa"])))
            else:
                fine1.set_text("")
                fine2.set_text("")
            fig.canvas.draw()
            fot = np.asarray(fig.canvas.buffer_rgba()).copy()
            for (r0, c0), q in zip(posti, quadri):
                fot[r0:r0 + LP, c0:c0 + LP, :3] = (q * 255).astype(np.uint8)
            proc.stdin.write(fot.tobytes())
            if k % (fps * 5) == 0 and k:
                resto = (time.time() - t0) / k * (n - k)
                avvisa(f"video: {k}/{n + n_f} fotogrammi ({resto + n_f * (time.time() - t0) / k:.0f} s alla fine)")
        if n_f:
            avvisa("video: capitolo «Due futuri»…")
            _fotogrammi_futuri(fut, T, n_f, W, H, lingua, proc.stdin.write, fermo)
        proc.stdin.close()
        if proc.wait() != 0:
            raise RuntimeError("ffmpeg: " + proc.stderr.read().decode("utf-8", "replace")[-500:])
    except BaseException:
        try:
            proc.kill()
        except Exception:  # noqa: BLE001
            pass
        raise
    if wav is not None:
        r = subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-i", str(muto), "-i", str(wav), "-c:v", "copy",
                            "-c:a", "aac", "-b:a", "160k", "-shortest", str(percorso)], capture_output=True, env=env)
        if r.returncode != 0:
            raise RuntimeError("ffmpeg (audio): " + r.stderr.decode("utf-8", "replace")[-500:])
    else:
        shutil.move(str(muto), str(percorso))
    shutil.rmtree(tmp, ignore_errors=True)
    avvisa(f"video pronto: {percorso.name} ({percorso.stat().st_size / 1e6:.1f} MB, {time.time() - t0:.0f} s)")
    return percorso


# ======================================================================= sfondo animato (1.3)
def esporta_sfondo(d, ris, cartella, sorgente_html, avvisa=print):
    """Un unico file HTML (dati compresi) in modo «sfondo» per Lively Wallpaper (Windows) o Hidamari (Ubuntu)."""
    cartella = Path(cartella)
    cartella.mkdir(parents=True, exist_ok=True)
    js, _ = esporta_pagina(d, ris, cartella, avvisa)
    html = Path(sorgente_html).read_text(encoding="utf-8")
    dati = js.read_text(encoding="utf-8")
    segnaposto = '<script src="dati_universo.js"></script>'
    if segnaposto not in html:
        raise ValueError("pagina senza il riferimento a dati_universo.js")
    html = html.replace(segnaposto, '<script>window.MODO_FORZATO = "sfondo";</script>\n<script>\n' + dati + "</script>")
    p = cartella / "universo_sfondo.html"
    p.write_text(html, encoding="utf-8")
    js.unlink()
    avvisa(f"sfondo animato: {p} ({p.stat().st_size // 1024} kB)")
    return p
