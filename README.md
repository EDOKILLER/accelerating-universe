# The Accelerating Universe (L'universo che accelera)

Rediscover the 2011 Nobel Prize result with real data: the most distant type Ia supernovae are fainter than any decelerating universe allows, so **the expansion of the Universe is speeding up**. The program uses the 1550 supernovae of the **Pantheon+** compilation with their full statistical + systematic covariance matrix, and turns them into something to look at and listen to. Since 1.4 it also compares them with **Union3** and **DES-Dovekie** and asks, with DESI DR2 BAO and the Planck CMB, whether **dark energy is changing**. It offers a 3D journey through the supernovae, an animation of the expanding Universe, a sonification of the expansion speed and a poster.

© 2026 Edoardo Battistel · BSD 3-Clause licence · interface in Italian, scientific results in English.

![Journey through the supernovae](docs/img/journey.png)

## What it does

**The journey through the supernovae** (WebGL page, no libraries)
- 1543 supernovae (duplicate light curves merged with their covariance) at their true sky position and comoving distance, coloured from blue (nearby) to red (light emitted almost 10 billion years ago).
- Start from a procedural Milky Way (correctly oriented with the galactic pole and centre, Earth at 8.2 kpc from the centre) and fly outward: going far is going back in time. A golden "time shell" lights up each supernova as it reaches it; rings mark "1, 2, 3… billion years ago"; a clock shows how far back you are.
- A small Hubble diagram (distance modulus relative to an empty universe) shows how much fainter the supernovae are than in a matter-only universe.
- Click a supernova for its card: redshift, light-travel time, distance today, peak year, surveys, host stellar mass, how much fainter it is than in a matter-only universe, and an image of the field from the DESI Legacy Surveys DR10 (DSS2 from SkyView as a fallback; needs a network connection).

![The Milky Way at the start of the journey](docs/img/milky_way.png)

**The expanding Universe** (same page)
- Two windows full of galaxies move apart following a(t) from the Big Bang to 30 billion years in the future: our measured Universe next to a "wrong" one (matter only, lots of matter that recollapses into a Big Crunch, or an empty universe).
- The a(t) chart of all models with their age today, "braking / accelerating" phases, a ruler between two galaxies, H0 from the supernovae or from Planck, and a WebAudio tone that follows the expansion speed.

![The expanding Universe](docs/img/expanding_universe.png)

**The calculations** (Tk control window built with [tk-common-widgets](https://github.com/EDOKILLER/tk-common-widgets))
- Flat ΛCDM, free Ωm–ΩΛ, flat wCDM, H0 with the Cepheid hosts, DESI DR2 BAO on the same grid, a numpy Metropolis MCMC, deceleration parameter, start of the acceleration, age of the Universe, a(t) by integrating the Friedmann equation.
- Tabs: Hubble diagram, Ωm–ΩΛ triangle, expansion history, w, MCMC, results (with notes on the discovery, the data, the methods and the Hubble tension).
- "Listen to the expansion": a 42 s WAV where the pitch follows the expansion speed (it falls while matter brakes, then rises when dark energy takes over).
- An A2 poster in English (4680 × 3300 px), a PDF with all plots, a CSV of the supernovae and a JSON of the results.

**Video and animated wallpaper** (new in 1.3)
- "Crea il video (MP4)": 60 seconds in 1920 × 1080, from the Big Bang to 20 billion years in the future: our Universe next to a matter-only one, the a(t) chart, a clock, the braking/accelerating phases and the sound of the expansion; Italian or English.
- "Sfondo animato…": a single self-contained HTML file that alternates the journey and the expanding Universe without panels, for Hidamari (Ubuntu) or Lively Wallpaper (Windows).

![A frame of the video](docs/img/video_frame.png)

**Is dark energy changing?** (new in 1.4)
- Two more supernova samples, downloaded from [CobayaSampler/sn_data](https://github.com/CobayaSampler/sn_data): Union3 (Rubin et al. 2023, 22 binned points) and DES-Dovekie (Popovic et al. 2025, 1820 recalibrated supernovae). Each is fitted like Pantheon+ (flat ΛCDM, free Ωm–ΩΛ, wCDM); their regions overlap in the triangle.
- Evolving dark energy w(a) = w0 + wa (1 − a): a 31 × 33 grid in w0–wa, with Ωm and H0 optimised at each point, for CMB + DESI alone and with each supernova sample. The CMB enters through the compressed likelihood used by DESI DR2 (θ*, ω_b, ω_bc from Planck PR4, Appendix A of DESI DR2 Results II, after Lemos & Lewis 2023; in 1.4 the Planck 2018 distance priors R and l_A); the BAO use the DESI fitting formula for the sound horizon r_d.
- "Two possible futures": the same past, but with the best-fit evolving dark energy the acceleration would end in about 11 billion years (if the trend continued unchanged), while with a cosmological constant it goes on forever.
- New "Confronto" tab, a new page in the PDF, a new number on the poster, and in the expanding-Universe animation a new comparison, "evolving dark energy" (violet).

![Three samples, w0–wa and two futures](docs/img/evolving_dark_energy.png)

![The expanding Universe with evolving dark energy](docs/img/two_futures_page.png)

**Two possible futures** (new in 1.5)
- A third section of the page (key 3, or `universo.html?sezione=futuri`): the same patch of the Universe twice, galaxy clusters at today's (comoving) distances and us at the centre. A light signal leaves us today (blue ring).
- With a cosmological constant the signal never gets beyond 15.4 billion light years, and the event horizon (dashed gold circle) shrinks until almost every galaxy is cut off for ever. With the best-fit evolving dark energy (CMB + DESI + Pantheon+) the acceleration ends in about 11 billion years, there is no event horizon, and the signal eventually reaches every galaxy. A log-scale a(t) chart runs to 100 billion years from now (×500 against ×6).
- The video ends with the same chapter (one third longer, with two tones: the Λ one rises, the other one falls), and the animated wallpaper shows it too.

![Two possible futures](docs/img/two_futures.png)

![Poster](docs/img/poster.png)

## Tested on real data

All numbers below come from this program with the full Pantheon+ STAT+SYS covariance (1590 light curves with z > 0.01 for cosmology; 77 Cepheid-host light curves for H0). The self-test checks them against the published values.

| Quantity | This program | Published |
|---|---|---|
| Ωm, flat ΛCDM, SNe only | 0.332 ± 0.018 | 0.334 ± 0.018 (Brout et al. 2022) |
| H0 with SH0ES Cepheid hosts | 73.5 ± 1.0 km/s/Mpc | 73.5 ± 1.1 (Brout et al. 2022) |
| w, flat wCDM, SNe only | −0.91 ± 0.15 | −0.90 ± 0.14 (Brout et al. 2022) |
| Ωm, flat ΛCDM, DESI DR2 BAO only | 0.298 ± 0.008 | 0.2975 ± 0.0086 (DESI Collaboration 2025) |
| Ωm, flat ΛCDM, Union3 | 0.356 ± 0.027 | 0.356 (Rubin et al. 2023) |
| Ωm, flat ΛCDM, DES-Dovekie | 0.331 ± 0.015 | 0.330 ± 0.015 (Popovic et al. 2025) |
| w0, wa: CMB + DESI | −0.43 ± 0.22, −1.70 ± 0.65 | −0.42 ± 0.21, −1.75 ± 0.58 (DESI 2025) |
| w0, wa: CMB + DESI + Pantheon+ | −0.85 ± 0.06, −0.55 ± 0.22 | −0.838 ± 0.055, −0.62 (DESI 2025) |
| w0, wa: CMB + DESI + Union3 | −0.68 ± 0.09, −1.03 ± 0.31 | −0.667 ± 0.088, −1.09 (DESI 2025) |
| w0, wa: CMB + DESI + DES-Dovekie | −0.82 ± 0.06, −0.67 ± 0.23 | −0.803 ± 0.054, −0.72 ± 0.21 (Popovic et al. 2025) |

The preference for evolving dark energy over a cosmological constant comes out at 2.3σ (CMB + DESI), 2.3σ (+ Pantheon+), 3.3σ (+ Union3) and 2.8σ (+ DES-Dovekie). The published values (3.1, 2.8, 3.8, 3.2σ) are about half a sigma higher. Switching from R, l_A to DESI's own compression barely changed our numbers, so the gap is not the compression: DESI's headline results also include CMB lensing, which leaves w0 and wa almost where they are but changes Δχ² and hence the significance.

Other results: free Ωm = 0.29 ± 0.05, ΩΛ = 0.61 ± 0.08; the best universe without dark energy is worse by Δχ² = 49 (about 7σ), a matter-only universe by Δχ² = 698; q0 = −0.50; the acceleration began at z = 0.59, 5.3 billion years ago. The age is 12.5 billion years with H0 = 73.5 and 13.6 with the Planck H0: the difference is the Hubble tension, explained in the program.

## Methods in short
- χ² with the absolute magnitude M marginalised analytically (Goliath et al. 2001).
- H0: for fixed Ωm the model is linear in M and 5 log10 H0, so the generalised least squares solution is exact; then a scan in Ωm.
- DESI BAO: the scale c/(H0 rd) is removed analytically, so the BAO constrain Ωm and ΩΛ on their own.
- Distances by integration on a grid with curvature (sinh/sin); a(t) by RK4 integration of ä = H0²(−Ωm/(2a²) + ΩΛ a) backward to the Big Bang and forward for 45 billion years.
- Radiation is neglected in a(t) (it matters only in the first ~100 000 years), but included for the CMB distance priors.
- w0–wa: θ* = r_s(z*)/D_M(z*) with z* from Hu & Sugiyama (1996) and r_s integrated with radiation, calibrated once (by 0.19 %) on the Planck 2018 best fit (100 θ* = 1.04110); ω_b fixed at the mean, θ* and ω_bc with their marginal covariance.
- Two futures: comoving reach of a light signal sent today, ∫ c dt/a, and the event horizon ∫_t^∞ c dt/a (exact exponential tail for Λ; none for the evolving model, which ends up matter dominated). The Δχ² against ΛCDM is converted to σ for two extra parameters, as DESI does.

## Quick start (Ubuntu)

```
sudo apt install python3-tk python3-numpy python3-matplotlib python3-pil ffmpeg
python3 energia_oscura.py              # control window
python3 energia_oscura.py --viaggio    # only the 3D journey (Chromium/Chrome in app mode, or Firefox)
python3 energia_oscura.py --gonfia     # the expanding Universe
python3 energia_oscura.py --poster     # poster + PDF + CSV + JSON
python3 energia_oscura.py --video      # 60 s MP4 video with sound (add --lingua en for English; needs ffmpeg)
python3 energia_oscura.py --sfondo     # single HTML page for an animated desktop wallpaper
python3 energia_oscura.py --autotest   # self-test (calculations and window)
bash crea_eseguibile_ubuntu.sh         # self-test, PyInstaller build, menu and desktop launcher
```

On first start the program downloads the two Pantheon+ files (≈ 34 MB), the DESI DR2 BAO files and the Union3 and DES-Dovekie files (≈ 6 MB) from GitHub into `~/Scrivania/Astronomia/Energia_oscura/` (use `--dati FOLDER` for another folder). No data are included in this repository. Results are cached after the first run (a few minutes on a laptop: the w0–wa grids take most of the time).

Files: `energia_oscura.py` (window, command line, self-test), `motore_eo.py` (calculations, plots, poster, sound, page data), `universo.html` (the page), `finestra_comune.py` (window library 1.1), `energia_oscura.png` (icon), `LEGGIMI.md` (Italian notes).

## Data and credits
- Pantheon+: Scolnic et al. 2022, ApJ 938, 113; Brout et al. 2022, ApJ 938, 110 – https://github.com/PantheonPlusSH0ES/DataRelease
- SH0ES Cepheid distances: Riess et al. 2022, ApJL 934, L7
- DESI DR2 BAO: DESI Collaboration 2025 (Gaussian likelihood files from https://github.com/CobayaSampler/bao_data)
- Planck 2018 results VI: Planck Collaboration 2020, A&A 641, A6
- Union3: Rubin et al. 2023, arXiv:2311.12098; DES-Dovekie: Popovic et al. 2025, MNRAS (arXiv:2511.07517); files from https://github.com/CobayaSampler/sn_data
- Compressed CMB (θ*, ω_b, ω_bc): DESI DR2 Results II, Appendix A; Lemos & Lewis 2023, PRD 107, 103505 (in 1.4: distance priors of Chen, Huang & Wang 2019)
- DESI DR2 Results II (w0–wa values and the r_d fitting formula): DESI Collaboration 2025, arXiv:2503.14738
- Images in the supernova cards: DESI Legacy Imaging Surveys DR10 (Dey et al. 2019); DSS2 via NASA SkyView

## Version
1.5 (2026-12-08). Status: stable, tested on Ubuntu (self-test 13/13 with 23 checks against published values, 2423 window checks at 100/150/200 % text size).

- 1.5: "Two possible futures" in the page and in the video; DESI's compressed CMB likelihood.

- 1.4: Union3 and DES-Dovekie, evolving dark energy (w0–wa) with CMB + DESI, two possible futures.
- 1.3: MP4 video with sound, animated wallpaper.
- 1.2: the page adapts to small or zoomed windows (no overlapping panels).
- 1.1: "show panels" button, cached results (instant start after the first run).
