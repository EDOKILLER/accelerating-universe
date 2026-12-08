# The Accelerating Universe (L'universo che accelera)

Rediscover the 2011 Nobel Prize result with real data: the most distant type Ia supernovae are fainter than any decelerating universe allows, so **the expansion of the Universe is speeding up**. The program uses the 1550 supernovae of the **Pantheon+** compilation with their full statistical + systematic covariance matrix, and turns them into something to look at and listen to: a 3D journey through the supernovae, an animation of the expanding Universe, a sonification of the expansion speed and a poster.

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

![Poster](docs/img/poster.png)

## Tested on real data

All numbers below come from this program with the full Pantheon+ STAT+SYS covariance (1590 light curves with z > 0.01 for cosmology; 77 Cepheid-host light curves for H0). The self-test checks them against the published values.

| Quantity | This program | Published |
|---|---|---|
| Ωm, flat ΛCDM, SNe only | 0.332 ± 0.018 | 0.334 ± 0.018 (Brout et al. 2022) |
| H0 with SH0ES Cepheid hosts | 73.5 ± 1.0 km/s/Mpc | 73.5 ± 1.1 (Brout et al. 2022) |
| w, flat wCDM, SNe only | −0.91 ± 0.15 | −0.90 ± 0.14 (Brout et al. 2022) |
| Ωm, flat ΛCDM, DESI DR2 BAO only | 0.298 ± 0.008 | 0.2975 ± 0.0086 (DESI Collaboration 2025) |

Other results: free Ωm = 0.29 ± 0.05, ΩΛ = 0.61 ± 0.08; the best universe without dark energy is worse by Δχ² = 49 (about 7σ), a matter-only universe by Δχ² = 698; q0 = −0.50; the acceleration began at z = 0.59, 5.3 billion years ago. The age is 12.5 billion years with H0 = 73.5 and 13.6 with the Planck H0: the difference is the Hubble tension, explained in the program.

## Methods in short
- χ² with the absolute magnitude M marginalised analytically (Goliath et al. 2001).
- H0: for fixed Ωm the model is linear in M and 5 log10 H0, so the generalised least squares solution is exact; then a scan in Ωm.
- DESI BAO: the scale c/(H0 rd) is removed analytically, so the BAO constrain Ωm and ΩΛ on their own.
- Distances by integration on a grid with curvature (sinh/sin); a(t) by RK4 integration of ä = H0²(−Ωm/(2a²) + ΩΛ a) backward to the Big Bang and forward for 45 billion years.
- Radiation is neglected (it matters only in the first ~100 000 years).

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

On first start the program downloads the two Pantheon+ files (≈ 34 MB) and the DESI DR2 BAO files from GitHub into `~/Scrivania/Astronomia/Energia_oscura/` (use `--dati FOLDER` for another folder). No data are included in this repository. Results are cached after the first run (about one minute on a laptop).

Files: `energia_oscura.py` (window, command line, self-test), `motore_eo.py` (calculations, plots, poster, sound, page data), `universo.html` (the page), `finestra_comune.py` (window library 1.1), `energia_oscura.png` (icon), `LEGGIMI.md` (Italian notes).

## Data and credits
- Pantheon+: Scolnic et al. 2022, ApJ 938, 113; Brout et al. 2022, ApJ 938, 110 – https://github.com/PantheonPlusSH0ES/DataRelease
- SH0ES Cepheid distances: Riess et al. 2022, ApJL 934, L7
- DESI DR2 BAO: DESI Collaboration 2025 (Gaussian likelihood files from https://github.com/CobayaSampler/bao_data)
- Planck 2018 results VI: Planck Collaboration 2020, A&A 641, A6
- Images in the supernova cards: DESI Legacy Imaging Surveys DR10 (Dey et al. 2019); DSS2 via NASA SkyView

## Version
1.3 (2026-12-08). Status: stable, tested on Ubuntu (self-test 12/12, 2101 window checks at 100/150/200 % text size).

- 1.3: MP4 video with sound, animated wallpaper.
- 1.2: the page adapts to small or zoomed windows (no overlapping panels).
- 1.1: "show panels" button, cached results (instant start after the first run).
