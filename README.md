# 🪐 HWO Solar Neighborhood Exoplanet Catalogue ($d \le 80\text{ ly}$)

**Live Interactive Application:** [Launch Catalogue on Streamlit](https://streamlit.app)

## Scientific Overview
This volume-limited catalogue characterizes confirmed exoplanets (plus candidate *Proxima Centauri c*) located within **80 light-years (24.53 parsecs)** of the Sun. Designed to evaluate target accessibility for **NASA's Habitable Worlds Observatory (HWO)**, the software computes:
* **Conservative Habitable Zone Limits:** Runaway-greenhouse inner and maximum-greenhouse outer boundaries following Kopparapu et al. (2013, 2014).
* **Coronagraphic Angular Separation ($\theta_{\text{mas}}$):** Quadrature and apastron star–planet separations in milliarcseconds relative to HWO Inner Working Angle (IWA) thresholds.
* **Reflected-Light Contrast Ratio ($C$):** Planet-to-star flux ratios evaluated at geometric albedo $A_g = 0.3$.
* **Bulk Density & Earth Similarity Index (ESI):** Planetary composition screening ($\le 1.8\,R_\oplus$) and terrestrial insolation/radius similarity metrics.

## Repository Structure
* `app.py` — Interactive Streamlit web application and astrophysical calculation engine.
* `exoplanets.csv` — Curated 19-parameter base dataset of exoplanets within 80 light-years compiled from the NASA Exoplanet Archive and peer-reviewed literature.
* `requirements.txt` — Python dependencies (`streamlit`, `pandas`, `numpy`, `beautifulsoup4`).
* `.github/workflows/keep_awake.yml` — Automated 6-hour availability monitor.

## Author & Affiliation
**Esmelealem Haddis Bezie** — Citizen Scientist & Member, Ethiopian Space Science Society
