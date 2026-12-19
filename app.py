import streamlit as st
import pandas as pd
import numpy as np

st.set_page_config(
    page_title="HWO Solar Neighborhood Exoplanet Catalogue",
    page_icon="🪐",
    layout="wide"
)

st.markdown("""
<style>
    .main-header {
        background: linear-gradient(135deg, #090d16 0%, #162238 55%, #263c5a 100%);
        padding: 2.4rem 2.2rem;
        border-radius: 14px;
        color: #ffffff;
        margin-bottom: 1.5rem;
        border: 1px solid #4ea8de;
        box-shadow: 0 6px 20px rgba(9, 13, 22, 0.25);
    }
    .main-header h1 { color: #ffffff; margin-bottom: 0.45rem; font-size: 2.15rem; font-weight: 700; }
    .main-header p { color: #dbeafe; font-size: 1.06rem; margin: 0; line-height: 1.55; }
    .spotlight-box {
        background-color: #f0fdf4;
        border-left: 5px solid #10b981;
        padding: 1.1rem 1.35rem;
        border-radius: 8px;
        margin-bottom: 1.1rem;
        color: #064e3b;
        line-height: 1.55;
    }
    .formula-box {
        background-color: #f8fafc;
        border: 1px solid #cbd5e1;
        border-left: 5px solid #3b82f6;
        padding: 1.15rem 1.4rem;
        border-radius: 8px;
        margin-bottom: 1rem;
        color: #1e293b;
    }
    .priority-card-blue {
        background: linear-gradient(135deg, #eff6ff 0%, #dbeafe 100%);
        border-left: 6px solid #2563eb;
        padding: 1.4rem 1.6rem;
        border-radius: 10px;
        margin-bottom: 1.2rem;
        color: #1e3a8a;
        line-height: 1.55;
    }
    .priority-card-green {
        background: linear-gradient(135deg, #ecfdf5 0%, #d1fae5 100%);
        border-left: 6px solid #059669;
        padding: 1.4rem 1.6rem;
        border-radius: 10px;
        margin-bottom: 1.2rem;
        color: #064e3b;
        line-height: 1.55;
    }
    .publisher-footer {
        background: linear-gradient(135deg, #090d16 0%, #162238 100%);
        color: #93c5fd;
        padding: 1.5rem;
        border-radius: 12px;
        text-align: center;
        font-size: 1.05rem;
        margin-top: 2.5rem;
        border: 1px solid #334155;
    }
</style>

<div class="main-header">
    <h1>🪐 HWO Solar Neighborhood Exoplanet Catalogue (d ≤ 80 ly)</h1>
    <p>A volume-limited 24.53-parsec census evaluating conservative habitable zones, coronagraphic angular separations, reflected-light contrast ratios, and terrestrial biosignature observability for NASA's Habitable Worlds Observatory.</p>
</div>
""", unsafe_allow_html=True)

# --- 1. LOAD, DEDUPLICATE & PARSE DATA ---
df = pd.read_csv("exoplanets.csv", on_bad_lines="skip").dropna(subset=["Planet Name"])
df = df.drop_duplicates(subset=["Planet Name"]).reset_index(drop=True)

def clean_num(series):
    return pd.to_numeric(
        series.astype(str)
        .str.replace("~", "", regex=False)
        .str.replace(">=", "", regex=False)
        .str.replace("*", "", regex=False)
        .str.replace(",", "", regex=False)
        .str.strip(),
        errors="coerce"
    )

df["Distance (ly)"] = clean_num(df["Distance (ly)"])
df = df[df["Distance (ly)"].isna() | (df["Distance (ly)"] <= 80.0)].sort_values("Distance (ly)").reset_index(drop=True)

df["T_num"] = clean_num(df["Equilibrium Temp (K)"])
df["A_num"] = clean_num(df["Semimajor Axis (AU)"])
df["R_num"] = clean_num(df["Radius (R_Earth)"])
df["M_num"] = clean_num(df["Mass (M_Earth)"])
df["S_num"] = clean_num(df["Incident Flux (S_Earth)"])
df["L_num"] = clean_num(df["Stellar Luminosity (L_Sun)"])
df["Mstar_num"] = clean_num(df["Stellar Mass (M_Sun)"])
df["Teff_num"] = clean_num(df["Stellar Temp (K)"])
df["e_num"] = clean_num(df["Eccentricity"]).fillna(0.0)

# --- 2. ORIGINAL ASTROPHYSICAL & HWO OBSERVABILITY CALCULATIONS ---
# Distance in parsecs (1 pc = 3.26156 ly)
df["Distance (pc)"] = df["Distance (ly)"] / 3.26156

# Maximum Angular Separation at quadrature: theta (mas) = (a_AU / d_pc) * 1000
df["Max Separation (mas)"] = (df["A_num"] / df["Distance (pc)"]) * 1000.0

# Apastron Angular Separation (accounting for orbital eccentricity e): theta_max = a*(1+e)/d * 1000
df["Apastron Separation (mas)"] = (df["A_num"] * (1.0 + df["e_num"]) / df["Distance (pc)"]) * 1000.0

# Reflected-Light Planet-to-Star Contrast Ratio at quadrature: C = Ag * (Rp / a)^2 (Ag = 0.3, 1 R_Earth = 4.2635e-5 AU)
R_AU = df["R_num"] * 4.2635e-5
df["Contrast Ratio (Ag=0.3)"] = 0.3 * ((R_AU / df["A_num"]) ** 2)
df["Contrast (1e-10 units)"] = df["Contrast Ratio (Ag=0.3)"] * 1e10

# Bulk Density Estimate (g/cm^3): rho = 5.51 * (M / R^3)
df["Est Density (g/cm3)"] = 5.51 * (df["M_num"] / (df["R_num"] ** 3))

# Earth Similarity Index (ESI) proxy using Incident Flux & Planetary Radius
esi_flux = 1.0 - np.abs((df["S_num"] - 1.0) / (df["S_num"] + 1.0))
esi_rad = 1.0 - np.abs((df["R_num"] - 1.0) / (df["R_num"] + 1.0))
df["ESI Score"] = np.sqrt(esi_flux * esi_rad).round(3)

# --- 3. SIDEBAR INTERACTIVE CONTROLS ---
st.sidebar.header("🔭 Filter HWO Target Sample")
verdict_opts = sorted(df["HZ Verdict"].dropna().unique())
verdicts = st.sidebar.multiselect("Habitable Zone Verdict", verdict_opts, default=verdict_opts)

def star_group(sp):
    s = str(sp).replace("~", "").strip()
    for ch in ["M", "K", "G", "F", "A", "L", "Y"]:
        if s.startswith(ch):
            return f"{ch}-Type"
    return "Other / Unknown"

df["Star Class"] = df["Spectral Type"].apply(star_group)
class_opts = sorted(df["Star Class"].unique())
star_classes = st.sidebar.multiselect("Host Star Spectral Class", class_opts, default=class_opts)

status_opts = sorted(df["Detection Status"].dropna().unique())
statuses = st.sidebar.multiselect("Detection Status", status_opts, default=status_opts)

max_d = st.sidebar.slider("Max Distance from Sun (Light-Years)", 4.0, 80.0, 80.0)
min_iwa = st.sidebar.slider("Min Coronagraph Separation / IWA (mas)", 0.0, 100.0, 0.0, help="HWO coronagraph Inner Working Angle threshold is typically ~40-65 mas.")
q_str = st.sidebar.text_input("Search Host Star or Planet Name")

filt = df[
    (df["HZ Verdict"].isin(verdicts)) &
    (df["Star Class"].isin(star_classes)) &
    (df["Detection Status"].isin(statuses)) &
    (df["Distance (ly)"].isna() | (df["Distance (ly)"] <= max_d)) &
    (df["Max Separation (mas)"].isna() | (df["Max Separation (mas)"] >= min_iwa))
].reset_index(drop=True)

if q_str:
    filt = filt[
        filt["Host Star"].astype(str).str.contains(q_str, case=False, na=False) |
        filt["Planet Name"].astype(str).str.contains(q_str, case=False, na=False)
    ].reset_index(drop=True)

# --- 4. SUMMARY METRICS BAR ---
c1, c2, c3, c4, c5 = st.columns(5)
c1.metric("Catalogued Exoplanets", len(filt))
c2.metric("Within Habitable Zone", len(filt[filt["HZ Verdict"] == "Within HZ"]))
c3.metric("Rocky HZ (≤ 1.8 R⊕)", len(filt[(filt["HZ Verdict"] == "Within HZ") & (filt["R_num"] <= 1.8)]))
c4.metric("Host Star Systems", filt["Host Star"].nunique())
c5.metric("Median Separation (mas)", round(filt["Max Separation (mas)"].median(), 1) if filt["Max Separation (mas)"].notna().any() else "N/A")
# --- 5. NAVIGATION TABS ---
tab1, tab2, tab3, tab4 = st.tabs([
    "🎯 HWO Target Selection & Rankings",
    "🧮 Interactive HWO Observability Simulator",
    "📊 Astrophysical Scatter Diagrams",
    "🪐 Complete 26-Column Catalogue & Equations"
])

with tab1:
    st.subheader("🎯 Prime Rocky Habitable-Zone Candidates for HWO (Radius ≤ 1.8 R⊕)")
    st.markdown("""
    <div class="spotlight-box">
        <b>Scientific Selection Criterion:</b> Filtering the 80 light-year volume for planets orbiting <b>Within the Habitable Zone</b> with terrestrial or super-Earth radii (<b>≤ 1.8 R⊕</b>) isolates rocky worlds capable of retaining secondary atmospheres. Targets are ranked by <b>Maximum Angular Separation (mas)</b> and <b>Earth Similarity Index (ESI)</b> to distinguish coronagraphic direct-imaging targets (HWO) from transiting transmission-spectroscopy targets (JWST).
    </div>
    """, unsafe_allow_html=True)

    hwo_top = filt[(filt["HZ Verdict"] == "Within HZ") & (filt["R_num"] <= 1.8)].copy()
    hwo_top = hwo_top.sort_values(by=["Max Separation (mas)", "ESI Score"], ascending=[False, False])
    cols_top = [
        "Planet Name", "Host Star", "Distance (ly)", "Spectral Type",
        "Radius (R_Earth)", "Equilibrium Temp (K)", "Incident Flux (S_Earth)",
        "Max Separation (mas)", "Apastron Separation (mas)", "Contrast Ratio (Ag=0.3)", "ESI Score"
    ]
    hwo_display = hwo_top[cols_top].reset_index(drop=True)
    if not hwo_display.empty:
        hwo_display["Max Separation (mas)"] = hwo_display["Max Separation (mas)"].round(2)
        hwo_display["Apastron Separation (mas)"] = hwo_display["Apastron Separation (mas)"].round(2)
        hwo_display["Contrast Ratio (Ag=0.3)"] = hwo_display["Contrast Ratio (Ag=0.3)"].apply(lambda x: f"{x:.2e}" if pd.notna(x) else "Unknown")
        hwo_display.insert(0, "Rank", range(1, len(hwo_display) + 1))
        st.dataframe(hwo_display, use_container_width=True, hide_index=True)
    else:
        st.info("No rocky HZ planets match the current sidebar filters. Try lowering the Minimum Coronagraph Separation slider.")

    st.markdown("---")
    st.subheader("🔭 Dual-Axis HWO Target Architecture: Proximity vs. Biosignature Readiness")
    col_prox, col_hab = st.columns(2)

    with col_prox:
        st.markdown("""
        <div class="priority-card-blue">
            <h4>1. Angular Separation & Coronagraphic Accessibility</h4>
            <p>Because habitable zones around Sun-like FGK stars lie near ~0.5–1.5 AU while M-dwarf habitable zones sit compactly at ~0.04–0.20 AU, solar-type hosts yield much wider angular separations (<i>θ = a / d</i>) even at greater distances:</p>
            <ul>
                <li><b>Widest FGK HZ Separations:</b> HD 20794 f (69.2 mas at 19.6 ly), Tau Ceti f (113.5 mas at 11.8 ly, disputed), HD 160691 b (97.5 mas, giant).</li>
                <li><b>Closest M-Dwarf HZ Systems:</b> Proxima Centauri b (37.3 mas at 4.24 ly), GJ 887 d (64.5 mas at 10.72 ly), GJ 229 A c (66.7 mas at 18.77 ly).</li>
                <li><b>Top 10 Nearest Systems (4.24 – 10.72 ly):</b> Proxima Centauri (b, c, d), Barnard's Star (b, c, d, e), Luhman 16 A b, Epsilon Eridani b, and GJ 887 e.</li>
            </ul>
        </div>
        """, unsafe_allow_html=True)

    with col_hab:
        st.markdown("""
        <div class="priority-card-green">
            <h4>2. Conservative Habitable Zone & Biosignature Priority</h4>
            <p>Ranked using <b>Kopparapu et al. (2013, 2014)</b> runaway-greenhouse and maximum-greenhouse boundaries, terrestrial radius limits (R ≤ 1.8 R⊕), and Earth-like stellar insolation (0.25–1.50 S⊕):</p>
            <ul>
                <li><b>Top HWO Direct-Imaging Benchmarks:</b> Proxima Centauri b (0.64 S⊕), GJ 887 d (0.81 S⊕), HD 20794 f (0.35 S⊕), GJ 357 d (0.38 S⊕), and Wolf 1069 b (0.65 S⊕).</li>
                <li><b>Top JWST-to-HWO Synergy Benchmarks:</b> TRAPPIST-1 e/f/g and LHS 1140 b — transiting worlds where JWST transmission spectra constrain atmospheric retention prior to HWO launch.</li>
            </ul>
        </div>
        """, unsafe_allow_html=True)

with tab2:
    st.subheader("🧮 Interactive HWO Coronagraph & Habitability Calculator")
    st.markdown("Select any catalogued exoplanet—or adjust custom planetary parameters—to inspect its exact step-by-step astrophysical equations and coronagraphic detectability.")

    planet_choice = st.selectbox("Select a Catalogued Planet to Inspect Equations:", df["Planet Name"].dropna().unique())
    prow = df[df["Planet Name"] == planet_choice].iloc[0]

    col_in, col_out = st.columns([1, 1.3])
    with col_in:
        st.markdown("#### 🔧 System Parameters (Editable)")
        d_ly_in = st.number_input("Distance d (light-years)", value=float(prow["Distance (ly)"]) if pd.notna(prow["Distance (ly)"]) else 15.0, min_value=1.0, max_value=200.0)
        a_au_in = st.number_input("Semimajor Axis a (AU)", value=float(prow["A_num"]) if pd.notna(prow["A_num"]) else 0.1, min_value=0.001, max_value=100.0, format="%.4f")
        r_re_in = st.number_input("Planet Radius Rp (R⊕)", value=float(prow["R_num"]) if pd.notna(prow["R_num"]) else 1.1, min_value=0.1, max_value=25.0, format="%.3f")
        l_ls_in = st.number_input("Stellar Luminosity L★ (L☉)", value=float(prow["L_num"]) if pd.notna(prow["L_num"]) else 0.01, min_value=0.00001, max_value=500.0, format="%.5f")
        ag_in = st.slider("Geometric Albedo (Ag)", 0.05, 0.80, 0.30, 0.05)
        iwa_in = st.slider("HWO Telescope Inner Working Angle (mas)", 20.0, 100.0, 50.0, 5.0)

    with col_out:
        d_pc_calc = d_ly_in / 3.26156
        theta_calc = (a_au_in / d_pc_calc) * 1000.0
        r_au_calc = r_re_in * 4.2635e-5
        contrast_calc = ag_in * ((r_au_calc / a_au_in) ** 2)
        flux_calc = l_ls_in / (a_au_in ** 2)
        teq_calc = 255.0 * (flux_calc ** 0.25)

        st.markdown("#### 📐 Calculated Astrophysical Outputs")
        m1, m2, m3 = st.columns(3)
        m1.metric("Angular Separation (θ)", f"{theta_calc:.2f} mas", delta="Resolvable" if theta_calc >= iwa_in else "Inside IWA", delta_color="normal" if theta_calc >= iwa_in else "inverse")
        m2.metric("Contrast Ratio (C)", f"{contrast_calc:.2e}")
        m3.metric("Equilibrium Temp (Teq)", f"{teq_calc:.1f} K", delta=f"{flux_calc:.2f} S⊕")

        st.latex(r"\theta_{\text{mas}} = \frac{a_{\text{AU}}}{d_{\text{pc}}} \times 1000 = \frac{" + f"{a_au_in:.4f}" + r"}{" + f"{d_pc_calc:.3f}" + r"} \times 1000 = " + f"{theta_calc:.2f}" + r"\text{ mas}")
        st.latex(r"C = A_g \left(\frac{R_p}{a}\right)^2 = " + f"{ag_in:.2f}" + r" \left(\frac{" + f"{r_au_calc:.2e}" + r"}{" + f"{a_au_in:.4f}" + r"}\right)^2 = " + f"{contrast_calc:.2e}")
        st.latex(r"T_{\text{eq}} = 255\,\text{K} \left(\frac{L_\star / L_\odot}{a_{\text{AU}}^2}\right)^{0.25} = 255 \times (" + f"{flux_calc:.3f}" + r")^{0.25} = " + f"{teq_calc:.1f}" + r"\text{ K}")
with tab3:
    st.subheader("📊 Coronagraphic Observability: Angular Separation (mas) vs. Log10 Contrast Ratio")
    st.caption("Every catalogued planet with measured orbital and radius data plotted in HWO direct-imaging phase space.")

    obs_df = filt[["Planet Name", "Max Separation (mas)", "Contrast Ratio (Ag=0.3)", "HZ Verdict", "T_num", "A_num"]].dropna()
    obs_df = obs_df[(obs_df["Max Separation (mas)"] > 0) & (obs_df["Max Separation (mas)"] < 1000)].copy()
    if not obs_df.empty:
        obs_df["Log10 Reflected Contrast"] = np.log10(obs_df["Contrast Ratio (Ag=0.3)"])
        st.scatter_chart(
            obs_df.rename(columns={"Max Separation (mas)": "Angular Separation (mas)"}),
            x="Angular Separation (mas)",
            y="Log10 Reflected Contrast",
            color="HZ Verdict"
        )

    st.subheader("🌡️ Orbital Semimajor Axis (AU) vs. Equilibrium Temperature (K)")
    p_df = filt[["A_num", "T_num", "HZ Verdict"]].dropna()
    p_df = p_df[p_df["A_num"] < 50].rename(columns={"A_num": "Semimajor Axis (AU)", "T_num": "Equilibrium Temp (K)"})
    if not p_df.empty:
        st.scatter_chart(p_df, x="Semimajor Axis (AU)", y="Equilibrium Temp (K)", color="HZ Verdict")

with tab4:
    col_title, col_dl = st.columns([3, 1])
    with col_title:
        st.subheader("🪐 Complete 26-Parameter Exoplanet & HWO Observability Catalogue")
    with col_dl:
        drop_helpers = ["T_num", "A_num", "R_num", "M_num", "S_num", "L_num", "Mstar_num", "Teff_num", "e_num", "Star Class"]
        clean_export = filt.drop(columns=drop_helpers).copy()
        for col_r in ["Distance (pc)", "Max Separation (mas)", "Apastron Separation (mas)", "Contrast (1e-10 units)", "Est Density (g/cm3)"]:
            clean_export[col_r] = clean_export[col_r].round(3)
        clean_export.insert(0, "No.", range(1, len(clean_export) + 1))
        st.download_button(
            label="⬇️ Download Full Enhanced CSV",
            data=clean_export.to_csv(index=False).encode("utf-8"),
            file_name="HWO_80ly_Full_Observability_Catalogue.csv",
            mime="text/csv",
        )

    def style_verdict(val):
        v = str(val)
        if v == "Within HZ":
            return "background-color: #d1fae5; color: #065f46; font-weight: 700;"
        elif v == "Interior to HZ":
            return "background-color: #fef3c7; color: #92400e; font-weight: 600;"
        elif v == "Outside HZ":
            return "background-color: #e0f2fe; color: #075985; font-weight: 600;"
        return "background-color: #f3f4f6; color: #374151;"

    display_table = clean_export.copy()
    display_table["Contrast Ratio (Ag=0.3)"] = display_table["Contrast Ratio (Ag=0.3)"].apply(lambda x: f"{x:.2e}" if pd.notna(x) else "Unknown")
    st.dataframe(display_table.style.map(style_verdict, subset=["HZ Verdict"]), use_container_width=True, hide_index=True)

    st.markdown("---")
    st.subheader("📚 Complete Mathematical & Astrophysical Formulation")
    st.markdown("""
    <div class="formula-box">
        <b>1. Conservative Habitable Zone Boundaries (Kopparapu et al. 2013, 2014):</b><br>
        Computed from host stellar effective flux <i>S<sub>eff</sub>(T<sub>eff</sub>)</i> and bolometric luminosity <i>L<sub>★</sub></i> via <i>d<sub>HZ</sub> = (L<sub>★</sub> / S<sub>eff</sub>)<sup>0.5</sup></i> AU, separating runaway-greenhouse inner limits from maximum-greenhouse outer limits.
    </div>
    """, unsafe_allow_html=True)

    st.latex(r"S_{\text{eff}}(T_\star) = S_{\text{eff},\odot} + a T_\star + b T_\star^2 + c T_\star^3 + d T_\star^4, \qquad d_{\text{HZ}} = \sqrt{\frac{L_\star / L_\odot}{S_{\text{eff}}}}")
    st.latex(r"\theta_{\text{quad}} = \frac{a_{\text{AU}}}{d_{\text{pc}}} \times 1000\text{ mas}, \qquad \theta_{\text{apastron}} = \frac{a_{\text{AU}}(1 + e)}{d_{\text{pc}}} \times 1000\text{ mas}")
    st.latex(r"C = A_g \left(\frac{R_p}{a}\right)^2 \quad (A_g = 0.3), \qquad \rho_p = 5.51 \left(\frac{M_p / M_\oplus}{(R_p / R_\oplus)^3}\right)\text{ g cm}^{-3}")
    st.latex(r"\text{ESI} = \sqrt{\left(1 - \left|\frac{S - 1}{S + 1}\right|\right)\left(1 - \left|\frac{R_p - 1}{R_p + 1}\right|\right)}")

st.markdown("""
<div class="publisher-footer">
    <b>Compiled, Modeled & Maintained by Esmelealem Haddis Bezie</b><br>
    Citizen Scientist • Member, Ethiopian Space Science Society • HWO Solar Neighborhood Survey
</div>
""", unsafe_allow_html=True)
