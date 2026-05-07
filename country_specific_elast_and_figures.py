"""
Country-Specific Elasticity Calculator
=======================================
Streamlit app that reads EViews-exported coefficient CSVs and country-level
budget shares, then computes country-specific income and own-price elasticities
for the Rotterdam demand system using low-exp, high-exp, and pooled coefficients.

Inputs (produced by Section 15 of pooled_rotterdam_v6.prg):
  - symmetry_coefs_{low_exp,high_exp,pooled}.csv
  - country_budget_shares.csv
  - group_mean_shares.csv

Run:
  streamlit run country_specific_elast.py
"""

import io
import json
import pathlib

import geopandas as gpd
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.express as px
from plotly.subplots import make_subplots
import plotly.graph_objects as go
from scipy import stats
import streamlit as st

# ── Config ──────────────────────────────────────────────────────────────────
DATA_DIR = pathlib.Path(__file__).resolve().parent
COMMODITIES = [
    "Staples", "Meat", "Fish", "Milk", "Oils",
    "Fruits", "Vegetables", "Other", "Sweets", "Beverages", "Alcohol",
]
N_COM = len(COMMODITIES)
SHARE_COLS = [
    "staples_w", "meat_w", "fish_w", "milk_w", "oils_w",
    "fruits_w", "vegetables_w", "other_w", "sweets_w", "beverages_w", "alcohol_w",
]
SAMPLE_LABELS = {
    "low_exp": "Low Expenditure (Q1 & Q2)",
    "high_exp": "High Expenditure (Q3 & Q4)",
    "pooled": "Pooled (2017 & 2021)",
}


# ── Data Loading ────────────────────────────────────────────────────────────
@st.cache_data
def load_coefficients():
    """Load alpha, beta, pi matrix and group-mean shares for each sample."""
    coefs = {}
    for sample in ("low_exp", "high_exp", "pooled"):
        fp = DATA_DIR / f"symmetry_coefs_{sample}.csv"
        df = pd.read_csv(fp, index_col=0)
        alpha = df.loc["alpha"].astype(float).values          # (11,)
        beta = df.loc["beta"].astype(float).values             # (11,)
        pi_rows = [f"pi_{i}" for i in range(1, N_COM + 1)]
        pi_mat = df.loc[pi_rows].astype(float).values          # (11,11)
        w_bar = df.loc["w_bar"].astype(float).values            # (11,)
        coefs[sample] = {
            "alpha": alpha,
            "beta": beta,
            "pi": pi_mat,
            "w_bar": w_bar,
        }
    return coefs


@st.cache_data
def load_country_shares():
    """Load country-level budget shares and identifiers."""
    fp = DATA_DIR / "country_budget_shares.csv"
    df = pd.read_csv(fp, sep=r"\s+")
    # EViews write() exports uppercase headers; normalise to lowercase
    df.columns = [c.strip().strip('"').lower() for c in df.columns]
    # Rename to match expected column names
    df.rename(columns={"countrycode": "CountryCode"}, inplace=True)
    return df


@st.cache_data
def load_country_names():
    """Build a CountryCode → display name lookup from World_bank_country_region_grouping.csv."""
    fp = DATA_DIR / "World_bank_country_region_grouping.csv"
    df = pd.read_csv(fp, encoding="latin-1", usecols=["countrycode", "Economy"])
    df["countrycode"] = df["countrycode"].astype(str).str.strip()
    return df.drop_duplicates("countrycode").set_index("countrycode")["Economy"].to_dict()


@st.cache_data
def load_world_geojson():
    """Load Natural Earth shapefile, filter Antarctica, return (GeoJSON dict, id_col)."""
    gdf = gpd.read_file(DATA_DIR / "ne_110m_admin_0_countries.shp")
    gdf = gdf[gdf["CONTINENT"] != "Antarctica"].copy()
    # WB_A3 matches ICP (World Bank) country codes; fall back to ADM0_A3
    id_col = "WB_A3" if "WB_A3" in gdf.columns else "ADM0_A3"
    return json.loads(gdf.to_json()), id_col


@st.cache_data
def load_region_map():
    """Load World Bank country → region mapping from World_bank_country_region_grouping.csv."""
    fp = DATA_DIR / "World_bank_country_region_grouping.csv"
    df = pd.read_csv(fp, encoding="latin-1")
    df["countrycode"] = df["countrycode"].astype(str).str.strip()
    # Shorten long region label for display
    df["Region"] = df["Region"].replace({"Latin America & Caribbean": "Latin America"})
    return df.set_index("countrycode")["Region"].to_dict()


@st.cache_data
def load_population():
    """Load country → mean population (across years) from other_data.csv."""
    fp = DATA_DIR / "other_data.csv"
    df = pd.read_csv(fp, sep="\t")
    df.columns = [c.strip().strip('"').upper() for c in df.columns]
    df["COUNTRYCODE"] = df["COUNTRYCODE"].astype(str).str.strip().str.strip('"')
    df["POP"] = pd.to_numeric(df["POP"], errors="coerce")
    return df.groupby("COUNTRYCODE")["POP"].mean().to_dict()


def _insert_country_name(df, name_map):
    """Return a copy of *df* with a 'CountryName' column inserted after the index."""
    out = df.copy()
    out.insert(0, "CountryName", out.index.map(lambda c: name_map.get(c, "")))
    return out


# ── Core Calculations ───────────────────────────────────────────────────────
def country_mean_shares(df_shares, country_code):
    """Average a country's budget shares across available years."""
    sub = df_shares[df_shares["CountryCode"] == country_code]
    return sub[SHARE_COLS].mean().values  # (11,)


def build_country_log_gdp(df_shares):
    """Return a Series of log(GDP per capita PPP) averaged across years, indexed by CountryCode."""
    gdp_col = "gdppercapppp"
    if gdp_col not in df_shares.columns:
        return None
    avg = df_shares.groupby("CountryCode")[gdp_col].mean()
    avg = avg[avg > 0]  # guard against log(0)
    return np.log(avg)


def apply_share_floor(w_c, w_group_mean, floor=0.01):
    """
    If any share < floor, replace with the group mean value
    and renormalise to sum to 1.
    """
    w_adj = w_c.copy()
    below = w_adj < floor
    if below.any():
        w_adj[below] = w_group_mean[below]
    w_adj = w_adj / w_adj.sum()
    return w_adj


def build_all_country_tables(coefs, df_shares, sample_key, floor=0.01):
    """
    Compute income, compensated own-price, and uncompensated own-price
    elasticities for ALL countries using one coefficient set.

    Uses country mean observed shares from the ICP data.

    Returns four DataFrames (rows=countries, cols=commodities):
      income, hicksian, marshallian, wpred (shares actually used).
    """
    beta = coefs[sample_key]["beta"]
    pi_mat = coefs[sample_key]["pi"]
    w_bar = coefs[sample_key]["w_bar"]
    pi_diag = np.diag(pi_mat)

    countries = sorted(df_shares["CountryCode"].unique())
    rows_eta, rows_hicks, rows_marsh, rows_wpred = [], [], [], []

    for cc in countries:
        w_raw = country_mean_shares(df_shares, cc)
        w_c = apply_share_floor(w_raw, w_bar, floor=floor)

        eta = 1.0 + beta / w_c
        eps_h = pi_diag / w_c
        eps_m = eps_h - eta * w_c

        rows_eta.append(eta)
        rows_hicks.append(eps_h)
        rows_marsh.append(eps_m)
        rows_wpred.append(w_c)

    df_income = pd.DataFrame(rows_eta, index=countries, columns=COMMODITIES)
    df_hicks = pd.DataFrame(rows_hicks, index=countries, columns=COMMODITIES)
    df_marsh = pd.DataFrame(rows_marsh, index=countries, columns=COMMODITIES)
    df_wpred = pd.DataFrame(rows_wpred, index=countries, columns=COMMODITIES)

    df_income.index.name = "Country"
    df_hicks.index.name = "Country"
    df_marsh.index.name = "Country"
    df_wpred.index.name = "Country"

    return df_income, df_hicks, df_marsh, df_wpred


def boxplot_by_commodity(df, title, y_range=None):
    """Create a box plot showing dispersion across countries for each commodity."""
    melted = df.reset_index().melt(id_vars="Country", var_name="Commodity", value_name="Value")
    fig = px.box(
        melted, x="Commodity", y="Value",
        points="outliers",
        title=title,
        color="Commodity",
    )
    fig.update_traces(
        marker=dict(size=4, opacity=0.6),
        line=dict(width=1.5),
        boxmean="sd",
    )
    layout_kwargs = dict(
        xaxis_title="",
        yaxis_title="",
        height=550,
        showlegend=False,
        template="plotly_white",
    )
    if y_range is not None:
        layout_kwargs["yaxis_range"] = y_range
    fig.update_layout(**layout_kwargs)
    return fig


# ── Cross-Price Elasticity Heatmap (from cpe_heatmap.py) ────────────────────
CPE_SAMPLES = [
    ("Pooled (2017 & 2021)", "pooled"),
    ("Low Expenditure (Q1 & Q2)", "low_exp"),
    ("High Expenditure (Q3 & Q4)", "high_exp"),
]

CPE_ELAST_TYPES = [
    {
        "key": "marshallian",
        "cpe_fmt": "marshallian_cpe_uncompensated_{suff}.csv",
        "se_fmt": "marshallian_cpe_se_uncompensated_{suff}.csv",
        "cbar_label": "Marshallian CPE",
        "title_prefix": "Marshallian (Uncompensated) Cross-Price Elasticity Matrix",
        "utility_note": ", holding nominal income constant",
        "png_prefix": "marshallian_cpe_uncompensated",
    },
    {
        "key": "hicksian",
        "cpe_fmt": "hicksian_cpe_compensated_{suff}.csv",
        "se_fmt": "hicksian_cpe_se_compensated_{suff}.csv",
        "cbar_label": "Hicksian CPE",
        "title_prefix": "Hicksian (Compensated) Cross-Price Elasticity Matrix",
        "utility_note": ", holding utility constant",
        "png_prefix": "hicksian_cpe_compensated",
    },
]

CPE_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "GreenYellowRed",
    [
        (0.0, (0.80, 0.20, 0.10)),
        (0.25, (1.00, 0.60, 0.20)),
        (0.45, (1.00, 0.90, 0.40)),
        (0.55, (0.80, 1.00, 0.50)),
        (0.75, (0.40, 0.80, 0.30)),
        (1.0, (0.10, 0.60, 0.20)),
    ],
    N=256,
)
CPE_NORM = mcolors.TwoSlopeNorm(vmin=-1.0, vcenter=0, vmax=1.0)


@st.cache_data
def load_cpe_matrices(cpe_file: str, se_file: str):
    cpe = pd.read_csv(DATA_DIR / cpe_file, index_col=0)
    se = pd.read_csv(DATA_DIR / se_file, index_col=0)
    cpe = cpe.apply(pd.to_numeric, errors="coerce")
    se = se.apply(pd.to_numeric, errors="coerce")
    return cpe, se


def render_cpe_heatmaps():
    """Render Marshallian + Hicksian CPE heatmaps using cpe_heatmap.py defaults."""
    sig_method = "Bonferroni (α = 0.05)"
    decimal_places = 2
    cell_font_size = 14
    axis_font_size = 12
    title_font_size = 18
    font_family = "DejaVu Sans"
    alpha_lvl = 0.05
    show_stars = True

    fig_num = 0
    for etype in CPE_ELAST_TYPES:
        for sample_label, sample_suff in CPE_SAMPLES:
            fig_num += 1

            cpe_file = etype["cpe_fmt"].format(suff=sample_suff)
            se_file = etype["se_fmt"].format(suff=sample_suff)

            if not (DATA_DIR / cpe_file).is_file() or not (DATA_DIR / se_file).is_file():
                st.warning(
                    f"**Figure {fig_num}** — CSV files not found: `{cpe_file}`. "
                    "Run the relevant EViews section first. Skipping."
                )
                continue

            cpe, se = load_cpe_matrices(cpe_file, se_file)
            n_cats = cpe.shape[0]

            tstat = cpe / se
            pval = 2 * (1 - stats.norm.cdf(np.abs(tstat)))
            threshold = alpha_lvl / (n_cats * n_cats)

            cpe_disp = cpe.copy()
            se_disp = se.copy()
            pval_df = pd.DataFrame(pval, index=cpe.index, columns=cpe.columns)
            pval_disp = pval_df.copy()

            annot = np.empty(cpe_disp.shape, dtype=object)
            fmt = f"{{:.{decimal_places}f}}"
            for i in range(n_cats):
                for j in range(n_cats):
                    v = cpe_disp.values[i, j]
                    s = se_disp.values[i, j]
                    star = "*" if pval_disp.values[i, j] < threshold else ""
                    annot[i, j] = f"{fmt.format(v)}{star}\n({fmt.format(s)})"

            plt.rcParams["font.family"] = font_family
            fig, ax = plt.subplots(figsize=(16, 14))

            data = cpe_disp.values.astype(float)
            np.fill_diagonal(data, np.nan)
            im = ax.imshow(data, cmap=CPE_CMAP, norm=CPE_NORM, aspect="equal")

            for i in range(n_cats):
                rect = plt.Rectangle(
                    (i - 0.5, i - 0.5), 1, 1,
                    facecolor="#B0B0B0", edgecolor="white",
                    linewidth=0.8, zorder=2,
                )
                ax.add_patch(rect)

            for i in range(n_cats):
                for j in range(n_cats):
                    if i == j:
                        txt_col = "black"
                    else:
                        bg_intensity = abs(data[i, j]) / 1.0 if not np.isnan(data[i, j]) else 0
                        txt_col = "white" if bg_intensity > 0.65 else "black"
                    ax.text(
                        j, i, annot[i, j],
                        ha="center", va="center",
                        fontsize=cell_font_size,
                        color=txt_col,
                        zorder=3,
                    )

            ax.set_xticks(range(n_cats))
            ax.set_xticklabels(cpe_disp.columns, rotation=45, ha="right", fontsize=axis_font_size)
            ax.set_yticks(range(n_cats))
            ax.set_yticklabels(cpe_disp.index, fontsize=axis_font_size)
            ax.set_xlabel("Change in price", fontsize=axis_font_size + 3, labelpad=10)
            ax.set_ylabel("Change in quantity demanded", fontsize=axis_font_size + 3, labelpad=10)

            for k in range(n_cats + 1):
                ax.axhline(k - 0.5, color="white", linewidth=0.8)
                ax.axvline(k - 0.5, color="white", linewidth=0.8)

            cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, shrink=0.85)
            cbar.set_label(etype["cbar_label"], fontsize=axis_font_size + 1)
            cbar.ax.tick_params(labelsize=axis_font_size)

            ax.set_title(
                f"Figure {fig_num}. {etype['title_prefix']}\n"
                f"Food Demand System Estimates: {sample_label}",
                fontsize=title_font_size,
                pad=20,
            )

            plt.tight_layout()
            st.pyplot(fig)

            buf = io.BytesIO()
            fig.savefig(buf, format="png", dpi=300, bbox_inches="tight")
            buf.seek(0)
            st.download_button(
                label=f"Download Figure {fig_num} (PNG, 300 dpi)",
                data=buf,
                file_name=f"{etype['png_prefix']}_{sample_suff}.png",
                mime="image/png",
                key=f"dl_cpe_{etype['key']}_{sample_suff}",
            )

            type_word = "Hicksian (compensated)" if etype["key"] == "hicksian" else "Marshallian (uncompensated)"
            caption = (
                f"**Figure {fig_num}. {etype['title_prefix']} for Food Demand System**\n\n"
                f"**Notes:** The matrix displays {type_word} cross-price elasticity estimates "
                f"for {n_cats} food categories using the symmetry-constrained Rotterdam Demand System. "
                "Each cell (i,j) shows the percentage change in quantity demanded for food category i "
                f"in response to a 1% increase in the price of food category j{etype['utility_note']}. "
                "Own-price elasticities are shown on the diagonal in grey cells. Estimates are obtained using Seemingly "
                "Unrelated Regression (SUR) with symmetry and homogeneity restrictions imposed. "
                "Sample includes 2017 and 2021 ICP data. Bootstrap standard errors (in parentheses) "
                "computed using wild residual bootstrap with 500 replications. Color scale: "
                "red/orange indicates complementary relationships (negative elasticities), "
                "green indicates substitution relationships (positive elasticities). "
                f"\\*Statistically significant at α = 0.05 after Bonferroni "
                f"correction for {n_cats * n_cats} comparisons."
            )
            st.markdown(caption)

            with st.expander(f"Fig {fig_num} — Elasticity matrix (raw)"):
                st.dataframe(cpe.style.format("{:.6f}"), use_container_width=True)
            with st.expander(f"Fig {fig_num} — Standard error matrix (raw)"):
                st.dataframe(se.style.format("{:.6f}"), use_container_width=True)
            with st.expander(f"Fig {fig_num} — p-value matrix"):
                st.dataframe(
                    pval_df.style.format("{:.4f}").map(
                        lambda v: "background-color: #d4edda" if v < threshold else ""
                    ),
                    use_container_width=True,
                )

            st.divider()
            plt.close(fig)


# ── Streamlit App ───────────────────────────────────────────────────────────
def main():
    st.set_page_config(page_title="Country Elasticities", layout="wide")
    st.title("Country-Specific Demand Elasticities (Rotterdam Model)")

    # Load data
    try:
        coefs = load_coefficients()
        df_shares = load_country_shares()
        country_names = load_country_names()
    except FileNotFoundError as exc:
        st.error(f"Data file not found: {exc.filename}\n\nRun Section 15 in EViews first.")
        return

    # Load world shapefile for vulnerability map
    try:
        world_geojson, geojson_id_col = load_world_geojson()
    except Exception as exc:
        st.warning(f"Could not load world shapefile: {exc}")
        world_geojson, geojson_id_col = None, "ADM0_A3"

    share_floor = 0.01

    # ── Filter countries by expenditure quartile ───────────────────────────
    quart_col = "quart_exppercapppp"
    # Strip any residual quotes from quartile values
    df_shares[quart_col] = df_shares[quart_col].astype(str).str.strip().str.strip('"')
    df_low = df_shares[df_shares[quart_col].isin(["Q1", "Q2"])]
    df_high = df_shares[df_shares[quart_col].isin(["Q3", "Q4"])]
    sample_shares = {"low_exp": df_low, "high_exp": df_high, "pooled": df_shares}

    # ── Compute tables per sample (only group-relevant countries) ───────────
    all_tables = {}
    for skey in ("low_exp", "high_exp", "pooled"):
        inc, hick, marsh, wpred = build_all_country_tables(
            coefs, sample_shares[skey], skey, floor=share_floor,
        )
        all_tables[skey] = {"income": inc, "hicksian": hick, "marshallian": marsh, "wpred": wpred}

    # ── Observed budget shares (rows=countries, cols=commodities) ────────────
    obs_share_tables = {}
    for skey, df_sub in sample_shares.items():
        ctries = sorted(df_sub["CountryCode"].unique())
        rows = [country_mean_shares(df_sub, cc) for cc in ctries]
        df_obs = pd.DataFrame(rows, index=ctries, columns=COMMODITIES)
        df_obs.index.name = "Country"
        obs_share_tables[skey] = df_obs

    # ── Compute uniform Y-axis ranges ────────────────────────────────────────
    inc_vals = pd.concat([all_tables[s]["income"] for s in all_tables])
    income_ymin = inc_vals.min().min()
    pad_inc = (5 - income_ymin) * 0.05
    income_yrange = [income_ymin - pad_inc, 5]

    price_vals = pd.concat(
        [all_tables[s][k] for s in all_tables for k in ("marshallian", "hicksian")]
    )
    price_yrange = [price_vals.min().min(), price_vals.max().max()]
    pad_pr = (price_yrange[1] - price_yrange[0]) * 0.05
    price_yrange = [price_yrange[0] - pad_pr, price_yrange[1] + pad_pr]

    # ── Population-weighted SVI × 10 by World Bank region ───────────────────
    # Computed once here so both the Staple Vulnerability tab (regional bar
    # chart) and the Regional SVI×10 tab (table) share the same aggregate.
    region_map = load_region_map()
    pop_data = load_population()

    _per_country_blocks = []
    for skey in ("low_exp", "high_exp"):
        _marsh = all_tables[skey]["marshallian"]
        _wpred = all_tables[skey]["wpred"]
        _per_country_blocks.append((_marsh.abs() * _wpred * 10).clip(lower=0))
    svi_per_country = pd.concat(_per_country_blocks)
    # If a country straddles quartiles across ICP rounds, average the two rows.
    svi_per_country = svi_per_country.groupby(level=0).mean()

    _regions = svi_per_country.index.to_series().map(region_map)
    _pops = svi_per_country.index.to_series().map(pop_data)

    unmapped_region = sorted(svi_per_country.index[_regions.isna()].tolist())
    unmapped_pop = sorted(svi_per_country.index[_pops.isna()].tolist())

    _df_w = svi_per_country.copy()
    _df_w["Region"] = _regions
    _df_w["pop"] = _pops
    _df_w = _df_w.dropna(subset=["Region", "pop"])

    _weighted = _df_w[COMMODITIES].mul(_df_w["pop"], axis=0)
    _sum_w = _weighted.groupby(_df_w["Region"]).sum()
    _sum_pop = _df_w.groupby("Region")["pop"].sum()
    regional_svi10 = _sum_w.div(_sum_pop, axis=0)

    _n_countries = _df_w.groupby("Region").size().rename("n_countries")
    regional_svi10 = pd.concat(
        [_n_countries, _sum_pop.rename("total_pop"), regional_svi10],
        axis=1,
    ).sort_index()

    # ── Tabs: Low, High, Pooled, Low vs High, Budget Shares ──────────────────
    # ── Per-country log GDP per capita ────────────────────────────────────
    log_gdp_all = build_country_log_gdp(df_shares)
    log_gdp_low = build_country_log_gdp(df_low) if log_gdp_all is not None else None
    log_gdp_high = build_country_log_gdp(df_high) if log_gdp_all is not None else None

    tab_low, tab_high, tab_pooled, tab_compare, tab_shares, tab_gdp, tab_vuln, tab_cpe, tab_region = st.tabs([
        SAMPLE_LABELS["low_exp"],
        SAMPLE_LABELS["high_exp"],
        SAMPLE_LABELS["pooled"],
        "Low vs High Box Plots",
        "Budget Shares",
        "Elasticities vs GDP",
        "Staple Vulnerability",
        "Price Elast. Heatmap",
        "Regional SVI×10",
    ])

    for tab, skey in [(tab_low, "low_exp"), (tab_high, "high_exp"), (tab_pooled, "pooled")]:
        with tab:
            st.subheader(f"Income Elasticities — {SAMPLE_LABELS[skey]}")
            st.dataframe(all_tables[skey]["income"].style.format("{:.4f}"), use_container_width=True)

            st.subheader(f"Uncompensated Own-Price Elasticities (Marshallian) — {SAMPLE_LABELS[skey]}")
            st.dataframe(all_tables[skey]["marshallian"].style.format("{:.4f}"), use_container_width=True)

            st.subheader(f"Compensated Own-Price Elasticities (Hicksian) — {SAMPLE_LABELS[skey]}")
            st.dataframe(all_tables[skey]["hicksian"].style.format("{:.4f}"), use_container_width=True)

    # ── Low vs High comparison tab ───────────────────────────────────────────
    with tab_compare:
        st.header("Low vs High Expenditure: Elasticity Distributions")

        n_low = len(all_tables["low_exp"]["income"])
        n_high = len(all_tables["high_exp"]["income"])

        # Data-driven y-axis ranges: 2nd–98th percentile + 10% padding
        # so the bulk of the distribution fills the panel without extreme
        # outliers dominating the scale.
        _inc_all = pd.concat([all_tables["low_exp"]["income"],
                               all_tables["high_exp"]["income"]]).values.ravel()
        _inc_all = _inc_all[np.isfinite(_inc_all)]
        _inc_lo, _inc_hi = np.percentile(_inc_all, [1, 99])
        _inc_pad = (_inc_hi - _inc_lo) * 0.12
        income_yrange_fixed = [_inc_lo - _inc_pad, _inc_hi + _inc_pad]

        _pr_all = pd.concat([all_tables["low_exp"]["marshallian"],
                              all_tables["high_exp"]["marshallian"],
                              all_tables["low_exp"]["hicksian"],
                              all_tables["high_exp"]["hicksian"]]).values.ravel()
        _pr_all = _pr_all[np.isfinite(_pr_all)]
        _pr_lo, _pr_hi = np.percentile(_pr_all, [1, 99])
        _pr_pad = (_pr_hi - _pr_lo) * 0.12
        price_yrange_fixed  = [_pr_lo - _pr_pad, _pr_hi + _pr_pad]

        # Colour palette — one colour per commodity, consistent across all panels
        colour_seq = px.colors.qualitative.Plotly
        com_colours = {c: colour_seq[i % len(colour_seq)] for i, c in enumerate(COMMODITIES)}

        # Panel definitions — labels without country counts
        panels = [
            (1, 1, "low_exp",  "income",      "(a) Income Elasticities (Low Income)"),
            (1, 2, "high_exp", "income",      "(b) Income Elasticities (High Income)"),
            (2, 1, "low_exp",  "marshallian", "(c) Uncompensated Own-Price Elasticities (Low Income)"),
            (2, 2, "high_exp", "marshallian", "(d) Uncompensated Own-Price Elasticities (High Income)"),
            (3, 1, "low_exp",  "hicksian",    "(e) Compensated Own-Price Elasticities (Low Income)"),
            (3, 2, "high_exp", "hicksian",    "(f) Compensated Own-Price Elasticities (High Income)"),
        ]

        # Build a single unified 3×2 figure
        fig_grid = make_subplots(
            rows=3, cols=2,
            vertical_spacing=0.10,
            horizontal_spacing=0.06,
        )

        for row, col, skey, ekey, label in panels:
            df_e = all_tables[skey][ekey]
            melted = df_e.reset_index().melt(
                id_vars="Country", var_name="Commodity", value_name="Value",
            )
            # Only show x-tick labels for panel (a): row=1, col=1
            show_x = (row == 1 and col == 1)

            for com in COMMODITIES:
                sub = melted[melted["Commodity"] == com]
                fig_grid.add_trace(
                    go.Box(
                        y=sub["Value"],
                        x=[com] * len(sub),
                        name=com,
                        fillcolor=com_colours[com],
                        marker=dict(size=3, opacity=0.5, color=com_colours[com]),
                        line=dict(width=0.5, color="black"),
                        boxmean=False,
                        showlegend=False,
                    ),
                    row=row, col=col,
                )
                # Overlay mean as a red diamond marker
                mean_val = sub["Value"].mean()
                fig_grid.add_trace(
                    go.Scatter(
                        x=[com], y=[mean_val],
                        mode="markers",
                        marker=dict(symbol="diamond", size=5, color="red"),
                        showlegend=False,
                        hovertemplate=f"{com} mean: %{{y:.3f}}<extra></extra>",
                    ),
                    row=row, col=col,
                )

            # Panel annotation: bold label inside top-centre of each subplot
            ax_idx = (row - 1) * 2 + col
            xdom = f"x{ax_idx} domain" if ax_idx > 1 else "x domain"
            ydom = f"y{ax_idx} domain" if ax_idx > 1 else "y domain"
            fig_grid.add_annotation(
                text=f"<b>{label}</b>",
                x=0.5, xanchor="center",
                y=1.02, yanchor="bottom",
                showarrow=False,
                font=dict(size=11, color="black"),
                xref=xdom,
                yref=ydom,
            )

        # Apply per-panel axis settings in one update_layout call
        axis_updates = {}
        for row, col, *_ in panels:
            ax_idx = (row - 1) * 2 + col
            s = str(ax_idx) if ax_idx > 1 else ""
            y_rng = income_yrange_fixed if row == 1 else price_yrange_fixed
            show_x = (row == 1 and col == 1)
            axis_updates.update({
                f"xaxis{s}_showticklabels": show_x,
                f"xaxis{s}_title_text": "",
                f"xaxis{s}_tickfont_color": "black",
                f"xaxis{s}_tickangle": -45 if show_x else 0,
                f"xaxis{s}_showline": True,
                f"xaxis{s}_linecolor": "black",
                f"xaxis{s}_linewidth": 1,
                f"xaxis{s}_mirror": False,
                f"yaxis{s}_range": y_rng,
                f"yaxis{s}_title_text": "",
                f"yaxis{s}_tickfont_color": "black",
                f"yaxis{s}_gridcolor": "rgba(0,0,0,0.15)",
                f"yaxis{s}_gridwidth": 0.3,
                f"yaxis{s}_showline": True,
                f"yaxis{s}_linecolor": "black",
                f"yaxis{s}_linewidth": 1,
                f"yaxis{s}_mirror": False,
            })

        fig_grid.update_layout(
            **axis_updates,
            height=1150,
            template="plotly_white",
            margin=dict(l=55, r=30, t=40, b=60),
            font=dict(color="black"),
        )

        st.plotly_chart(fig_grid, use_container_width=True)

        # ── Single figure note ──────────────────────────────────────────────
        st.markdown("---")
        st.markdown(
            f"**Figure notes.** Box plots of country-specific elasticities for 11 food commodities "
            f"estimated from the symmetry-restricted Rotterdam demand system (ICP 2017 & 2021). "
            f"The low-income group comprises {n_low} countries in expenditure quartiles Q1–Q2; "
            f"the high-income group comprises {n_high} countries in quartiles Q3–Q4 "
            f"(ranked by per-capita PPP expenditure). "
            "Diamond markers show the mean; the box spans the interquartile range (IQR); "
            "whiskers extend to 1.5 × IQR; points beyond are individual-country outliers.\n\n"
            r"""
**Panels (a)–(b) — Income (expenditure) elasticities:**
$$\eta_{ic} = 1 + \frac{\hat{\beta}_i}{\hat{w}_{ic}}$$
Values above 1 indicate luxury goods; values between 0 and 1 indicate necessities.

**Panels (c)–(d) — Uncompensated (Marshallian) own-price elasticities:**
$$\varepsilon^{M}_{ic} = \frac{\hat{\pi}_{ii}}{\hat{w}_{ic}} - \eta_{ic}\,\hat{w}_{ic}$$
Captures both the substitution and income effects of a price change.

**Panels (e)–(f) — Compensated (Hicksian) own-price elasticities:**
$$\varepsilon^{H}_{ic} = \frac{\hat{\pi}_{ii}}{\hat{w}_{ic}}$$
Isolates the pure substitution effect (utility held constant). Theory requires $\varepsilon^{H}_{ic} \le 0$.

In all formulas, $\hat{\beta}_i$ is the estimated marginal budget-share (income) coefficient, $\hat{\pi}_{ii}$ is the estimated own-price Slutsky coefficient, and $\bar{w}_{ic}$ is the **observed mean** budget share for country $c$ and commodity $i$ (averaged across available ICP rounds). Country-specific variation arises solely from differences in observed budget shares; slope coefficients are common within each income group. Where $\bar{w}_{ic}$ falls below the floor (default 1 %), it is replaced by the group mean and the share vector is renormalised.
"""
        )

    with tab_shares:
        st.subheader("Observed Budget Shares (mean across years) — All Countries")
        st.dataframe(obs_share_tables["pooled"].style.format("{:.4f}"), use_container_width=True)
        st.plotly_chart(
            boxplot_by_commodity(obs_share_tables["pooled"], "Budget Share Dispersion — All Countries"),
            use_container_width=True,
        )

    # ── Elasticities vs GDP tab ──────────────────────────────────────────
    with tab_gdp:
        st.header("Elasticities vs GDP per Capita (PPP)")

        if log_gdp_all is None:
            st.warning(
                "`gdppercapppp` column not found in `country_budget_shares.csv`. "
                "Re-run Section 15 in EViews after adding `gdppercapppp` to the export."
            )
        else:
            sel_commodity = st.selectbox(
                "Select commodity", COMMODITIES, index=0, key="gdp_commodity"
            )

            # Gather data for the 2×2 grid
            gdp_panels = [
                (1, 1, "low_exp",  "income",      log_gdp_low,  "(a) Income Elast. — Low Income"),
                (1, 2, "high_exp", "income",      log_gdp_high, "(b) Income Elast. — High Income"),
                (2, 1, "low_exp",  "marshallian", log_gdp_low,  "(c) Uncompensated Own-Price Elast. — Low Income"),
                (2, 2, "high_exp", "marshallian", log_gdp_high, "(d) Uncompensated Own-Price Elast. — High Income"),
            ]

            # Marker styles: income = black outline/white fill, own-price = red outline/white fill
            marker_income = dict(size=7, color="white", line=dict(color="black", width=1.2))
            marker_price  = dict(size=7, color="white", line=dict(color="red", width=1.2))
            trendline_color = {"income": "black", "marshallian": "red"}

            # Pre-compute uniform y-ranges across low & high for each row
            y_vals_income, y_vals_price = [], []
            for _r, _c, skey, ekey, lgdp, _lbl in gdp_panels:
                if lgdp is None or lgdp.empty:
                    continue
                df_e = all_tables[skey][ekey]
                common = df_e.index.intersection(lgdp.index)
                vals = df_e.loc[common, sel_commodity].values
                if ekey == "income":
                    y_vals_income.extend(vals)
                else:
                    y_vals_price.extend(vals)
            if y_vals_income:
                inc_min, inc_max = min(y_vals_income), max(y_vals_income)
                inc_pad = (inc_max - inc_min) * 0.08 or 0.5
                yrange_income = [inc_min - inc_pad, inc_max + inc_pad]
            else:
                yrange_income = None
            if y_vals_price:
                pr_min, pr_max = min(y_vals_price), max(y_vals_price)
                pr_pad = (pr_max - pr_min) * 0.08 or 0.5
                yrange_price = [pr_min - pr_pad, pr_max + pr_pad]
            else:
                yrange_price = None

            fig_gdp = make_subplots(
                rows=2, cols=2,
                vertical_spacing=0.12,
                horizontal_spacing=0.08,
                subplot_titles=[p[5] for p in gdp_panels],
            )

            for row, col, skey, ekey, lgdp, _label in gdp_panels:
                if lgdp is None or lgdp.empty:
                    continue
                df_e = all_tables[skey][ekey]
                common = df_e.index.intersection(lgdp.index)
                x_vals = lgdp.loc[common].values
                y_vals = df_e.loc[common, sel_commodity].values
                names = [country_names.get(c, c) for c in common]

                mkr = marker_income if ekey == "income" else marker_price
                fig_gdp.add_trace(
                    go.Scatter(
                        x=x_vals, y=y_vals,
                        mode="markers",
                        marker=mkr,
                        text=names,
                        customdata=np.exp(x_vals),
                        hovertemplate="%{text}<br>GDP/cap: $%{customdata:,.0f}<br>Elasticity: %{y:.3f}<extra></extra>",
                        showlegend=False,
                    ),
                    row=row, col=col,
                )

                # Country labels for selected countries
                _label_countries = {'AUS', 'ETH', 'KEN', 'SOM', 'USA', 'HTI', 'LUX', 'IND'}
                _lbl_color = "black"
                for _cc, _x, _y in zip(common, x_vals, y_vals):
                    if _cc in _label_countries and np.isfinite(_x) and np.isfinite(_y):
                        fig_gdp.add_annotation(
                            x=_x, y=_y,
                            text=f"<b>{_cc}</b>",
                            xref=f"x{(row-1)*2+col}" if (row-1)*2+col > 1 else "x",
                            yref=f"y{(row-1)*2+col}" if (row-1)*2+col > 1 else "y",
                            showarrow=True,
                            arrowhead=0,
                            arrowwidth=0.8,
                            arrowcolor=_lbl_color,
                            ax=0, ay=-18,
                            font=dict(size=13, color=_lbl_color),
                            bgcolor="rgba(255,255,255,0.7)",
                            borderpad=1,
                        )

                # OLS trendline
                mask = np.isfinite(x_vals) & np.isfinite(y_vals)
                if mask.sum() > 2:
                    slope, intercept = np.polyfit(x_vals[mask], y_vals[mask], 1)
                    x_line = np.array([x_vals[mask].min(), x_vals[mask].max()])
                    fig_gdp.add_trace(
                        go.Scatter(
                            x=x_line, y=intercept + slope * x_line,
                            mode="lines",
                            line=dict(color=trendline_color[ekey], width=1.5, dash="dash"),
                            showlegend=False,
                            hoverinfo="skip",
                        ),
                        row=row, col=col,
                    )
                    # Equation annotation
                    sign_slope = "+" if slope >= 0 else "−"
                    eq_text = f"<b>y = {intercept:.4f} {sign_slope} {abs(slope):.4f} \u00d7 ln($)</b>"
                    ax_idx = (row - 1) * 2 + col
                    xref = f"x{ax_idx} domain" if ax_idx > 1 else "x domain"
                    yref = f"y{ax_idx} domain" if ax_idx > 1 else "y domain"
                    fig_gdp.add_annotation(
                        text=eq_text,
                        x=0.02, xanchor="left",
                        y=0.02, yanchor="bottom",
                        showarrow=False,
                        font=dict(size=13, color="black"),
                        xref=xref, yref=yref,
                    )

            # Uniform y-ranges per row; cap own-price min at -2
            for col_idx in (1, 2):
                if yrange_income is not None:
                    fig_gdp.update_yaxes(range=yrange_income, row=1, col=col_idx)
                # Own-price panels (c)/(d): let y-scale auto-range

            # Y-axis labels only on left panels (a) and (c)
            fig_gdp.update_yaxes(title_text="Income Elasticity", row=1, col=1)
            fig_gdp.update_yaxes(title_text="Own-Price Elasticity", row=2, col=1)
            fig_gdp.update_yaxes(title_text="", row=1, col=2)
            fig_gdp.update_yaxes(title_text="", row=2, col=2)

            # X-axis labels only on left panels (a) and (c)
            fig_gdp.update_xaxes(title_text="GDP per Capita, PPP ($)", row=1, col=1)
            fig_gdp.update_xaxes(title_text="", row=1, col=2)
            fig_gdp.update_xaxes(title_text="GDP per Capita, PPP ($)", row=2, col=1)
            fig_gdp.update_xaxes(title_text="", row=2, col=2)

            # Convert x-axis ticks from log values to dollar labels
            # Collect all log GDP values to determine nice tick positions
            all_log_vals = []
            for _r, _c, _sk, _ek, lgdp, _lb in gdp_panels:
                if lgdp is not None and not lgdp.empty:
                    all_log_vals.extend(lgdp.values)
            if all_log_vals:
                log_min, log_max = min(all_log_vals), max(all_log_vals)
                # Generate dollar ticks at round numbers
                dollar_ticks = [500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000]
                log_ticks = [np.log(v) for v in dollar_ticks]
                # Filter to range
                valid = [(lt, dt) for lt, dt in zip(log_ticks, dollar_ticks)
                         if log_min - 0.3 <= lt <= log_max + 0.3]
                if valid:
                    tick_vals = [v[0] for v in valid]
                    tick_labels = [f"${v[1]:,.0f}" for v in valid]
                    for r in (1, 2):
                        for c in (1, 2):
                            fig_gdp.update_xaxes(
                                tickmode="array",
                                tickvals=tick_vals,
                                ticktext=tick_labels,
                                row=r, col=c,
                            )

            # Black font for all axis tick labels and titles
            fig_gdp.update_xaxes(
                tickfont=dict(color="black"),
                title=dict(font=dict(color="black")),
                showline=True, linecolor="black", linewidth=1,
                ticks="outside", ticklen=5, tickwidth=1, tickcolor="black",
            )
            fig_gdp.update_yaxes(
                tickfont=dict(color="black"),
                title=dict(font=dict(color="black")),
                showline=True, linecolor="black", linewidth=1,
                ticks="outside", ticklen=5, tickwidth=1, tickcolor="black",
            )

            fig_gdp.update_layout(
                height=800,
                template="plotly_white",
                margin=dict(l=60, r=30, t=60, b=60),
                font=dict(color="black"),
            )

            st.plotly_chart(fig_gdp, use_container_width=True)

            st.markdown(
                f"**Figure notes.** Scatter plots of country-specific **{sel_commodity}** elasticities "
                "against GDP per capita (PPP) on a geometric (log) scale, estimated from the "
                "symmetry-restricted Rotterdam demand system (ICP 2017 & 2021). "
                "Left panels show low-income countries (expenditure quartiles Q1–Q2); "
                "right panels show high-income countries (Q3–Q4). "
                "Dashed lines are OLS trend fits; equations shown in each panel. "
                "Income elasticities (top) measure demand responsiveness to total expenditure; "
                "own-price elasticities (bottom) are uncompensated (Marshallian)."
            )

    # ── Staple Vulnerability tab ────────────────────────────────────────────
    with tab_vuln:
        st.header("Staple Vulnerability Index (SVI)")

        # Commodity selector
        vuln_commodity = st.selectbox(
            "Select commodity",
            COMMODITIES,
            index=0,
            key="vuln_commodity",
        )

        _w_label = r"\bar{w}_{ic}"
        st.markdown(
            f"The **Staple Vulnerability Index (SVI)** measures the expected percentage drop in "
            f"**{vuln_commodity.lower()}** consumption following a 10% rise in its price. "
            "Each country's elasticity uses its own income-group coefficients (Q1–Q2 → low-exp; "
            f"Q3–Q4 → high-exp) combined with the country's **observed** budget share "
            rf"($\{_w_label}$): "
            rf"$\text{{Vulnerability}}_c = |\varepsilon^M_{{ic}}| \times {_w_label} \times 10$"
        )

        # Build SVI row-by-row per group.
        # This avoids pandas index-alignment ambiguity that can arise if any
        # country code appears in both group DataFrames (e.g. a country that
        # straddled Q2/Q3 across the two ICP rounds).
        _svi_rows = []
        for _skey in ("low_exp", "high_exp"):
            _marsh = all_tables[_skey]["marshallian"]
            _wpred = all_tables[_skey]["wpred"]
            _grp   = "Low (Q1\u2013Q2)" if _skey == "low_exp" else "High (Q3\u2013Q4)"
            for _cc in _marsh.index:
                _eps_m = float(_marsh.loc[_cc, vuln_commodity])
                _w_hat = float(_wpred.loc[_cc, vuln_commodity])
                _svi   = abs(_eps_m) * _w_hat
                _svi_rows.append({
                    "CountryCode":  _cc,
                    "CountryName":  country_names.get(_cc, ""),
                    "Region":       region_map.get(_cc, ""),
                    "Population":   pop_data.get(_cc, np.nan),
                    "Group":        _grp,
                    "eps_m":        _eps_m,          # signed Marshallian elasticity
                    "eps_m_abs":    abs(_eps_m),      # |ε^M|
                    "w_hat":        _w_hat,           # observed mean budget share
                    "SVI":          _svi,             # |ε^M| × ŵ
                    "Vulnerability": max(_svi * 10, 0.0),  # SVI × 10
                })

        vuln_df = (
            pd.DataFrame(_svi_rows)
            .sort_values("Vulnerability", ascending=False)
            .reset_index(drop=True)
        )

        # Remap ICP country codes to shapefile WB_A3 codes where they differ
        _code_remap = {
            "RUT": "RUS",  # Russian Federation
            "XKX": "KOS",  # Kosovo
            "BON": "BES",  # Bonaire (BES = Caribbean Netherlands in NE shapefile)
            "BQ1": "BES",  # Bonaire alt code
            "COD": "ZAR",  # Congo, Dem. Rep. 
        }
        vuln_df["CountryCode"] = vuln_df["CountryCode"].replace(_code_remap)

        # Short display names for the bar chart (long official names → readable labels)
        _short_names = {
            "Congo, Dem. Rep.":          "DR Congo",
            "Congo, Rep.":               "Congo",
            "Syrian Arab Republic":      "Syria",
            "Central African Republic":  "Central Africa",
            "Lao PDR":                   "Laos",
            "Korea, Dem. People\u2019s Rep.": "North Korea",
            "Korea, Rep.":               "South Korea",
            "Iran, Islamic Rep.":        "Iran",
            "Egypt, Arab Rep.":          "Egypt",
            "Yemen, Rep.":               "Yemen",
            "Venezuela, RB":             "Venezuela",
            "Kyrgyz Republic":           "Kyrgyzstan",
            "Slovak Republic":           "Slovakia",
            "Russian Federation":        "Russia",
            "United Kingdom":            "UK",
            "United States":             "USA",
            "Tanzania":                  "Tanzania",
            "Gambia, The":               "Gambia",
            "Bahamas, The":              "Bahamas",
            "West Bank and Gaza":        "West Bank & Gaza",
            "Micronesia, Fed. Sts.":     "Micronesia",
            "St. Kitts and Nevis":       "St. Kitts & Nevis",
            "St. Vincent and the Grenadines": "St. Vincent",
            "Trinidad and Tobago":       "Trinidad & Tobago",
            "Bosnia and Herzegovina":    "Bosnia & Herz.",
            "Papua New Guinea":          "Papua NG",
        }

        # ascending sort so plotly renders largest at top (last item = top of y-axis)
        top15 = vuln_df.head(15).sort_values("Vulnerability", ascending=True).copy()
        top15["DisplayName"] = top15["CountryName"].replace(_short_names)

        # ColorBrewer OrRd 9-class sequential scale (perceptually smooth,
        # colorblind-friendly).  Stops are mildly compressed at the low end
        # so high-vulnerability countries receive the strongest reds.
        vuln_colorscale = [
            [0.00, "#fff7ec"],
            [0.18, "#fee8c8"],
            [0.32, "#fdd49e"],
            [0.46, "#fdbb84"],
            [0.60, "#fc8d59"],
            [0.7, "#ef6548"],
            [0.75, "#d7301f"],
            [0.85, "#b30000"],
            [1.00, "#7f0000"],
        ]

        # Anchor to [0, max] so the darkest end of the scale lines up with the
        # actual most-vulnerable country instead of clipping at the 95th pct.
        zmin = 0.0
        zmax = float(vuln_df["Vulnerability"].max())

        # Integer tick values for a cleaner colorbar (e.g. 0%, 1%, 2%, 3%).
        cb_tickvals = list(range(0, int(np.ceil(zmax)) + 1))

        # Map fraction of total figure width
        MAP_FRAC = 0.80
        # Colorbar centre (paper x) — shifted right of map-midpoint so it sits
        # under the visible landmass once the left-side ocean is cropped.
        CB_CENTER_X = MAP_FRAC * 0.62

        fig = make_subplots(
            rows=2, cols=2,
            specs=[
                [{"type": "geo", "rowspan": 2}, {"type": "xy"}],
                [None, {"type": "xy"}],
            ],
            column_widths=[MAP_FRAC, 1.0 - MAP_FRAC],
            # 0.625 × (1 − vertical_spacing 0.04) = 0.60 → top-15 panel = 60% of figure height
            row_heights=[0.7, 0.3],
            horizontal_spacing=0.01,
            vertical_spacing=0.04,
        )

        # ── Panel a: choropleth ──────────────────────────────────────────
        choropleth_kwargs = dict(
            locations=vuln_df["CountryCode"],
            z=vuln_df["Vulnerability"],
            text=vuln_df["CountryName"],
            colorscale=vuln_colorscale,
            zmin=zmin,
            zmax=zmax,
            marker_line_color="white",
            marker_line_width=0.3,
            colorbar=dict(
                orientation="h",
                # shift right of map-midpoint to sit under the visible landmass
                x=CB_CENTER_X,
                xanchor="center",
                y=0.18,
                yanchor="top",
                len=MAP_FRAC * 0.425,
                thickness=14,
                tickvals=cb_tickvals,
                tickformat=".0f",
                ticksuffix="%",
                tickfont=dict(size=16, color="black"),
            ),
            hovertemplate="<b>%{text}</b><br>SVI \u00d7 10 = %{z:.1f}%<extra></extra>",
        )
        if world_geojson is not None:
            choropleth_kwargs["geojson"] = world_geojson
            choropleth_kwargs["featureidkey"] = f"properties.{geojson_id_col}"

        fig.add_trace(go.Choropleth(**choropleth_kwargs), row=1, col=1)

        # ── Panel b: top-15 bar chart, bars coloured by same gradient ────
        x_max = top15["Vulnerability"].max()

        fig.add_trace(
            go.Bar(
                y=top15["DisplayName"].values,
                x=top15["Vulnerability"].values,
                orientation="h",
                text=[f"{v:.1f}%" for v in top15["Vulnerability"].values],
                textposition="outside",
                textfont=dict(size=14, color="black"),
                marker=dict(
                    color=top15["Vulnerability"].values,
                    colorscale=vuln_colorscale,
                    cmin=zmin,
                    cmax=zmax,
                    showscale=False,
                ),
                hovertemplate="%{y}<br>SVI \u00d7 10 = %{x:.1f}%<extra></extra>",
                showlegend=False,
                cliponaxis=False,
            ),
            row=1, col=2,
        )

        # \u2500\u2500 Panel c: regional bar chart, same colour scale as panels a & b \u2500\u2500
        _reg_series = (
            regional_svi10[vuln_commodity]
            .sort_values(ascending=True)
        )
        _reg_xmax = float(_reg_series.max()) if len(_reg_series) else 1.0
        fig.add_trace(
            go.Bar(
                y=_reg_series.index.tolist(),
                x=_reg_series.values,
                orientation="h",
                text=[f"{v:.1f}%" for v in _reg_series.values],
                textposition="outside",
                textfont=dict(size=14, color="black"),
                marker=dict(
                    color=_reg_series.values,
                    colorscale=vuln_colorscale,
                    cmin=zmin,
                    cmax=zmax,
                    showscale=False,
                ),
                hovertemplate="%{y}<br>SVI \u00d7 10 = %{x:.1f}%<extra></extra>",
                showlegend=False,
                cliponaxis=False,
            ),
            row=2, col=2,
        )

        fig.update_geos(
            projection_type="natural earth",
            showland=True,
            landcolor="#d9d9d9",
            showocean=True,
            oceancolor="white",
            showcoastlines=True,
            coastlinecolor="white",
            coastlinewidth=0.4,
            showframe=False,
            showcountries=False,
            bgcolor="white",
            # Crop empty Pacific/Arctic margins so the inhabited landmass
            # fills the panel and pulls the right edge closer to the bars.
            # 175°E keeps New Zealand visible; trims empty east Pacific.
            lonaxis_range=[-135, 175],
            lataxis_range=[-60, 85],
            # Constrain map to top 78% of left column so the colorbar/legend
            # can sit inside the plot area below it. This lets the right-column
            # bars (which span the full plot area) reach down to match the
            # map + colorbar + legend total height on the left.
            domain=dict(x=[0, MAP_FRAC], y=[0.22, 1.0]),
        )

        fig.update_xaxes(
            showticklabels=False,
            showgrid=False,
            zeroline=False,
            range=[0, x_max * 1.22],
            row=1, col=2,
        )
        fig.update_yaxes(
            tickfont=dict(size=15, color="black"),
            showline=False,
            ticks="",
            # ascending sort → largest value is last → appears at top by default
            # Explicit domain → bars span 82% of figure height (top at 1.0,
            # bottom at 0.18); 70/30 split with regional, gap 0.08.
            domain=[0.482, 1.0],
            row=1, col=2,
        )

        # Regional panel axes (row 2, col 2) — share x-range with top-15 panel
        fig.update_xaxes(
            showticklabels=False,
            showgrid=False,
            zeroline=False,
            range=[0, x_max * 1.22],
            row=2, col=2,
        )
        fig.update_yaxes(
            tickfont=dict(size=14, color="black"),
            showline=False,
            ticks="",
            domain=[0.18, 0.402],
            row=2, col=2,
        )

        # ── Annotations ──────────────────────────────────────────────────
        fig.add_annotation(
            text="<b>a</b>",
            x=0.0, xanchor="left", xref="paper",
            y=1.04, yanchor="bottom", yref="paper",
            showarrow=False, font=dict(size=16, color="black"),
        )
        fig.add_annotation(
            text="<b>b</b>  Top 15 most vulnerable economies",
            x=MAP_FRAC + 0.02, xanchor="left", xref="paper",
            y=1.04, yanchor="bottom", yref="paper",
            showarrow=False, font=dict(size=15, color="black"),
        )
        # fig.add_annotation(
        #     text="<b>c</b>  Population-weighted SVI × 10 by World Bank region",
        #     x=MAP_FRAC + 0.02, xanchor="left", xref="paper",
        #     y=0.37, yanchor="bottom", yref="paper",
        #     showarrow=False, font=dict(size=12, color="black"),
        # )

        # "less vulnerable" / "more vulnerable" labels under the colorbar
        cb_half = MAP_FRAC * 0.425 / 2
        fig.add_annotation(
            text="<i>less vulnerable</i>",
            x=CB_CENTER_X - cb_half, xanchor="left", xref="paper",
            y=0.10, yanchor="top", yref="paper",
            showarrow=False, font=dict(size=15, color="#e67e22"),
        )
        fig.add_annotation(
            text="<i>more vulnerable</i>",
            x=CB_CENTER_X + cb_half, xanchor="right", xref="paper",
            y=0.10, yanchor="top", yref="paper",
            showarrow=False, font=dict(size=15, color="#b30000"),
        )

        # Not-in-ICP-sample legend — single annotation with inline grey square
        fig.add_annotation(
            text="<span style='color:#aaaaaa'>&#9632;</span>"
                 "<span style='color:#555555'> Not in ICP sample / data unavailable</span>",
            x=CB_CENTER_X, xanchor="center", xref="paper",
            y=0.04, yanchor="top", yref="paper",
            showarrow=False, font=dict(size=15),
        )

        fig.update_layout(
            height=780,
            template="plotly_white",
            paper_bgcolor="white",
            margin=dict(l=0, r=90, t=40, b=30),
            font=dict(color="black"),
        )

        # Toolbar camera button → high-res PNG (no kaleido required)
        st.plotly_chart(fig, use_container_width=True, config={
            "toImageButtonOptions": {
                "format":   "png",
                "filename": f"staple_vulnerability_{vuln_commodity.lower().strip()}",
                "width":    3200,
                "height":   1900,
                "scale":    3,
            },
            "displayModeBar": True,
        })

        # ── Interactive HTML download (no extra packages) ─────────────────
        _html = fig.to_html(include_plotlyjs="cdn", full_html=True)
        st.download_button(
            label=f"Download interactive figure (.html) — {vuln_commodity}",
            data=_html.encode("utf-8"),
            file_name=f"staple_vulnerability_{vuln_commodity.lower().strip()}.html",
            mime="text/html",
        )

        st.caption(
            "**Panel (c).** Population-weighted regional aggregation of SVI × 10 across all "
            "countries in each World Bank region (matches the *Regional SVI×10* tab). "
            + (f"Excluded (no WB region mapping): {', '.join(unmapped_region)}. "
               if unmapped_region else "")
            + (f"Excluded (no population data): {', '.join(unmapped_pop)}."
               if unmapped_pop else "")
        )

        # ── SVI decomposition table ───────────────────────────────────────
        st.subheader(f"{vuln_commodity} Vulnerability Index — All Countries")
        _svi_disp = vuln_df[
            ["CountryName", "CountryCode", "Region", "Population", "Group",
             "eps_m", "eps_m_abs", "w_hat", "SVI", "Vulnerability"]
        ].copy()
        _svi_disp.index = range(1, len(_svi_disp) + 1)
        _svi_disp.index.name = "Rank"
        _svi_disp = _svi_disp.rename(columns={
            "CountryName":  "Country",
            "CountryCode":  "Code",
            "eps_m":        "\u03b5\u1d39 (Marshallian)",
            "eps_m_abs":    "|\u03b5\u1d39| (abs)",
            "w_hat":        "\u0175 (obs. share)",
            "SVI":          "SVI",
            "Vulnerability": "SVI \u00d7 10 (%)",
        })
        st.dataframe(
            _svi_disp.style.format({
                "Population":                  "{:,.0f}",
                "\u03b5\u1d39 (Marshallian)": "{:.4f}",
                "|\u03b5\u1d39| (abs)":       "{:.4f}",
                "\u0175 (obs. share)":         "{:.4f}",
                "SVI":                         "{:.4f}",
                "SVI \u00d7 10 (%)":           "{:.2f}",
            }, na_rep=""),
            use_container_width=True,
        )

        n_low_v = len(all_tables["low_exp"]["marshallian"])
        n_high_v = len(all_tables["high_exp"]["marshallian"])
        n_total_v = n_low_v + n_high_v
        st.caption(
            f"**Figure note.** SVI is defined as the product of a country's estimated own-price elasticity "
            f"of {vuln_commodity.lower()} (in absolute value, |\u0113\u0302\u1d62\u1d62|) and its observed mean "
            f"{vuln_commodity.lower()} budget share (\u0175\u1d62\u1d9c). "
            f"SVI integrates two distinct welfare-relevant dimensions \u2014 behavioural sensitivity and budget "
            f"exposure \u2014 into a single country-level indicator of vulnerability to {vuln_commodity.lower()}-price shocks. "
            "Conceptually, SVI corresponds to the behavioural-response coefficient in the second-order Taylor "
            "expansion of the compensating variation under a price rise (cf. Deaton\u00a01989; Ivanic\u00a0&\u00a0Martin\u00a02008). "
            "Unlike the full compensating variation, SVI does not depend on a specified shock magnitude, making it "
            "a demand-system property directly comparable across countries. "
            f"For interpretation, SVI\u202f\u00d7\u202f10 approximates the percent loss of real food budget from a 10% "
            f"{vuln_commodity.lower()}-price rise. "
            f"**(a)** Choropleth map of SVI\u202f\u00d7\u202f10 across {n_total_v} ICP economies; darker red indicates "
            "higher vulnerability. Grey denotes economies not in the ICP sample or with unavailable data. "
            f"**(b)** Top 15 most vulnerable economies, ranked by SVI\u202f\u00d7\u202f10. "
            f"**(c)** Population-weighted SVI\u202f\u00d7\u202f10 aggregated by World Bank region. "
            f"Elasticities are country-specific: low-expenditure coefficients (ICP quartiles Q1\u2013Q2, "
            f"n\u2009=\u2009{n_low_v}) for Q1\u2013Q2 countries; high-expenditure coefficients "
            f"(Q3\u2013Q4, n\u2009=\u2009{n_high_v}) for Q3\u2013Q4 countries. "
            "Budget shares are observed country mean values from the ICP data."
        )

        # Download vulnerability summary + SVI decomposition (observed shares).
        buf_vuln = io.BytesIO()
        with pd.ExcelWriter(buf_vuln, engine="openpyxl") as _wv:
            _svi_rows_dl = []
            for _sk in ("low_exp", "high_exp"):
                _, _, _marsh_dl, _wpred_dl = build_all_country_tables(
                    coefs, sample_shares[_sk], _sk, floor=share_floor,
                )
                _grp_dl = "Low (Q1\u2013Q2)" if _sk == "low_exp" else "High (Q3\u2013Q4)"
                for _cc in _marsh_dl.index:
                    _eps_dl = float(_marsh_dl.loc[_cc, vuln_commodity])
                    _w_dl   = float(_wpred_dl.loc[_cc, vuln_commodity])
                    _svi_dl = abs(_eps_dl) * _w_dl
                    _svi_rows_dl.append({
                        "CountryCode":  _cc,
                        "CountryName":  country_names.get(_cc, ""),
                        "Group":        _grp_dl,
                        "eps_M (Marshallian)": _eps_dl,
                        "|eps_M| (abs)": abs(_eps_dl),
                        "w (observed share)": _w_dl,
                        "SVI":          _svi_dl,
                        "SVI x 10 (%)": max(_svi_dl * 10, 0.0),
                    })
            _df_dl = (
                pd.DataFrame(_svi_rows_dl)
                .sort_values("SVI x 10 (%)", ascending=False)
                .reset_index(drop=True)
            )
            _df_dl.index = range(1, len(_df_dl) + 1)
            _df_dl.index.name = "Rank"
            _df_dl.to_excel(_wv, sheet_name="SVI")
        st.download_button(
            label=f"Download {vuln_commodity} SVI decomposition (.xlsx)",
            data=buf_vuln.getvalue(),
            file_name=f"SVI_decomposition_{vuln_commodity.lower().strip()}.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )

        # ── Decomposition download ──────────────────────────────────────────
        # 8 sheets per income group (Low / High), using observed shares.
        # Sheet naming: {Low|High} {quantity}
        #   w_raw        — budget share before floor adjustment
        #   w_adj        — budget share after floor & renormalisation
        #   pi_ii        — group-level own-price Slutsky coefficient
        #   beta         — group-level income coefficient
        #   Hicksian     — ε^H = π_ii / w_adj
        #   IncElast     — η   = 1 + β / w_adj
        #   IncEffect    — η × w_adj
        #   Marshallian  — ε^M = ε^H − η × w_adj
        buf_decomp = io.BytesIO()
        with pd.ExcelWriter(buf_decomp, engine="openpyxl") as wx:
            for skey in ("low_exp", "high_exp"):
                pfx = "Low" if skey == "low_exp" else "High"
                beta_g    = coefs[skey]["beta"]
                pi_diag_g = np.diag(coefs[skey]["pi"])
                w_bar_g   = coefs[skey]["w_bar"]
                df_sub    = sample_shares[skey]
                countries_g = sorted(df_sub["CountryCode"].unique())

                rows_w_raw, rows_w_adj = [], []
                rows_pi,    rows_beta  = [], []
                rows_eps_h, rows_eta   = [], []
                rows_inc,   rows_eps_m = [], []

                for cc in countries_g:
                    w_raw = country_mean_shares(df_sub, cc)
                    w_adj = apply_share_floor(w_raw, w_bar_g, floor=share_floor)
                    eta        = 1.0 + beta_g / w_adj
                    eps_h      = pi_diag_g / w_adj
                    income_eff = eta * w_adj
                    eps_m      = eps_h - income_eff
                    name = country_names.get(cc, cc)

                    def _row(vals, cc=cc, name=name):
                        r = {"CountryCode": cc, "CountryName": name}
                        r.update(zip(COMMODITIES, vals))
                        return r

                    rows_w_raw.append(_row(w_raw))
                    rows_w_adj.append(_row(w_adj))
                    rows_pi.append(_row(pi_diag_g))
                    rows_beta.append(_row(beta_g))
                    rows_eps_h.append(_row(eps_h))
                    rows_eta.append(_row(eta))
                    rows_inc.append(_row(income_eff))
                    rows_eps_m.append(_row(eps_m))

                for data, sname in [
                    (rows_w_raw,  f"{pfx} w_raw"),
                    (rows_w_adj,  f"{pfx} w_adj"),
                    (rows_pi,     f"{pfx} pi_ii"),
                    (rows_beta,   f"{pfx} beta"),
                    (rows_eps_h,  f"{pfx} Hicksian"),
                    (rows_eta,    f"{pfx} IncElast"),
                    (rows_inc,    f"{pfx} IncEffect"),
                    (rows_eps_m,  f"{pfx} Marshallian"),
                ]:
                    pd.DataFrame(data).to_excel(wx, sheet_name=sname, index=False)

        st.download_button(
            label="Download Marshallian elasticity decomposition (.xlsx)",
            data=buf_decomp.getvalue(),
            file_name="marshallian_decomposition.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )

    # ── Cross-Price Elasticity Heatmap tab ─────────────────────────────────
    with tab_cpe:
        st.header("Cross-Price Elasticity Heatmaps")
        st.markdown(
            "_Symmetry-constrained Rotterdam Demand System · SUR estimation · "
            "Wild residual bootstrap standard errors_"
        )
        render_cpe_heatmaps()

    # ── Regional SVI×10 tab ────────────────────────────────────────────────
    with tab_region:
        st.header("Population-weighted SVI × 10 by World Bank Region")
        st.markdown(
            "Regional aggregates of the country-specific SVI × 10 index, weighted by "
            "population (mean across ICP rounds). Each country uses its own income-group "
            "Marshallian elasticity (Q1–Q2 → low-exp; Q3–Q4 → high-exp) combined with its "
            "observed mean budget share. Region grouping follows the World Bank classification."
        )

        fmt_map = {c: "{:.3f}" for c in COMMODITIES}
        fmt_map["total_pop"] = "{:,.0f}"
        fmt_map["n_countries"] = "{:.0f}"
        st.dataframe(
            regional_svi10.style.format(fmt_map),
            use_container_width=True,
        )

        st.caption(
            "**Notes.** Cell values are population-weighted regional SVI × 10 for each commodity, "
            "computed as $\\sum_c \\text{pop}_c \\cdot \\text{SVI}_{ic} \\cdot 10 / \\sum_c \\text{pop}_c$ "
            "where the sum is over countries $c$ in the region. Population is the mean across "
            "available ICP rounds (2017 & 2021)."
        )

        if unmapped_region:
            st.warning(
                f"**{len(unmapped_region)} countries unmapped to a World Bank region** "
                f"(excluded from regional aggregates): {', '.join(unmapped_region)}"
            )
        if unmapped_pop:
            st.warning(
                f"**{len(unmapped_pop)} countries missing population data** "
                f"(excluded from regional aggregates): {', '.join(unmapped_pop)}"
            )

        # Download
        buf_reg = io.BytesIO()
        with pd.ExcelWriter(buf_reg, engine="openpyxl") as _wr:
            regional_svi10.to_excel(_wr, sheet_name="Regional SVIx10")
        st.download_button(
            label="Download regional SVI×10 (.xlsx)",
            data=buf_reg.getvalue(),
            file_name="regional_svi10.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )

    # ── Excel Download ──────────────────────────────────────────────────────
    st.markdown("---")
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as writer:
        for skey, label in [("low_exp", "Low"), ("high_exp", "High"), ("pooled", "Pooled")]:
            _insert_country_name(all_tables[skey]["income"], country_names).to_excel(
                writer, sheet_name=f"{label} Income")
            _insert_country_name(all_tables[skey]["marshallian"], country_names).to_excel(
                writer, sheet_name=f"{label} Marshallian")
            _insert_country_name(all_tables[skey]["hicksian"], country_names).to_excel(
                writer, sheet_name=f"{label} Hicksian")
        _insert_country_name(obs_share_tables["pooled"], country_names).to_excel(
            writer, sheet_name="Budget Shares")
        # Country-to-group mapping sheet
        mapping_rows = []
        for cc in sorted(df_shares["CountryCode"].unique()):
            q = df_shares.loc[df_shares["CountryCode"] == cc, quart_col].iloc[0]
            group = "Low Expenditure" if q in ("Q1", "Q2") else "High Expenditure"
            mapping_rows.append({
                "Country": cc,
                "CountryName": country_names.get(cc, ""),
                "Quartile": q,
                "Group": group,
            })
        pd.DataFrame(mapping_rows).to_excel(writer, sheet_name="Country Groups", index=False)

    st.download_button(
        label="Download all elasticities (.xlsx)",
        data=buf.getvalue(),
        file_name="country_elasticities.xlsx",
        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
    )


if __name__ == "__main__":
    main()
