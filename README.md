# Income and price elasticities of food items across the globe

Replication package for the paper *"Income and price elasticities of food items across the globe"*.

## Overview

This folder contains everything needed to replicate the paper's results. The workflow has two steps:

1. **EViews** — estimate a Rotterdam demand system on pooled ICP food-consumption data (years 2017 and 2021), separately for the low-expenditure and high-expenditure sub-samples and for the pooled sample. Run `rotterdam_pooled_icp.prg` against the workfile `raw_data_pooled_icp.wf1`. The program exports CSV files containing estimated coefficients, country budget shares, and Hicksian/Marshallian cross-price-elasticity matrices with bootstrap standard errors.
2. **Python (Streamlit)** — load those CSVs into `country_specific_elast_and_figures.py` to compute country-specific income and own-price elasticities, generate figures (distribution plots, scatters, choropleth maps of the Staple Vulnerability Index, cross-price elasticity heatmaps) and downloadable Excel tables.

## Folder contents

- `rotterdam_pooled_icp.prg` — EViews program: estimates the Rotterdam demand system and exports CSV outputs.
- `raw_data_pooled_icp.wf1` — EViews workfile with the ICP country-level food panel (prices, quantities, budget shares, expenditure, GDP per capita PPP, population) for 2017 and 2021.
- `country_specific_elast_and_figures.py` — Streamlit app for elasticity calculations and figures.
- `requirements.txt` — Python dependencies for the Streamlit app.
- `World_bank_country_region_grouping.csv` — country-code → World Bank region / economy-name lookup.
- `ne_110m_admin_0_countries.{shp,shx,dbf,prj,cpg,VERSION.txt,README.html}` — Natural Earth Admin-0 country boundaries (v5.1.1) used for the choropleth map.

## Requirements

- **EViews 14** (or later), Windows — for Step 1.
- **Python 3.9+** with the packages listed in `requirements.txt` — for Step 2.

## How to replicate

### Step 1 — EViews estimation

1. Open EViews and open `raw_data_pooled_icp.wf1`.
2. Set EViews' working directory to this folder (so the CSV outputs land here).
3. Run `rotterdam_pooled_icp.prg` (File → Run Program… → select the file).
4. The `nboot_run` scalar at the top of the program controls bootstrap iterations:
   - `nboot_run = 1000` — used for the paper's published standard errors (approx 12 hours runtime).
5. After the run, the following CSVs will be written into this folder:
   - `symmetry_coefs_low_exp.csv`, `symmetry_coefs_high_exp.csv`, `symmetry_coefs_pooled.csv` — α, β, π and mean budget shares.
   - `country_budget_shares.csv`, `group_mean_shares.csv` — country-level and group-mean budget shares.
   - `hicksian_cpe_compensated_{pooled,low_exp,high_exp}.csv` and matching `hicksian_cpe_se_compensated_*.csv` — Hicksian cross-price elasticity matrices and bootstrap SEs.
   - `marshallian_cpe_uncompensated_{pooled,low_exp,high_exp}.csv` and matching `marshallian_cpe_se_uncompensated_*.csv` — Marshallian counterparts.
   - `other_data.csv`.

### Step 2 — Run the Streamlit app

The app reads the CSVs above from its own folder (`DATA_DIR` is the script's parent directory), so keep them alongside `country_specific_elast_and_figures.py`.

1. *(Recommended)* create and activate a virtual environment:
   - Windows:
     ```
     python -m venv .venv
     .venv\Scripts\activate
     ```
   - macOS / Linux:
     ```
     python3 -m venv .venv
     source .venv/bin/activate
     ```
2. Install dependencies:
   ```
   pip install -r requirements.txt
   ```
3. Launch the app:
   ```
   streamlit run country_specific_elast_and_figures.py
   ```
4. Streamlit prints a local URL (default `http://localhost:8501`). Open it in a browser to use the interactive dashboard.


## Data attribution

Country boundaries: [Natural Earth](https://www.naturalearthdata.com/) Admin-0 Countries, version 5.1.1 (public domain).
