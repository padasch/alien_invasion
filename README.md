# Robinia addition, precipitation exclusion and stand mixing

Reproduce the data figures and model summaries for the beech and holm oak experiment. The analysis runs entirely in R and uses twelve [cleaned data tables](#measurement-guide).

## Run analysis

1. Install R 4.5.2. Open alien_invasion.Rproj in RStudio with a fresh R session.
2. Open run_all.R and click Source. The first run needs internet access to install the package versions in renv.lock. On systems without R package binaries, the R build tools and the system libraries for graphics and fonts may also be needed.
3. Follow the progress in the console. The plant models run one at a time. The final check verifies 19 figures, 35 fitted models and the 24 points in Fig. 6.

From a terminal in this directory, the equivalent command is

    Rscript --vanilla run_all.R

## Find the results

| Folder | Contents |
| --- | --- |
| output/main | Figs. 2–6 |
| output/si | Figs. S1–S10 and S12–S14 |
| output/si/tables | Table S1 in HTML and CSV, plus unrounded model metrics |
| output/si/note_s1 | Fig. N1 and the soil comparisons in Note S1 |
| output/data | Derived observations, treatment estimates, confidence intervals and plotting data |
| output/models | Saved fits for the 35 models |

Fig. 1 shows the experimental layout and Fig. S11 contains photographs. See the paper and supplement for those two items.

## Follow one result

Open scripts/01_prepare.R to see how height and diameter become shoot biomass. The scripts in scripts/models fit the models once. For example, 03_plants.R writes plant_overall.csv for Fig. 4 and plant_temporal.csv for Fig. 5. The file scripts/functions/factorial_effects.R explains how the comparisons are calculated. Models use unrounded estimates. The Fig. 4 labels follow the rounding used in the paper.

To redraw an individual figure, start a fresh R session in the project and source its file under scripts/figures. Each file lists its inputs at the top. For example, fig_06.R reads the cleaned measurements directly.

## Measurement guide

The cleaned tables are in [data/clean](data/clean). Dates use YYYY-MM-DD. An empty field or `NA` means no measurement. A recorded zero is a value. Use `tree_id` to match observations to `meta_tree` and `boxlabel` to match trees and water measurements to `meta_box`.

### Planting and treatments

- `meta_tree.csv` lists the 792 saplings. `treelabel` describes the planting position. Species codes are fagus (European beech), quercus (holm oak) and robinia (black locust).
- `meta_box.csv` lists the 72 containers. For example, b1-p1-c2 identifies block 1, roof 1 and container 2. Four containers share a roof. `species_mix` describes the actual planting.
- `precipitation` distinguishes `control` from `drought` (precipitation exclusion). `robinia` distinguishes `without-robinia` from `with-robinia`. The field `culture` distinguishes `mono` (monoculture) from `mixed` (mixed native stand).
- `soiltype` identifies the source of the forest soil. `inoc-robinia` is the reference and `inoc-beech` is the other soil. This factor is separate from planting live Robinia.

### Tree measurements

| File | Fields and units |
| --- | --- |
| `tree_growth.csv` | `field` identifies height in cm or basal diameter in mm. `value` is the measurement on the original date. |
| `harvest_masses.csv` | `shoot_biomass` and `root_biomass` are dry masses in g after subtracting bag mass. Both are available for 255 trees. |
| `spring_dates.csv` | `Stage1` to `Stage4` give the observed dates of successive spring stages. |
| `tree_condition.csv` | `score` runs from 1 (very good) to 4 (dead), including half scores. The time series reverses this scale and displays vitality from 0 to 100%. |
| `tree_chlorophyll.csv` | `chl` is the growing-season SPAD reading. |
| `tree_quantum_yield.csv` | `qy` is Fv/Fm, a dimensionless fraction. |
| `tree_senescence.csv` | `percent_senesced` is the senesced canopy percentage. `chl1` and `chl2` are autumn SPAD readings on green leaves. Only beech was assessed. |

### Water and weather

- `box_soilwater.csv` gives topsoil volumetric water content (`swc`, %) by container.
- `swp_daily.csv` gives median lower-substrate soil water potential (`swp_kpa`, kPa) in 24 containers in block 2.
- `weather_daily.csv` gives daily mean air temperature measured on site (`air_temp`, °C) and daily precipitation (`precip_mm`, mm) from [MeteoSwiss Waldegg](https://data.geo.admin.ch/ch.meteoschweiz.ogd-smn-precip/wag/ogd-smn-precip_wag_t_historical_2020-2029.csv) or, for 13–15 July 2025, [WSL LWF, Uitikon Freiland](https://lwf.wsl.ch/en/daten/). `gauge` identifies the precipitation station for each UTC day.

## Licences and citation

The code is available under the MIT licence. CC BY 4.0 covers the original study data and the Waldegg precipitation records (source: MeteoSwiss). See [LICENSE](LICENSE) for details.

If you use these measurements in research, please cite the dataset and the associated publication.
