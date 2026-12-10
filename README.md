# Mapping the Destruction of Mariupol with Sentinel-1 Radar

Final project for GIS 5040 (Introduction to Remote Sensing), by Reese Dellios.

Russian forces besieged Mariupol, Ukraine, from 24 February 2022. The last defenders at the Azovstal steelworks surrendered on 20 May. Independent damage counts for the city relied on commercial high-resolution imagery, which is slow and costly. This project tests whether **free Sentinel-1 radar imagery** can map that damage instead. Radar can see through cloud and smoke, and Sentinel-1 passes over on a fixed schedule. The analysis runs entirely in Google Earth Engine.

![Study area: built-up Mariupol with the three study zones](figures/study_area.jpg)

## Key results

![Radar-flagged change in a war-free year (2021) and during the siege (2022)](figures/damage_2021_vs_2022.jpg)

**Share of built-up area flagged**, 24 Feb – 20 May, siege year vs. the same dates a year earlier:

| Zone | 2022 (siege) | 2021 (no war) | Difference |
|---|---|---|---|
| Azovstal | 44.8% | 17.8% | +27.0 points |
| City center | 31.8% | 10.5% | +21.4 points |
| Livoberezhnyi | 23.5% | 7.7% | +15.8 points |
| Whole study area | 30.3% | 12.6% | +17.7 points |

**Validation against UNOSAT damage assessments** (5,660 buildings in Livoberezhnyi and Zhovtnevyi):

| UNOSAT imagery | Radar window | UNOSAT-damaged buildings flagged | UNOSAT-undamaged buildings flagged | Same window in 2021 |
|---|---|---|---|---|
| 14 Mar 2022 (WorldView-2) | 24 Feb – 14 Mar | 95 of 667 (14%) | 1,203 of 4,857 (25%) | 21% |
| 7–12 May 2022 (WorldView-3) | 24 Feb – 12 May | 1,741 of 5,392 (32%) | n/a: none left undamaged | 10% |

**What this shows**

- By the end of the siege, the method flagged 30% of built-up Mariupol, against 13% for the same dates in a war-free year. Azovstal and the city center show the largest war signal.
- By May, it caught a third of the buildings UNOSAT found damaged, about three times the war-free background rate.
- In mid-March, it flagged undamaged buildings more often than damaged ones. So early in the siege, with only a few post-invasion images, it couldn't tell them apart.
- Month-by-month spread couldn't be measured reliably: ordinary early-spring change (thaw, soil moisture) was as large as the war signal.

## Method

The script ports the **Pixel-Wise T-Test (PWTT)** from Ollie Ballinger's [`pwtt` Python package](https://github.com/oballinger/PWTT) to the Earth Engine Code Editor (JavaScript), keeping the package defaults:

1. **Data:** Sentinel-1 GRD (`COPERNICUS/S1_GRD_FLOAT`), IW mode, VV and VH, orbit tracks 43 and 116 (ascending) and 94 (descending).
2. **Preprocessing:** a Lee speckle filter on each image (3×3 window, ENL = 5), then natural log.
3. **Change test:** for each pixel and orbit track, a Welch t-test compares a baseline year (24 Feb 2021 – 23 Feb 2022) with the siege window. Each pixel is only ever compared with itself, from the same viewing angle.
4. **Combining tracks:** a Stouffer combination, weighted by √(degrees of freedom).
5. **Smoothing:** a 10 m Gaussian focal median, then 50/100/150 m multi-scale smoothing.
6. **Damage threshold:** T > 3.3. This is the package default, fixed in advance and **not tuned** to the validation data.

**One deliberate change from the package:** the built-up mask is ESA WorldCover 2021 (class 50, built-up) instead of Dynamic World's "built" probability > 0.1.

**What I added:**

- **Date-matched validation.** Each UNOSAT label set is compared with a radar window that ends on its imagery date. A building counts as flagged when the mean T within 10 m of its UNOSAT point is above 3.3. Both detections and false alarms are counted.
- **Placebo test.** The same method runs one year earlier (baseline 24 Feb 2020 – 23 Feb 2021, "siege" windows in spring 2021), when no building was war-damaged, so every flag is a false alarm. Only Sentinel-1A images are used for 2021. Sentinel-1B failed in December 2021, so this gives 2021 the same 12-day revisit as 2022.
- **Zone comparison** across Livoberezhnyi (east bank), the city center and Azovstal.

## Limitations

- Radar measures change in surface structure, not damage itself, so season, soil moisture and thaw also show up as change.
- Only one war-free year was tested. With Sentinel-1B gone, each track had only 7 images during the siege, 2–3 per month.
- Azovstal has zone statistics but no validation: UNOSAT labels for Azovstal were not used.
- The 2021 percentages and 2021 false-alarm rates in the tables were summarized from the script's exported CSVs (`placeboA_zone_flagged`, `placeboA_buildings`) after the run, not printed by the script.

## How to run

1. Open the [Earth Engine Code Editor](https://code.earthengine.google.com/) and paste in `mariupol_pwtt.js`.
2. **UNOSAT labels:** download UNOSAT's Mariupol building damage assessment for Livoberezhnyi and Zhovtnevyi (12 May 2022 product, on the [Humanitarian Data Exchange](https://data.humdata.org/)). Upload the damage-assessment points and the AOI layer as table assets (Assets → New → Shape files). Then set `LIVO_POINTS` and `LIVO_AOI` to your asset IDs. The IDs in the script point to my own private assets.
3. Run. Read the Console top to bottom: image counts, class histograms, then detection and false-alarm rates.
4. Start the exports in the Tasks tab. GeoTIFFs (UTM 37N, 10 m), CSVs and GeoJSON are saved to a `Mariupol_PWTT` folder in Google Drive.

## Data sources

- Copernicus Sentinel-1 SAR GRD (ESA), via Google Earth Engine. Contains modified Copernicus Sentinel data (2020–2022).
- ESA WorldCover 10 m 2021 v200, via Google Earth Engine
- UNOSAT (2022), Mariupol building damage assessment, Livoberezhnyi and Zhovtnevyi districts, via the Humanitarian Data Exchange (not included in this repository)
- Human Rights Watch, SITU Research and Truth Hounds (2024), *A City Devastated: Documenting Loss in Mariupol* (background)

## Credit

The PWTT method and the original Python code are Ollie Ballinger's. This repository is a JavaScript port with additions, written for a course project.

> Ballinger, O. (2025). Open access battle damage detection via Pixel-Wise T-Test on Sentinel-1 imagery. *Remote Sensing of Environment*, 331, 115025. https://doi.org/10.1016/j.rse.2025.115025
