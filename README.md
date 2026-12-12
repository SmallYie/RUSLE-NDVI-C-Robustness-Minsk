# RUSLE soil erosion in the Minsk Region, Belarus

**[Download Supplementary Material S1 (ZIP)](https://codeload.github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/zip/45c51b25e1e70b7b1f59089e0b673b1f9f382213)** · [Browse the data and code](ITA605/S1/) · [Download Figures 1 and 6](ITA605/ITA605_Figures_1_6.zip?raw=true)

Bochao Zhao. *Scale-dependent Propagation of NDVI-C Parameterization Uncertainty in Regional RUSLE Soil-erosion Modeling: Evidence from the Minsk Region, Belarus*. **Innovation & Technology Advances**. Accepted manuscript, ITA 605.

The study compares two ways of converting the 2024 annual median Sentinel-2 NDVI into the cover-management factor C. The van der Knijff (VDK) and Linear scenarios share the same rainfall erosivity, soil erodibility, terrain and support-practice factors. The comparison covers 14,753.21 km² of mapped mineral soils in 22 districts, or 36.89% of the region. Areas outside this domain have no modeled estimate.

## Files for the accepted article

| Material | Contents |
| --- | --- |
| [Supplementary Material S1](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/tree/45c51b25e1e70b7b1f59089e0b673b1f9f382213/S1) | Fixed set of 29 files, with [run settings and data definitions](ITA605/S1/README.md) |
| [Derived tables](ITA605/S1/data/) | 20 SI-unit CSV files covering regional, district and land-type comparisons |
| [Table 11 summary](ITA605/S1/Table_11_summary.tsv) and [district ranks](ITA605/S1/Table_11_district_ranks.tsv) | Six ranking criteria, 132 pairs of ranks and leave-one-district-out correlations |
| [Figure 3 rasters](ITA605/S1/rasters/) | VDK and Linear erosion classes and their signed difference on the 30 m grid |
| [Earth Engine scripts](ITA605/S1/code/) | Scenario comparisons and the final NDVI and slope audit |
| [Figure 1](ITA605/figures/Figure_1_ITA605.png) and [Figure 6](ITA605/figures/Figure_6_ITA605.png) | 600 dpi PNGs with the revised map legend and ranking notes |
| [Verification instructions](ITA605/README.md) | File checksums, an offline reproduction of Table 11 and a way to rebuild the submission ZIP |

## Which version to use

Use **[S1](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/tree/45c51b25e1e70b7b1f59089e0b673b1f9f382213/S1)** for the results in the accepted article. Its matched-percentile analysis uses the audited SI-unit thresholds in [EXP1B](ITA605/S1/data/EXP1B_RUSLE_MatchedPercentile_Hotspot_Robustness_SI_2024.csv). The [code snapshot cited in the article](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/tree/2b811c2d6023f0440e1f044cae98d340d646ffd7) remains available. Its [run notes](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/tree/2b811c2d6023f0440e1f044cae98d340d646ffd7/docs/RUN_NOTES.md) document the differences in the earlier default values and masking options.

The original [GEE_Code](GEE_Code) and [earlier project directory](RUSLE-NDVI-C-Robustness-Minsk/) are retained for provenance. The [previous repository overview](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/blob/58e6cd1dbc4f188ec999cc25660a6777ee3cbd8e/README.md) describes that analysis.

## Data access and attribution

The [S1 guide](ITA605/S1/README.md) lists the assets needed to rerun the comparison. The Belarusian soil map, official land-type polygons, district boundaries and prepared continuous erosion surfaces require separate access. The three public GeoTIFFs contain class values and class differences. They cannot recover continuous erosion estimates.

Please cite the article and identify the [S1 version](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/commit/45c51b25e1e70b7b1f59089e0b673b1f9f382213) used in your analysis. [CITATION.cff](CITATION.cff) describes the article's supplementary dataset. The [original software credits](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/blob/2b811c2d6023f0440e1f044cae98d340d646ffd7/CITATION.cff) are preserved separately. The analysis code is distributed under the [MIT License](ITA605/S1/LICENSE_code.txt).
