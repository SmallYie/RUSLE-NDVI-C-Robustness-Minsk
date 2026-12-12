# Supplementary Material S1

**Scale-dependent Propagation of NDVI-C Parameterization Uncertainty in Regional RUSLE Soil-erosion Modeling: Evidence from the Minsk Region, Belarus**

Bochao Zhao · Belarusian State University

## Table 11 and Figure 6

The two tab-separated tables in this directory can be opened in a spreadsheet or a text editor. Both were calculated from the 22 district records in the accompanying CSV files.

- `Table_11_summary.tsv` lists the three primary and three supplementary ranking criteria in manuscript order. The first three rows correspond to Figure 6a–c. An empty coverage correlation denotes a criterion outside the coverage analysis.
- `Table_11_district_ranks.tsv` contains one row per criterion and district. The last column gives Spearman’s rank correlation for the 21 remaining districts when the named district is omitted. The minimum and maximum across the 22 omissions give the range shown in Table 11 for that criterion.

For each scenario, rank districts in descending order of the indicator, with rank 1 assigned to the highest value. T5, T10, T20 and T50 are the percentages of each district’s valid area at or above the indicated soil-loss threshold in t ha⁻¹ yr⁻¹. Ranking by these shares accounts for differences in the size of the valid area. No ties occurred in the six pairs of district rankings. The signed change is the Linear rank minus the VDK rank. A positive change means a lower priority under Linear. A stable top-six district has both ranks at or below 6. For each omission, recalculate ranks within the retained 21 districts before computing Spearman’s correlation. These ranges describe sensitivity to individual districts. For the three primary criteria, correlate Valid_model_coverage_pct with the absolute change in district rank using Spearman’s ρ and average ranks for tied values.

The district name field in the original exports contains abbreviated Cyrillic names. The added rank table supplies the corresponding names used in Figure 6. The six ranking criteria are defined by the VDK_indicator and LINEAR_indicator columns of the two summary files.

### Source tables for Table 11

| Purpose | File in data/ |
| --- | --- |
| Mean A and area shares for the four thresholds | RUSLE_VDK_LINEAR_District_Comparison_Official5Class_SI_2024.csv |
| Median A and corresponding ranks | EXP3_RUSLE_District_Median_Ranking_Table_SI_2024.csv |
| Primary rankings for mean A, T20 and T50 | RUSLE_VDK_LINEAR_District_Ranking_Summaries_SI_2024.csv |
| Supplementary rankings for median A, T5 and T10 | EXP3_RUSLE_District_Extra_Ranking_Summaries_SI_2024.csv |
| Correlations of coverage with absolute rank changes | EXP2B_RUSLE_Coverage_vs_RankInstability_SI_2024.csv |

## Data and spatial reference

The 20 CSV files in `data/` contain the derived SI-unit results. Numerical fields retain the exported values. The five district files omit the polygon coordinates in the Earth Engine .geo column. The national soil map, original land-type polygons, administrative boundaries and continuous input surfaces are subject to the data providers’ access conditions.

The common valid mineral-soil domain covers 14,753.21 km², or 36.89% of the Minsk Region. The land-type composition percentages use the area with a mapped land-type code inside each domain. The EXP2 land-type table contains 26 unique codes. The codes 101, 103 and 201 correspond to arable-suitable land, meadow land and forests. The CSV reports individual codes at full numerical precision.

The three single-band GeoTIFFs in `rasters/` use WGS 84 / UTM zone 35N (EPSG:32635), a 30 m grid and signed 16-bit integer values. NoData is −9999. Lossless DEFLATE compression preserves the source grid and all full-resolution pixel values. All three rasters have 16,386,427 valid cells. For areas reported in the paper, use the pixel-area sums in the tables.

| Raster prefix | Meaning |
| --- | --- |
| FIG3A | VDK class, from 1 to 5 |
| FIG3B | Linear class, from 1 to 5 |
| FIG3C | Linear class minus VDK class. Zero indicates agreement and positive values indicate a higher class under Linear. |

The class intervals in t ha⁻¹ yr⁻¹ are A < 5, 5 ≤ A < 10, 10 ≤ A < 20, 20 ≤ A < 50 and A ≥ 50. The class rasters do not retain within-class soil-loss values.

## Running the comparison

1. Open the JavaScript files in `code/` in the Google Earth Engine Code Editor. Replace the example project paths with input and output asset IDs that you are authorized to use. Supply the two prepared SI-unit scenario images, the district polygons and the land-type layer. Check the district name field (F09) and the numeric land-type field (LANDTYPE) against your input schema. Both scripts must use the same district boundaries.
2. Use `99_full_pipeline_si_final.js` for the regional and district comparisons, map exports and matched-percentile analysis. The script reads the prepared erosion surfaces. Creation of the individual erosion factors and the two continuous scenario images precedes this step. Use the audited, back-transformed thresholds in the SI script. For the district medians, use the M5 calculation on ln(1 + A) followed by back-transformation.
3. For the final NDVI and slope table, run `exp2_fix_ndvi_slope_only_si_2024.js`. Its export suffix is _v2. The table in data/ omits the suffix. It uses 2024 Sentinel-2 Level-2A imagery, scene cloudiness below 40% and exclusion of SCL classes 3, 8, 9, 10 and 11. The slope source is the 30 m SRTM DEM.
4. Use the archived EXP2C CSV for the land-type results in Section 3.1. The M4 block of the main script computes changed-area and median absolute-difference diagnostics under the export name M4_Additional_Landcover_Change_Diagnostics_SI_2024. For the area-weighted means and directional percentages in the CSV, see Section 2B of the linked land-type script below. For each land type, divide the sum of A times pixel area by the valid area of that land type. Apply the same weighting to absolute class differences. The three directional percentages correspond to a positive, zero or negative Linear-minus-VDK class difference. The environmental audit for this article uses the separate script in step 3.

### Matched-percentile thresholds

| Selected fraction | VDK | Linear |
| --- | ---: | ---: |
| Top 20% | 1.8066835252070508 | 4.221570814139686 |
| Top 10% | 3.9611039542280633 | 7.357909009689854 |
| Top 5% | 7.146722059512486 | 11.588918459094655 |

The threshold units are t ha⁻¹ yr⁻¹. The values above are recorded in the EXP1B table. The code in S1 uses the audited values directly. The linked repository also contains earlier script settings. Follow the S1 scripts and the table above for the revised analysis. The script paths supplied in this package use a generic project name. The land-type field is set to LANDTYPE. The additional M4 export has a distinct name to keep it separate from the published EXP2C table. The JavaScript license is in LICENSE_code.txt.

- [Archived code and license](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/tree/2b811c2d6023f0440e1f044cae98d340d646ffd7)
- [Land-type grouping and area-weighted calculations, Section 2B](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/blob/2b811c2d6023f0440e1f044cae98d340d646ffd7/scripts/02_exp2_landcover_and_ndvi_slope_audit_si2024.js)
- [Run notes for the archived code](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/blob/2b811c2d6023f0440e1f044cae98d340d646ffd7/docs/RUN_NOTES.md)

