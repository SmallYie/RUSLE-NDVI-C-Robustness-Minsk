# ITA 605 • Supplementary data and figures

[Download S1](https://codeload.github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/zip/45c51b25e1e70b7b1f59089e0b673b1f9f382213) · [Browse the fixed snapshot](https://github.com/SmallYie/RUSLE-NDVI-C-Robustness-Minsk/tree/45c51b25e1e70b7b1f59089e0b673b1f9f382213/S1) · [Download both figures](ITA605_Figures_1_6.zip?raw=true)

The [S1 directory](S1/) contains the 29 files supplied with the article. GitHub places this directory inside a folder named for the repository and commit when creating the ZIP. Its compression and outer folder differ from the journal ZIP. The files inside S1 have identical paths and contents.

## Check the data

From the repository root, run the following command with Python 3.10 or later. The script uses only the standard library and requires no Earth Engine account.

```sh
python ITA605/verify_s1.py
```

The script verifies SHA-256 checksums and reconstructs the six rows of [Table 11](S1/Table_11_summary.tsv) from the numerical district indicators. It checks each of the [132 rank pairs](S1/Table_11_district_ranks.tsv), the signed changes, the top-six sets and the correlations for each omission. For mean A, T20 and T50, it also checks the correlation of valid-area coverage with absolute rank change.

To check a separate download, pass the path to the ZIP or its extracted S1 directory as the only argument. Keep [SHA256SUMS](SHA256SUMS) beside [verify_s1.py](verify_s1.py).

```sh
python ITA605/verify_s1.py Supplementary_Material_S1.zip
```

The checks cover the deposited data and district calculations. Repeating the original geospatial processing requires the [inputs and settings in S1](S1/README.md).

## Rebuild the journal ZIP

From the repository root, run the command below with an unused output filename. [pack_s1.py](pack_s1.py) verifies the source files and restores the ZIP member order, timestamps and compression settings.

```sh
python ITA605/pack_s1.py Supplementary_Material_S1.zip
```

The original ZIP was reproduced byte for byte with CPython 3.12.14 and zlib 1.3.2. Other compression libraries can yield different archive bytes. In that case the script checks each member and reports the archive difference.

| Original file | SHA-256 |
| --- | --- |
| Supplementary_Material_S1.zip | `f1a968ce280588f0cec010277ee56e6d79a0806f4b2a7b51ab53c7071b74ed19` |
| ITA605_Figures_1_6.zip | `fcc6c77f47c1b27a4a109cd7d74e0940821b9c0c85cfec225363ac786d6307cd` |

## Figures and interpretation

[Figure 1](figures/Figure_1_ITA605.png) shows the administrative districts and the common modeling domain. [Figure 6](figures/Figure_6_ITA605.png) compares the rankings based on mean modeled soil loss and the proportions of valid area with A ≥ 20 and A ≥ 50 t ha⁻¹ yr⁻¹. In each panel, a positive rank change means that Linear assigns the district a lower priority than VDK.

The analysis measures sensitivity to the choice of the NDVI–C relationship. A high rank correlation describes consistency between these two modeled scenarios. Assessing predictive accuracy would require independent erosion observations.
