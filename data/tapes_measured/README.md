# Measured critical currents of superconducting tapes (cache)

Read by `tools/tapes_measured.py`. Written by `python tools/tapes_measured.py build` (round 50, 16 December 2026) from the datasets as downloaded under `runs/round50_logs/tapes/`, which are not in git.

## Source and license

Every file here is taken from the Robinson Research Institute HTS Wire Critical Current Database (Victoria University of Wellington), https://htsdb.wimbush.eu/ . The datasets are stored on figshare, in the collection "A high-temperature superconducting (HTS) wire critical current database", DOI 10.6084/m9.figshare.c.2861821.

The database's site says: "The individual datasets are licensed under a Creative Commons Attribution 4.0 International Licence. You must give appropriate attribution for any reuse of the data provided here. Appropriate attribution may take the form of a doi link to a particular dataset, or in general terms a reference and link to 'The Robinson Research Institute HTS Wire Critical Current Database' or equivalent language." Redistribution with attribution is therefore allowed, and all 24 datasets are copied here in reduced form. The figshare record of each dataset carries no license field of its own; the license above is the one the database's site states for them.

Papers the site names as the references for the database and for the measurement system:

- S. C. Wimbush and N. M. Strickland, "A public database of high-temperature superconductor critical current data", IEEE Trans. Appl. Supercond. 27 (2017) 8000105, DOI 10.1109/TASC.2016.2628700.
- N. M. Strickland, C. Hoffmann and S. C. Wimbush, "A 1 kA-class cryogen-free critical current characterization system for superconducting coated conductors", Rev. Sci. Instrum. 85 (2014) 113907, DOI 10.1063/1.4902139.

## Files

`index.json`: one entry for each tape: maker, product, sample, when made and measured, the dataset's citation and DOI as figshare gives them, the measured ranges, the width that was measured, and what was left out.

`<key>.npz`: four arrays of equal length, one entry for each measured point: `T` (set temperature, K), `B` (set field, T), `A` (set angle, degrees: the angle of the tape's normal to the field, so 0 is the field across the tape and 90 the field along its face), `I` (critical current for each centimeter of width, A/cm, the column `Ic/w` of the dataset's `All data.xlsx`, at 1 uV/cm). Repeated measurements of one point are averaged. Rows with no current are left out. The n-value and the other columns of the datasets are not copied.

| File | Dataset (figshare) | DOI |
|---|---|---|
| `theva_ap.npz` | Pantoja, A.; Strickland, N. (2024). Critical current characterisation of THEVA Pro-Line Advanced Pinning 2G HTS superconducting wire | 10.6084/m9.figshare.25893079.v2 |
| `superpower_hm.npz` | Critical current characterisation of SuperPower HM 2G HTS superconducting wire (2025) | 10.6084/m9.figshare.30184966.v1 |
| `faraday_ybco.npz` | Pantoja, A.; Wimbush, S.; Strickland, N. (2023). Critical current characterisation of Faraday Factory Japan YBCO 2G HTS superconducting wire | 10.6084/m9.figshare.23536374.v4 |
| `eastsuper_mf.npz` | Critical current characterisation of Eastsuper MF 2G HTS superconducting wire (2025) | 10.6084/m9.figshare.30338536.v1 |
| `scst_w12.npz` | Critical current characterisation of Shanghai Creative Superconductor Technologies SCST-W12 2G HTS superconducting wire (2023) | 10.6084/m9.figshare.5309947.v2 |
| `shanghai_hflt.npz` | Critical current characterisation of Shanghai Superconductor High Field Low Temperature 2G HTS superconducting wire (2022) | 10.6084/m9.figshare.5331145.v3 |
| `shanghai_lfht.npz` | Critical current characterisation of Shanghai Superconductor Low Field High Temperature 2G HTS superconducting wire (2022) | 10.6084/m9.figshare.19185092.v1 |
| `fujikura_fesc.npz` | Critical current characterisation of Fujikura FESC 2G HTS superconducting wire (2021) | 10.6084/m9.figshare.15095703.v1 |
| `fujikura_fysc.npz` | Critical current characterisation of Fujikura FYSC 2G HTS superconducting wire (2021) | 10.6084/m9.figshare.3759321.v2 |
| `superpower_ap.npz` | Critical current characterisation of SuperPower Advanced Pinning 2G HTS superconducting wire (2021) | 10.6084/m9.figshare.4256624.v3 |
| `superox_ybco.npz` | Critical current characterisation of SuperOx YBCO 2G HTS superconducting wire (2021) | 10.6084/m9.figshare.13708690.v1 |
| `superox_gdbco.npz` | Critical current characterisation of SuperOx GdBCO 2G HTS superconducting wire (2021) | 10.6084/m9.figshare.3759315.v3 |
| `samri.npz` | Critical current characterisation of Samri 2G HTS superconducting wire (2019) | 10.6084/m9.figshare.8051966.v1 |
| `theva_proline_2019.npz` | Wimbush, S.; Strickland, N. (2019). Critical current characterisation of THEVA Pro-Line 2G HTS superconducting wire | 10.6084/m9.figshare.3759327.v2 |
| `amsc_8502.npz` | Critical current characterisation of AMSC Amperium Type 8502-350 coil formulation 2G HTS superconducting wire (2019) | 10.6084/m9.figshare.8341037.v1 |
| `amsc_8700.npz` | Critical current characterisation of AMSC Amperium Type 8700 cable formulation 2G HTS superconducting wire (2017) | 10.6084/m9.figshare.5425930.v1 |
| `amsc_8702.npz` | Critical current characterisation of AMSC Amperium Type 8702 non-magnetic cable formulation 2G HTS superconducting wire (2017) | 10.6084/m9.figshare.5425936.v1 |
| `sunam_san.npz` | Critical current characterisation of SuNAM SAN04200 2G HTS superconducting wire (2017) | 10.6084/m9.figshare.5182354.v1 |
| `sunam_han.npz` | Critical current characterisation of SuNAM HAN04200 2G HTS superconducting wire (2017) | 10.6084/m9.figshare.3759312.v3 |
| `sti_conductus.npz` | Critical current characterisation of STI Conductus 2G HTS superconducting wire (2016) | 10.6084/m9.figshare.3759330.v1 |
| `sumitomo_dibscco.npz` | Critical current characterisation of Sumitomo Type H DI-BSCCO superconducting wire (2023) | 10.6084/m9.figshare.1112565.v9 |
| `innost_1g.npz` | Critical current characterisation of InnoST 1G HTS superconducting wire (2019) | 10.6084/m9.figshare.10025303.v1 |
| `nexans_bi2212.npz` | Critical current characterisation of Nexans Bi-2212 superconducting wire (2016) | 10.6084/m9.figshare.3759240.v1 |
| `ceraco_film.npz` | Critical current characterisation of Ceraco M-Type YBCO 2G HTS film on sapphire (2023) | 10.6084/m9.figshare.23904504.v1 |

The full citation of each dataset, with its authors as figshare gives them, is in `index.json` (field `citation`).

## What is not here

The figures that the module takes from two papers and from the maker's slides, for fields beyond the database's 8 T, are not files. They are written as constants in `tools/tapes_measured.py`, each with its source. The papers are open access under CC BY 4.0 (Senatore, Bonura and Bagni, Supercond. Sci. Technol. 37 (2024) 115013, DOI 10.1088/1361-6668/ad7f95; Babouche and others, Supercond. Sci. Technol. 39 (2026) 085021, DOI 10.1088/1361-6668/ae940e). The maker's slides (THEVA, 2023) carry a copyright notice and no license, so only numbers read from their plots are kept, not the slides or their images.
