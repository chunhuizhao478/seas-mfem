# Other codes' reference data (not in this release)

The comparison scripts read SCEC reference results of other codes from the folders below. These files are not ours to redistribute, so they are not in git on `main` and not on Zenodo. Download them from the SCEC Code Verification site, https://strike.scec.org/cvws/ (TPV problems), or the SEAS benchmark site, https://strike.scec.org/cvws/seas/ (BP problems), and save them under the file names listed.

| Folder (under `miniapps/seas/`) | Problem: code | Files |
|---|---|---|
| `bp1/benchmark_data/` | BP1-QD: Binhao Wang, Junle Jiang, Ozawa, Tandem (Uphoff) | 26 files, e.g. `bp1-qd-binhaowang-z0km-res.txt`, `bp1-qd-tandem-z0km-res.txt` |
| `bp2/benchmark_data_200m/` | BP2-QD: Erickson | 12 files, e.g. `bp2-qd-erickson-z0km-res.txt` |
| `bp2/benchmark_data_800m/` | BP2-QD: Barbot | 11 files, e.g. `bp2-qd-z0km-res.txt` |
| `bp5/benchmark_data/scec_eqsim/` | BP5-QD: EQsim | 10 files, e.g. `bp5qd_eqsim_x2_-16_x3_0.txt` |
| `bp5/benchmark_data/scec_tandem/` | BP5-QD: Tandem (p4 and p6) | 20 files, e.g. `bp5qd_tandem_p4_x2_-16_x3_0.txt` |
| `bp5/benchmark_data/scec_trible/` | BP5-QD: Tribie | 10 files, e.g. `bp5qd_tribie_x2_-16_x3_0.txt` |
| `tpv102/benchmark_data/scec_drdg3d/` | TPV102: DRDG3D (see README.md there) | 9 station files (`*.txt`) |
| `tpv102/benchmark_data/scec_pylith/` | TPV102: PyLith (see README.md there) | 9 station files (`*.txt`) |
| `tpv104/benchmark_data/DRDG3D/` | TPV104: DRDG3D | 9 files, e.g. `tpv104_drdg3d_x2_-12_x3_12.txt` |
| `tpv104/benchmark_data/seisol/` | TPV104: SeisSol | 9 files, e.g. `tpv104_seisol_x2_-12_x3_12.txt` |
| `tpv205/benchmark_data/DRDG3D_100m_O4/` | TPV205: DRDG3D 100 m O4 | 16 files, e.g. `tpv205_drdg3d_x2_-12_x3_0.txt` |
| `tpv205/benchmark_data/DRDG3D_200m_O4/` | TPV205: DRDG3D 200 m O4 | 16 files, e.g. `tpv205_drdg3d_x2_-12_x3_0.txt` |
| `tpv26/benchmark_data/scec_drdg3d/` | TPV26: DRDG3D | 12 files, e.g. `tpv26_drdg3d_x2_-15_x3_10.txt` |
| `tpv27/benchmark_data/scec_drdg3d/` | TPV27: DRDG3D | 12 files, e.g. `tpv27_drdg3d_x2_-15_x3_10.txt` |
| `tpv31/benchmark_data/scec_eqdyna/` | TPV31: EQdyna | 30 files, e.g. `tpv31_eqdyna_x2_0_x3_0.2.txt` |
| `tpv31/benchmark_data/scec_seisol/` | TPV31: SeisSol | 30 files, e.g. `tpv31_seisol_x2_0_x3_0.2.txt` |
| `tpv6/benchmark_data/scec_drdg3d/` | TPV6: DRDG3D | 10 files, e.g. `tpv6_drdg3d_farside_x2_-12_x3_0.txt` |
| `tpv7/benchmark_data/scec_drdg3d/` | TPV7: DRDG3D | 10 files, e.g. `tpv7_drdg3d_farside_x2_-12_x3_0.txt` |
| `tpv15/gold/*/reference_seissol_gap/` | TPV15: SeisSol (Pelties) | 13 files; also inside Zenodo zip `seas-gold-tpv6-tpv7-tpv12-tpv15` |

The README in a problem's `benchmark_data/` folder, where there is one, gives the submission details. Development branches keep these files.
