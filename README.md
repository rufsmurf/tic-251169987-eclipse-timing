# The Changing Eclipse Separation of TIC 251169987

**Rufus Krauss · Project ICARUS**  
[Full paper (PDF, v1.1)](TIC-251169987.pdf) · [Correction notice](CORRECTION.md) · [Preprint on alphaXiv](https://www.alphaxiv.org/abs/2612.tic-251169987-eclipse-timing) · [TESS timings](tess-minima.csv) · [January 2027 forecast](forecast-2027-01.csv)

In this eclipsing binary in Perseus, the shallow eclipse shifted from **48 minutes after** the midpoint of two deep eclipses in 2019 to **31 minutes before** it in the final 2024 observing sector. This is a measurement of timing.

> **Correction (v1.1, 19 December 2026).** An independent re-analysis confirmed the shift (−79.5 ± 1.8 min from sector 18 to 86) but found two problems in v1.0. The TESS eclipse depths in Table 4 (10 → 19 %) come from light of neighbouring stars in the aperture, not from a real change; measured consistently the depth is about 25 % in every sector. Most of the large spread of offsets within each TESS sector is measurement noise in the v1.0 times; a small within-sector decline in sector 58 remains unexplained. The re-analysis also finds an eccentric orbit (e ≈ 0.2) whose apsidal motion, with a period of roughly 170–270 years, is consistent with ordinary tides and general relativity, so no third star is needed. See [CORRECTION.md](CORRECTION.md).

## Check the measurement

Download the files together and run `python3 check_timing.py`. No package installation or internet connection is needed. The script starts from the 61 fitted eclipse times in Table A1, without refitting images. For each shallow eclipse bracketed by deep eclipses in the same sector it calculates

    offset in minutes = 1440 × [shallow time − (first deep time + next deep time) / 2]

| TESS sector | Year | Complete triplets | Median offset in minutes |
|---|---:|---:|---:|
| 18 | 2019 | 6 | +48.3 |
| 58 | 2022 | 8 | +5.3 |
| 85 | 2024 | 6 | −23.2 |
| 86 | 2024 | 2 | −30.9 |

The change from sector 18 to 86 is −79.1 minutes before rounding the two displayed medians. Adjacent triplets can share a primary event. The last sector has just two complete triplets. The separate 83.5-minute estimate in the paper also includes events outside complete triplets. Within a sector, individual offsets scatter by several minutes because of measurement noise in the v1.0 times; compare sector medians, not single triplets (see the correction notice).

The times in `tess-minima.csv` are BJD on the TDB scale minus 2457000, in days. Digits are retained for arithmetic. They do not imply subsecond measurement accuracy. Cycle labels are local to the paper.

## A test for observers

[Gaia DR3 460546117636145920](https://vsx.aavso.org/index.php?view=detail.top&oid=2848783) · RA 02h 52m 55.35s · Dec +56° 29′ 01.4″ (J2000)

If the trend in ZTF data continues, a secondary minimum should fall near **7 January 2027 at 22:11 UTC**, about 65 minutes before halfway between the predicted primary minima on 6 January at 14:34 and 9 January at 07:58 UTC. Table 6 supplies eight candidate observing windows. The CSV lists approximate geocentric UTC centres rounded to the minute. Its offsets were calculated before rounding. Allow time for an early or late eclipse and record the baseline on both sides.

## Provenance

The PDF is version 1.1: a two-page correction notice followed by the unchanged v1.0 preprint. The original is kept as [TIC-251169987-v1.0.pdf](TIC-251169987-v1.0.pdf). The folder [reanalysis/](reanalysis/) holds the code and outputs of the independent re-analysis behind the correction. The two tables reproduce its Appendix A and Table 6 in machine-readable form. The script checks only the local timing calculation. The archival sources include [NASA TESS via MAST](https://mast.stsci.edu/tesscut/) and [ZTF via IRSA](https://doi.org/10.26131/IRSA598). See the paper for selection, analysis, references and credits.

This alphaXiv AI Track preprint has not undergone independent peer review. Rufus Krauss directed the project. ChatGPT and Codex agents designed and ran the analysis, selected the target, interpreted the results, wrote the paper and prepared these supporting files. The v1.1 re-analysis was done by Anthropic Claude agents and has not been checked by an independent expert either.
