# The Changing Eclipse Separation of TIC 251169987

**Rufus Krauss · Project ICARUS**  
[Full paper (PDF)](TIC-251169987.pdf) · [Preprint on alphaXiv](https://www.alphaxiv.org/abs/2612.tic-251169987-eclipse-timing) · [TESS timings](tess-minima.csv) · [January 2027 forecast](forecast-2027-01.csv)

In this eclipsing binary in Perseus, the shallow eclipse shifted from **48 minutes after** the midpoint of two deep eclipses in 2019 to **31 minutes before** it in the final 2024 observing sector. This is a measurement of timing. The cause remains open.

## What changed in v1.1

The aperture check on page 5 shows how sensitive the fitted eclipse depths are to the choice of pixels. From sector 18 to 86, the primary coefficient goes from 10.18% to 18.88% with the original weights. Moving the weights to the projected target position gives 16.95% to 15.19% for the same events. The direction reverses. Neither extraction alone establishes how the intrinsic depth evolved.

The relative timing shift remains about 80 minutes (79.1 minutes originally, 80.9 minutes after recentering). Both estimates reuse the same images. Sections 5.1 and 8.1 clarify that the data establish neither a trend within one sector nor a specific physical cause. The tables and observing forecast are unchanged. [Original v1.0 PDF](https://github.com/rufsmurf/tic-251169987-eclipse-timing/blob/75e1a954f923329e00184780ebf35900c761abea/TIC-251169987.pdf)

To repeat the added check, place the four [MAST TESScut](https://mast.stsci.edu/tesscut/) ZIP files in one directory and run `python3 check_aperture.py /path/to/that/directory` with NumPy, SciPy and Astropy installed. [The script](check_aperture.py) lists the exact download URLs and file names. Keep `tess-minima.csv` and `check_timing.py` next to it.

## Check the measurement

Download the files together and run `python3 check_timing.py`. No package installation or internet connection is needed. The script starts from the 61 fitted eclipse times in Table A1, without refitting images. For each shallow eclipse bracketed by deep eclipses in the same sector it calculates

    offset in minutes = 1440 × [shallow time − (first deep time + next deep time) / 2]

| TESS sector | Year | Complete triplets | Median offset in minutes |
|---|---:|---:|---:|
| 18 | 2019 | 6 | +48.3 |
| 58 | 2022 | 8 | +5.3 |
| 85 | 2024 | 6 | −23.2 |
| 86 | 2024 | 2 | −30.9 |

The change from sector 18 to 86 is −79.1 minutes before rounding the two displayed medians. Adjacent triplets can share a primary event. The last sector has just two complete triplets. The separate 83.5-minute estimate in the paper also includes events outside complete triplets. Light from a nearby source and changes in eclipse shape remain possible explanations.

The times in `tess-minima.csv` are BJD on the TDB scale minus 2457000, in days. Digits are retained for arithmetic. They do not imply subsecond measurement accuracy. Cycle labels are local to the paper.

## A test for observers

[Gaia DR3 460546117636145920](https://vsx.aavso.org/index.php?view=detail.top&oid=2848783) · RA 02h 52m 55.35s · Dec +56° 29′ 01.4″ (J2000)

If the trend in ZTF data continues, a secondary minimum should fall near **7 January 2027 at 22:11 UTC**, about 65 minutes before halfway between the predicted primary minima on 6 January at 14:34 and 9 January at 07:58 UTC. Table 6 supplies eight candidate observing windows. The CSV lists approximate geocentric UTC centres rounded to the minute. Its offsets were calculated before rounding. Allow time for an early or late eclipse and record the baseline on both sides.

## Provenance

The attached PDF is revision 1.1 of the preprint. The two tables reproduce its Appendix A and Table 6 in machine-readable form. The timing script checks only the local timing calculation. The archival sources include [NASA TESS via MAST](https://mast.stsci.edu/tesscut/) and [ZTF via IRSA](https://doi.org/10.26131/IRSA598). See the paper for selection, analysis, references and credits.

This alphaXiv AI Track preprint has not undergone independent peer review. Rufus Krauss directed the project. ChatGPT and Codex agents designed and ran the analysis, selected the target, interpreted the results, wrote the paper and prepared these supporting files.
