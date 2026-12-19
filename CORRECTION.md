# Correction to "The changing eclipse separation of TIC 251169987" (v1.0 → v1.1)

**Date:** 19 December 2026 · **Author:** Rufus Krauss, Project ICARUS

After v1.0 was posted, an independent re-analysis of the same public TESS and ZTF data found two problems in the paper and added physical context it lacked. The re-analysis was done by AI agents (Anthropic Claude), separately from the ChatGPT/Codex pipeline that produced v1.0. Like the original, it has **not** been checked by an independent human expert. Its code and outputs are in [`reanalysis/`](reanalysis/).

## What still stands

The main result is unchanged. The secondary eclipse moves relative to the midpoint of the primary eclipses by about 80 minutes between TESS sector 18 (2019) and sector 86 (2024). An independent extraction with a different aperture, template and error model gives **−79.5 ± 1.8 min** (pairs) and −78.0 ± 2.0 min (triplets), and stays between −78 and −82.5 min across all tested variants. Table 5 and Table A1 recompute exactly from the published times. The ZTF drift was also reproduced independently.

## Correction 1: the TESS eclipse depths in Table 4 are not physical

Table 4 lists primary depths of 10.2, 14.8, 14.0 and 18.9 % for sectors 18, 58, 85 and 86. These values were not discussed in v1.0, but a reader could take them as a real change in eclipse depth. **They are not.** The field is crowded at TESS resolution (21″ pixels). Gaia DR3 sources within 42″ carry about 2.3 times the target's RP flux. The brightest is 36″ away and is brighter than the target in RP. The depth relative to an aperture's total flux therefore depends on aperture size, centring and sky subtraction, and the neighbours' share of the aperture changes from sector to sector.

Measured as the light lost in e⁻/s and divided by one fixed target flux, the primary depth is about 25 % in every sector: 24.8 ± 1.3, 24.8 ± 0.2, 24.9 ± 0.3 and 22.9 ± 0.4 %. The secondary is 9.4–10.6 %. ZTF, which separates the neighbours, gives the same primary depth (0.30–0.31 mag ≈ 25 %) with no significant trend from 2018 to 2025. The 8 % lower value in sector 86 is attributed to an unresolved instrumental difference (that sector uses a different CCD) and is not treated as physical.

The Table 4 widths (σ1, σ2) are not affected.

## Correction 2: the spread of offsets within each TESS sector is measurement noise

Table 5 (minimum and maximum) and Table A1 show large changes of the offset within a single sector, for example from +56 to +37 min in sector 18 and from +21 to −5 min in sector 58. These are not real. The v1.0 secondary times scatter by 5–10 min rms about a straight line within each sector. The re-extraction scatters by 1.7–3.8 min, consistent with its error bars. Its sector-18 pairs are flat (slope +0.05 ± 0.15 min/day). Individual v1.0 times differ from the new ones by up to about 15 min. One v1.0 primary time (sector 18, BTJD 1802.0509) is 16 min off its own sector's linear ephemeris; the re-extraction gives 1802.0331 ± 0.002. In sector 58 a small within-sector slope of about −4 min over the sector remains at 1.5–3σ, depending on the variant, and is not claimed as real.

Readers should use the sector means, not individual v1.0 times or the min/max columns. The sector means of the re-extraction (pairs, minutes) are +51.7 ± 1.0, +5.9 ± 0.6, −25.2 ± 0.9 and −27.9 ± 1.5.

## Addition: physical interpretation

v1.0 left the cause open. The re-analysis supports ordinary apsidal motion of an eccentric orbit. These results are preliminary and model-dependent.

- **The orbit is clearly eccentric.** The secondary eclipse lasts about 1.3–1.4 times as long as the primary in all four TESS sectors and in ZTF (this ratio is already visible in Table 4: σ2/σ1 ≈ 1.3). A circular orbit cannot do that. An eccentric eclipsing-binary model fitted jointly to the four TESS sectors gives e ≈ 0.24, with ω close to 90°. Fits that make different assumptions about light from neighbouring stars give e sin ω between about 0.17 and 0.28.
- **ω is rotating.** In that model e cos ω falls from +0.020 (2019) to −0.011 (2024) while e sin ω stays constant, which gives an apsidal period of about **170–270 years**. The direction is apsidal advance.
- **No third star is needed.** A rough estimate of the expected rate from tidal distortion plus general relativity, using apsidal constants from stellar models (Claret 2004), gives about 250–700 years depending on the assumed geometry. For the geometry favoured by the TESS model, the observed rate is about 1.2–1.4 times the expected rate, with uncertainties that include 1. A third body is therefore not required by current data, but is not excluded. No light-travel-time signal is seen in the primary eclipses (upper limit about 2–3 min for outer periods of 30–1000 days).
- **The "two blended binaries" alternative in section 8.2 is disfavoured.** The two eclipses have the same colour ratio in ZTF g and r (1.003 ± 0.026), ZTF centroids show no shift during either eclipse (the two eclipsing sources would have to lie within about 0.15″ of each other), and the 3.2″ neighbour is far too faint to produce either eclipse. The duration difference between the eclipses, expected for one eccentric binary, also argues against two separate binaries.
- **A close companion is likely.** Gaia DR4 (released December 2026) has RUWE ≈ 9.2 and image-fit statistics typical of a partially resolved double at very roughly 0.1–0.5″. This is an inference from Gaia quality statistics, not a measured separation. Whether it is bound to the binary is unknown. Gaia DR4 lists no orbital or acceleration solution.

## What could not be verified

- No radial velocities exist, so e, ω and the masses are not measured spectroscopically.
- The apsidal-rate comparison uses assumed masses and apsidal constants, not a full stellar-model fit.
- The cause of the lower sector-86 depth is not resolved.
- The close Gaia companion's separation and brightness are estimates, not measurements; high-resolution imaging is needed.

## Unchanged

The ZTF analysis (Tables 2 and 3, Figure 2), the January 2027 forecast (Table 6, `forecast-2027-01.csv`) and the timing table `tess-minima.csv` are unchanged. `tess-minima.csv` still lists the v1.0 times; see Correction 2 for their precision. The original v1.0 PDF is kept as [`TIC-251169987-v1.0.pdf`](TIC-251169987-v1.0.pdf).
