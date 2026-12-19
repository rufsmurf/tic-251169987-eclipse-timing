# Re-analysis behind the v1.1 correction

Independent checks run on 19 December 2026 by Anthropic Claude agents on public TESS (MAST TESScut) and ZTF (IRSA) data. Not peer reviewed. Scripts were written for a working environment with temporary download folders, so paths inside them may need adjusting. Raw downloads are not included.

- `tess-replication/` – new TESS eclipse times with a separate pipeline; sector offsets, within-sector scatter (`data/linear_oc_scatter.txt`, `data/tess_times_mine.csv`, `pair_offsets.png`). Basis for Correction 2.
- `depth-inclination/` – contamination-free TESS depths (flux deficit in e⁻/s) and ZTF season depths (`data/tess_width_check.txt`, `data/ztf_season_depths.csv`). Basis for Correction 1.
- `tess-ecc-model/` – eccentric eclipsing-binary fits to the four TESS sectors (e cos ω, e sin ω, ω per sector, apsidal period; `outputs/fit_table.md`). Basis for the physical interpretation.

- `timing-check2/` – a second, independent TESS timing extraction run as an attempt to disprove Correction 2. The run was stopped before it wrote its own report; `data/analysis_*.txt` are produced by `code/ana.py` from its saved times (`box3` is the best aperture).

The apsidal-rate theory comparison, ZTF light-travel-time search, blend tests and Gaia DR4 checks summarised in CORRECTION.md were done in the same session; their outputs are not included here.
