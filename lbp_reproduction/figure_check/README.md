# Reading the partition of Figure 3.12 of Leone's thesis

Figures 3.11 (true classes) and 3.12 (Leone's estimated partition) of the thesis plot the
425 LBP patients on the first two dimensions of a Multiple Correspondence Analysis (MCA).
The scripts below read the cluster of every patient from the image of Figure 3.12.

`fig312_reading.csv` is the result: the colour read for each patient (R, G or B; an asterisk
marks a dot covered by a dot of another colour), in the order of the patients in the data.
With it, `ub.R`, `rand.R` and `cmp.R` need only the data file in `../data/`.

To rerun the whole pipeline you also need the two figures, which are not in the repository.
Extract them from the thesis PDF (pages 60-62 of the file) with poppler:

    pdfimages -f 60 -l 62 -png <thesis>.pdf img     # gives img-000.png (Fig. 3.11) and img-005.png (Fig. 3.12)

Then, from this folder:

| step | script | what it does |
|---|---|---|
| 1 | `Rscript mca.R` | recomputes the MCA of the 425 patients |
| 2 | `python3 blobs.py` | finds the coloured dots in the two images |
| 3 | `Rscript fit2.R` | fits the map from MCA coordinates to pixels (median error 4-5 px) |
| 4 | `python3 samp2.py` | reads the colour of every patient, writes `est.csv` |
| 5 | `Rscript ari.R` | ARI of both readings (Figure 3.11 should give about 0.97) |
|   | `Rscript ub.R`, `Rscript rand.R` | upper bound and Rand index of Figure 3.12 |
|   | `Rscript cmp.R` | our chains compared with Leone's partition |

Results: Figure 3.12 has ARI 0.812 (at most 0.826) and unadjusted Rand index 0.910.
