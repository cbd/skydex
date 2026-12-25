---
parent: ngc-7250-hsc-85058936-fading
id: star-b-deblending
title: "Testing the apparent return of comparison star B in NGC 7250"
kind: follow-up
author: "Charles DePue (@cbd)"
date: 2026-12-25
summary: "In eight Hubble F814W visits, the component at star B brightened by 92 nJy from 2015 to 2023. Modelling a northern residual lowers the rise to 79 nJy. The position favours B over its two resolved neighbours, but an unresolved blend remains possible."
evidence:
  - label: "Object tested"
    value: "Field-census star B at 334.573752°, +40.567317°. HSC 85058936 is the separate positive control."
  - label: "Central flux in 2013, 2015 and 2023"
    value: "268, 4 and 96 nJy on an empirical 0.12″ aperture scale. The two halves of 2023 give increases of 92 and 93 nJy."
  - label: "Uncertainty"
    value: "28 nJy scatter from no-return injections and calibration. Nine sky and radius choices give +56 to +94 nJy. The trials share the same 200 backgrounds."
  - label: "Position"
    value: "The fading and brightening peaks are 32 mas apart. The two nearest Webb companions in the model are 88 and 151 mas away."
  - label: "Detector check"
    value: "18 of 26 exposures passed. Both 2015 exposures are consistent with zero. All 11 usable 2023 exposures are positive."
images:
  figure: findings/followups/ngc-7250-hsc-85058936-fading/assets/star-b-deblending/star-b.png
  figure_caption: "Top row, Hubble F814W. Below, matched differences from 2015 and the three Webb F115W peaks. The plot shows each Hubble visit. Two visits fell on October 23."
plot:
  mode: timeseries
  x_label: "Visit start (MJD)"
  y_label: "Central F814W flux (nJy, aperture scale)"
  series:
    - label: "WFC3/UVIS"
      color: "#155E76"
      style: points
      points:
        - [56570.23313, 251.432]
        - [56598.38811, 273.527]
        - [56627.75669, 277.913]
        - [57306.88936, 3.848]
    - label: "ACS/WFC"
      color: "#087366"
      style: points
      points:
        - [60234.49297, 108.058]
        - [60240.36357, 82.672]
        - [60240.69334, 105.450]
        - [60244.32103, 88.390]
reproduce:
  command: "python3 findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/run.py"
  data_inputs: "Public MAST data from HST programs 12880, 14149 and 17079, and JWST program 1995. See archive.json for exact products and README.md for Python dependencies."
  files:
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/README.md
      label: "Methods, controls and reproduction guide"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/results.json
      label: "Visit photometry, controls, simulations and single-exposure results"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/run.py
      label: "Rebuild the tables and figure"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/requirements.txt
      label: "Python 3.12 dependencies"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/archive.json
      label: "Product URLs, byte ranges, versions and checksums"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/archive.py
      label: "Recover and verify public FITS cutouts"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/photometry.py
      label: "Align images and fit stellar profiles"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/validation.py
      label: "Run field, artificial-star and position tests"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/selection.py
      label: "Test how matching the low season changes the controls"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/selection.json
      label: "No-return simulations for two stellar profiles and nine sky and radius choices"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/exposures.py
      label: "Measure the original CCD exposures"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/independent.py
      label: "Separate the two reference exposures and test the northern residual"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/star-b-deblending/figure.py
      label: "Render the cutouts and light curve"
---

## Which source brightened?

[Tharindu Jayasinghe's field census](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-field-census-control) reported that comparison star B partly recovered, with a neighbour in the 2023 aperture. B is a comparison object in the field of [Craig Vander Galien's fading source](https://skydex.org/ngc-7250-hsc-85058936-fading). I tested whether nearby sources can explain that increase.

The 2022 Webb F115W image separates three peaks. I fixed their positions and fitted the light from each independently in all eight Hubble F814W visits, together with a tilted background. The central peak rose from 4 nJy in 2015 to 96 nJy in 2023, while the southern and eastern peaks changed by only +11 and +20 nJy. These are signed fits on a 0.12″ stellar aperture scale, and Webb supplied positions only.

## How robust is the rise?

The images of the earlier decline and the later rise share the same 2015 reference visit. After matching the stellar profiles, the freely fitted fading and brightening peaks lie 32 milliarcseconds (mas) apart. Using different 2015 exposures in the two differences and then swapping them gives 49 and 25 mas.

In two sets of 200 artificial blends, I brightened only the southern neighbour. The measured peaks fell within 32 mas of each other in 2 and 4 trials. Brightening only the eastern neighbour gave 0 and 1 such matches. Both sets reuse the same backgrounds.

Artificial blends with no central return gave 28 nJy scatter after including calibration uncertainty. None of 200 positions matched to the 2015 surroundings reached the observed rise, but 25 of 889 grid positions and 18 of 294 bright stars did. These counts include real field variability and do not give a false-alarm probability.

A negative residual north of B coincides with flagged pixels in one 2015 exposure. Fitting it separately gives +79 nJy, and excluding the north side gives +76 to +81 nJy. Different sky models and fitting radii give +56 to +94 nJy.

I also added the two neighbours *before* matching the 2015 surroundings. With a tilted background inside 0.22″, no simulated non-return matched B's rise in either set of 200. With a curved background inside 0.18″, 10 and 11 did. The evidence depends on how the surrounding light is modelled.

The data favour a partial return of light near B, but they cannot establish that one individual star recovered. The separate parent source, HSC 85058936, shows its known decline. This check does not decide its fate.

*OpenAI Codex assisted with the analysis and writing. Gemini Neon reviewed the copy.*

*This report was generated using [Cowboy Cloud](https://cowboy.inc).*
