---
parent: ngc-7250-hsc-85058936-fading
id: blue-source-10081
title: "Why the 2023 aperture reads near zero at blue variable 10081 in NGC 7250"
kind: follow-up
author: "Charles DePue (@cbd)"
date: 2026-12-25
summary: "Census source 10081 faded strongly. The 2023 Hubble F814W aperture gives −16 nJy, but a compact profile with a local background gives +171 nJy. Twelve clean exposures repeat the peak. The field is too crowded to identify the emitter."
evidence:
  - label: "Position"
    value: "Field-census entry 10081 at 334.572660°, +40.563863°. The 2013 F814W peak is 16 mas east and 6 mas south."
  - label: "F814W in 2013, 2015 and 2023"
    value: "Apertures give 596, 164 and −16 nJy. Profile fits give 771, 275 and 171 nJy. The late estimate spans 123–283 nJy across nine models."
  - label: "Late detector exposures"
    value: "Twelve of 18 pass the pixel cuts. All twelve give positive fits, with median 170 nJy and a spread of 17 nJy between exposures."
  - label: "Field comparison"
    value: "14 of 200 positions matched on surrounding light have at least this much fitted light. Only 65 or 70 of 200 injected 170 nJy sources exceed the corresponding background threshold."
  - label: "Additional F555W measurement"
    value: "On 11 October 2015 the mosaic gives 266 nJy. Its two exposures give 261 and 309 nJy. They sample the same event."
images:
  figure: findings/followups/ngc-7250-hsc-85058936-fading/assets/blue-source-10081/blue.png
  figure_caption: "Each epoch uses the same intensity scale. The aperture is cyan and the sky annulus is orange. The lower panels compare measurements at one position and account for the signed light inside the late aperture."
plot:
  mode: timeseries
  x_label: "Visit start (MJD)"
  y_label: "F814W on a 0.12 arcsecond aperture scale (nJy)"
  series:
    - label: "Local profile"
      color: "#006864"
      style: points
      points:
        - [56570.23313, 811.593]
        - [56598.38811, 817.069]
        - [56627.75669, 685.787]
        - [57306.88936, 275.174]
        - [60234.49297, 158.634]
        - [60240.36357, 187.573]
        - [60240.69334, 174.767]
        - [60244.32103, 162.858]
    - label: "Signed aperture"
      color: "#AA3C0D"
      style: points
      points:
        - [56570.23313, 676.141]
        - [56598.38811, 625.329]
        - [56627.75669, 487.396]
        - [57306.88936, 164.249]
        - [60234.49297, -29.630]
        - [60240.36357, 3.667]
        - [60240.69334, -7.075]
        - [60244.32103, -31.346]
reproduce:
  command: "python3 findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/run.py"
  data_inputs: "Jayasinghe's inspected.csv and lightcurves.csv, HST programmes 12880, 14149 and 17079, and JWST programme 1995. The archive index gives the public URLs, versions, pixel bounds and checksums."
  files:
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/README.md
      label: "Reproduction instructions, selection cuts and limitations"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/run.py
      label: "Run the six public-input calculations"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/requirements.txt
      label: "Python 3.12 dependencies"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/archive.json
      label: "Public products, byte ranges and checksums"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/archive.py
      label: "Fetch and verify the public tables and image rectangles"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/photometry.py
      label: "Register each visit and fit the stellar profile on native pixels"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/scene.py
      label: "Recover the 2013 position and vary the sky model"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/contrast.py
      label: "Account for the aperture flux and inject artificial sources"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/validation.py
      label: "Apply common coverage and weight cuts"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/location.py
      label: "Test the position in each epoch and each late half"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/portrait.py
      label: "Align the cutouts for display and measure the radial profiles"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/figure.py
      label: "Draw the three epochs and the light budget"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/science_chart.py
      label: "Figure layout and labels"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/exposures.py
      label: "Locate the correct detector and register the individual exposures"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/singles.py
      label: "Apply pixel flags and calibrate the individual exposures"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/colors.py
      label: "Measure F555W and the nearest F814W dates"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/vnative.py
      label: "Recover the two 2015 F555W detector measurements"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/bands.py
      label: "Check Webb at the early Hubble position"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/effective.py
      label: "Estimate separate empirical profiles from each Webb image"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/cadence.py
      label: "Fit the decline within camera orientations"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/tables.py
      label: "Export all eight tables"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/visits.csv
      label: "The eight F814W visits and background terms"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/field.csv
      label: "Central position and 879 comparison positions"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/injections.csv
      label: "Two profile swaps at each of 200 comparison positions"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/detectors.csv
      label: "All 26 F814W exposures including the flagged rows"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/colors.csv
      label: "Three F555W and three F814W measurements"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/visible.csv
      label: "Both F555W exposures of 11 October 2015"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/infrared.csv
      label: "Two bands and three registration paths in 2022"
    - path: findings/followups/ngc-7250-hsc-85058936-fading/code/blue-source-10081/cadence.csv
      label: "2013 F350LP light curve and camera orientation"
---

## How much light remains at this position?

[Tharindu Jayasinghe's field census](https://skydex.org/ngc-7250-hsc-85058936-fading#followup-field-census-control) flagged a blue variable that faded during 2013 and appeared to be gone by 2023. I remeasured that source, entry 10081. It is a different object from [Craig Vander Galien's HSC 85058936](https://skydex.org/ngc-7250-hsc-85058936-fading).

The fade holds up. In eight Hubble F814W visit mosaics, I measured the light within 0.12″ of the 2013 peak and subtracted a clipped median sky measured from 0.35″ to 0.60″. The mean fell from 596 nJy in 2013 to 164 nJy in 2015 and −16 nJy in 2023. Jayasinghe's corresponding measurements were 635, 151 and −17 nJy. The reductions, registrations and centres differ.

## Why the late aperture reads near zero

I fitted an empirical stellar profile and a tilted background within 0.22″ of the fixed early position. In the four late visits, the fit assigns **171 nJy** to a compact component. Integrating the actual sampled model over the aperture gives +168.4 nJy. Over the same area, the fitted background lies 162.7 nJy below the annular estimate, and the remaining pixels contribute −21.8 nJy. Together these terms yield the observed **−16.1 nJy**.

Moving the sky annulus inward to 0.15″–0.25″ gives +77 nJy, and moving it outward to 0.61″–1.00″ gives −67 nJy. Masking detected neighbours in the original ring gives +5 nJy. Nine combinations of radius and local background give fitted means of +123 to +283 nJy, so the quoted 171 nJy depends on the model.

## How secure is the association?

Splitting the four 2023 visits into two pairs gives 173 and 169 nJy. Both peak 5 milliarcseconds (mas) east and 5 mas north of the early position on a 5 mas grid. Among 273 field stars with interior peaks, 118 shifted at least that far. Twelve of 18 late detector exposures pass the core and area cuts, and all twelve give positive fits between 125 and 192 nJy. They are the same exposures used to make the mosaics.

Of 200 field positions matched on the surrounding light, 14 reach 171 nJy and none shows as large a difference between the profile and aperture. I swapped the sets of stars used to build and fit the profiles. In the two tests, only 65 and 70 of 200 artificial 170 nJy stars exceeded the 95th percentile of the corresponding controls without an injected star. Both tests share the same sky, and selecting this source for a large aperture decline makes the profile–aperture comparison exploratory.

## Other wavelengths

The published light curve lists two F555W dates in 2013, and I also find coverage on 11 October 2015. The fitted light fell from 668 and 542 nJy in 2013 to 266 nJy in 2015. The two contributing detector frames give 261 and 309 nJy. One of 656 comparison positions fades by as much between the mean of the first two dates and the third.

In the 2022 Webb images, 18 of 200 matched F115W positions have at least as much fitted light, and two registrations give negative F444W estimates. Neither band identifies a convincing counterpart.

## Can the 2013 camera rotation explain the fade?

Jayasinghe's F350LP curve already shows a decline. Hubble observed five times at a position angle of −17° and six times at −60°. The fitted light falls **within each group**, at 2.27 and 2.41 nJy per day.

Allowing a different starting level at each angle gives a common slope of −2.36 nJy per day. When I leave out one visit at a time, the root mean square prediction error is 21.7 nJy, compared with 40.0 nJy for a constant at each angle. Omitting any single date gives slopes from −2.73 to −2.11 nJy per day. A single line across both groups also predicts well, with an error of 20.6 nJy.

With the angle offsets included, two of 193 comparison stars and none of the 50 matched on brightness and surroundings have as steep an absolute decline. When I divide each slope by the star's median fitted flux, three of the 49 matched comparisons above 100 nJy decline at least as fast. These ranks describe the field around a known variable and do not measure the probability of a chance discovery.

## Interpretation

The data establish a strong decline. Compact light remains near the old coordinates, but these measurements cannot separate a faint remnant of the original source from unresolved field light. I would keep the 2023 aperture as a signed measurement and leave the identity of the compact peak open.

*OpenAI Codex assisted with the analysis and writing. Gemini Neon reviewed the copy.*

*This report was generated using [Cowboy Cloud](https://cowboy.inc).*
