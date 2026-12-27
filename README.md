# Agrivoltaic layout trade-offs in Flanders: PV energy vs. light for the crop

A small, open modelling study of two agrivoltaic (Agri-PV) layouts for a site in Genk, Belgium.
It asks a simple design question: **for the same module area per hectare, how much electricity
does each layout produce, and how much light – and how evenly – does it leave for the crop?**

Author: Kiumars Nourani Yazdan Abad · Status: personal learning project (December 2026), work in progress

## What is modelled

| Step | Script | Content |
|---|---|---|
| 1 | `step1_baseline_pv.py` | Baseline fixed PV system: sun position, Perez transposition, SAPM cell temperature, PVWatts DC/AC with 14 % system losses; tilt sensitivity |
| 2 | `step2_agripv_layouts.py` | Two Agri-PV layouts: PV yield with pvlib's infinite-sheds model, and a self-written 2-D model of ground irradiance between the rows |

**Layouts (row pitch 8 m and 12 m, collector width 2 m):**
- **A – Stilted, south-facing:** 25° tilt, module centre 4 m above ground (machinery passes underneath), monofacial.
- **B – Vertical, east/west-facing:** vertical bifacial modules (bifaciality 0.7), centre 1.5 m, rows north–south.

**Ground-light model (own implementation, step 2):** for each hour and each point across the row pitch,
ground irradiance = beam on the horizontal × (point outside every row's shadow) + diffuse × sky view factor.
Shadows are found by projecting the module edges onto the ground along the sun's profile angle; the 2-D
isotropic sky view factor is integrated over the unobstructed angles, VF = ½ Σ (sin θ₂ − sin θ₁).
Results are expressed as % of an open field.

Weather: NASA POWER hourly data for 2023 (PVGIS TMY was temporarily unavailable; a PVGIS comparison is planned).

## Results (Genk, NASA POWER 2023)

**Step 1 – tilt sensitivity (fixed south-facing system):**

| Tilt | POA (kWh/m²) | Specific yield (kWh/kWp) |
|---|---|---|
| 10° | 1224 | 981 |
| 20° | 1297 | 1037 |
| 35° | 1351 | 1080 |
| 50° | 1336 | 1069 |

The optimum is near 35–40° and the curve is flat around it (50° costs ~1 %), which leaves room to adapt the
geometry for the crop at a small energy cost. A steeper tilt shifts production from summer to winter.
Raising the temperature coefficient from −0.35 to −0.45 %/°C lowered the yield by only 0.7 % in this cool climate.

**Step 2 – layouts:**

| | A, pitch 8 m | B, pitch 8 m | A, pitch 12 m | B, pitch 12 m |
|---|---|---|---|---|
| Specific yield (kWh/kWp) | 996 | 835 | 1000 | 878 |
| Energy (MWh/ha/yr) | 523 | 439 | 350 | 307 |
| Ground light Apr–Sep, mean (% open field) | 72.7 | 76.3 | 81.3 | 83.3 |
| Ground light Apr–Sep, minimum (%) | 52.2 | 65.2 | 54.2 | 67.7 |
| Ground light Apr–Sep, maximum (%) | 85.1 | 94.7 | 94.2 | 97.2 |
| Spatial variation, max − min (percentage points) | 32.9 | 29.5 | 40.0 | 29.4 |

Variations are calculated from unrounded values, so they can differ by 0.1 from the rounded rows above.
Ground points are spaced 5 cm apart for both pitches.

**Sensitivity to the uncropped strip next to the posts (layout B only).** Under the vertical layout the posts stand
on the ground, and a strip on each side of a row is not cropped. Its width is not known and should be agreed with
farmers, so the cropped-area statistics are computed for several widths (each side of the row). Under layout A the
modules are 4 m high and the ground below is cropped, so only the 0 m case applies; in any case the strip
does not change A's spatial variation (32.9 and 40.0 points for every width), because its brightest and darkest
points are more than 1 m from the row.

| Strip width (each side) | 0 m | 0.25 m | 0.5 m | 1.0 m |
|---|---|---|---|---|
| B, pitch 8 m: mean light (%) | 76.3 | 75.7 | 75.8 | 77.1 |
| B, pitch 8 m: spatial variation (pp) | 29.5 | 17.4 | 17.4 | 17.4 |
| B, pitch 12 m: mean light (%) | 83.3 | 83.1 | 83.4 | 84.6 |
| B, pitch 12 m: spatial variation (pp) | 29.4 | 23.4 | 23.4 | 23.4 |

Once the narrow peak directly beside the posts is excluded (for widths from 0.25 to 1.0 m), the variation under B no longer
depends on the strip width: the result is robust to this assumption.

The strip also costs land: 1 m on each side takes 25 % of the area out of cropping at 8 m pitch and about 17 % at
12 m (0.25 m on each side: about 6 % and 4 %). The cost therefore depends on the same farmer-set width, and it
matters for the land equivalent ratio (LER).

![Ground light, pitch 8 m](step2_ground_light_pitch_8.0.png)
![Ground light, pitch 12 m](step2_ground_light_pitch_12.0.png)

**Observations**
- At 8 m pitch, layout A produces ~19 % more energy per hectare; layout B leaves more light and spreads it more evenly. Over the cropped
  area (strip ≥ 0.25 m excluded beside the posts), the spatial variation under B is 17.4 points, against 32.9 under A.
- Under A, a ~2 m strip on the north side of each row receives only ~52–58 % light over the growing season (8 m pitch),
  largely because the midday shadow moves by less than 1 m between May and early August. Under B, the
  shadow sweeps from one side of the row in the morning to the other in the afternoon and almost disappears
  at noon, so the light is spread more evenly.
- A wider pitch raises the mean light but does not remove the dark strip under layout A: its minimum barely
  changes (52 → 54 %) while the maximum rises, so the spatial variation grows (33 → 40 points). Under B the
  cropped-area variation also grows, but less (17.4 → 23.4 points): the middle of the alley gets brighter while the
  darkest points, about 1 m from each row, stay near 65–68 %.
- None of the four cases meets both parts of the example target in Next steps. B at 8 m meets the uniformity part
  (17.4 points) but not the light part (~76 %); B at 12 m meets the light part (~83 %) but not the uniformity part
  (23.4 points); A fails the uniformity part at both pitches (32.9 and 40.0 points). A pitch between 8 and 12 m
  for layout B is the obvious candidate for the optimisation step.
- Row pitch is a strong design lever: from 8 to 12 m the energy per hectare drops by about one third and the
  mean ground light rises by 7–9 percentage points. The bifacial vertical layout gains more specific yield from
  a wider pitch (835 → 878 kWh/kWp) because of less row-to-row shading and more ground-reflected light on the rear.
- Which layout is "better" depends on the crop and on the farmer's practice (light demand, uniform ripening,
  machinery access, protection from weather) – criteria that have to come from the farmers themselves.

## Limitations
- Infinitely long rows; opaque modules; no light through gaps between modules.
- Isotropic diffuse sky in the ground model (Perez is used for the PV plane in step 1).
- Light reflected from the ground or the modules onto the crop is ignored.
- The peak at x = 0 for layout B is the point directly below the module (in practice the mounting posts). It is handled
  by excluding an uncropped strip beside each row; the width of that strip is an assumption (see the sensitivity table).
- No crop model yet: ground irradiance is used as a proxy for crop light.
- One real year (2023) of coarse-resolution NASA POWER data; the absolute level is probably higher than a PVGIS TMY.
- The east/west asymmetry under layout B may partly come from the timestamp convention of the hourly data; to be checked.

## Next steps
1. Repeat with the PVGIS TMY and compare the two weather sources.
2. Add a simple crop response model (e.g. radiation-use efficiency with shade tolerance) and compute the land equivalent ratio (LER).
3. Optimise pitch, height and tilt for a target such as "Apr–Sep mean ground light ≥ 80 % of open field, and spatial variation across the cropped area (max − min) ≤ 20 percentage points" – targets that should be set with farmers.

## How to run
```
python -m venv venv
venv\Scripts\activate          # Windows
pip install pvlib matplotlib
python step1_baseline_pv.py
python step2_agripv_layouts.py
```
Set `PITCH` in `step2_agripv_layouts.py` to 8.0 or 12.0 and run it once for each; the output file names include the pitch.
`WEATHER_SOURCE = "NASA"` reproduces the results above; `"PVGIS"` or `"auto"` select the PVGIS TMY.

Tested with Python 3.14 and pvlib 0.16.2.
