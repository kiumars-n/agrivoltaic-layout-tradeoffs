"""
Step 2 - Two agrivoltaic layouts in Genk, Belgium: PV energy vs. light on the crop.

Layouts (same row pitch and module width, so the same module area per hectare):
  A) "Stilted"  : south-facing, 25 deg tilt, module centre 4.0 m above ground,
                  rows run east-west, monofacial.
  B) "Vertical" : vertical bifacial modules facing east/west, centre 1.5 m above
                  ground, rows run north-south.

For each layout the script computes
  1. PV specific yield (kWh/kWp) and energy per hectare, using pvlib's
     infinite-sheds model (row-to-row shading, rear-side irradiance) + PVWatts.
  2. Light on the ground between the rows, with a small 2-D model written here:
       - direct beam: is the ground point in the shadow of any row this hour?
       - diffuse light: isotropic sky view factor of the ground point,
         with the module rows blocking part of the sky.
     Result: annual and growing-season (Apr-Sep) irradiation on the ground,
     as % of an open field without panels, across the row pitch.

Main simplifications (write these in the README - they are discussion points):
  - rows are infinitely long and modules are opaque (no light through gaps/glass)
  - diffuse sky light is isotropic (no circumsolar / horizon brightening)
  - light reflected from the ground or modules onto the ground is ignored
  - no crop model yet: "light on the ground" is used as a proxy for crop light

Run:  python step2_agripv_layouts.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pvlib
from pvlib.bifacial import infinite_sheds

# ---------------- Weather data source ----------------
# "NASA"  : NASA POWER hourly 2023 (used for all results in the README)
# "PVGIS" : PVGIS TMY (local file tmy_genk.json if present, else the API)
# "auto"  : try PVGIS first, fall back to NASA POWER
WEATHER_SOURCE = "NASA"

# ---------------- Site ----------------
LAT, LON, ALTITUDE, TZ = 50.96, 5.50, 60, "Europe/Brussels"
ALBEDO = 0.2

# ---------------- Layouts ----------------
MODULE_WIDTH = 2.0      # m, collector width seen in the cross-section
PITCH = 8.0            # m, row-to-row distance  -> GCR = MODULE_WIDTH / PITCH
LAYOUTS = {
    "A_stilted_south": dict(tilt=25, azimuth=180, height=4.0, bifaciality=0.0),
    "B_vertical_EW":   dict(tilt=90, azimuth=90,  height=1.5, bifaciality=0.7),
}
# PV model parameters (same as step 1)
P_DC0 = 1000.0
GAMMA_PDC = -0.0035
INVERTER_EFF = 0.96
SYSTEM_LOSSES = pvlib.pvsystem.pvwatts_losses() / 100
STC_MODULE_EFF = 0.21   # module efficiency, used only to convert kWp <-> m2
# Width (m, on each side of a row) of the strip next to the posts that is not cropped.
# Unknown in practice -> sensitivity analysis over several values (to be set with farmers).
NO_CROP_STRIPS = [0.0, 0.25, 0.5, 1.0]


def load_weather(source=WEATHER_SOURCE):
    """Return hourly weather (local time) and a label for the chosen source."""
    def from_nasa():
        w, _ = pvlib.iotools.get_nasa_power(
            LAT, LON, start="2023-01-01", end="2023-12-31",
            parameters=["dni", "dhi", "ghi", "temp_air", "wind_speed"])
        w[["ghi", "dni", "dhi"]] = w[["ghi", "dni", "dhi"]].fillna(0)
        w[["temp_air", "wind_speed"]] = w[["temp_air", "wind_speed"]].interpolate()
        return w, "NASA POWER hourly 2023"

    def from_pvgis():
        if os.path.exists("tmy_genk.json"):
            w, _ = pvlib.iotools.read_pvgis_tmy("tmy_genk.json", pvgis_format="json")
            return w, "PVGIS TMY (local file)"
        w, _ = pvlib.iotools.get_pvgis_tmy(LAT, LON)
        return w, "PVGIS TMY (API)"

    if source == "NASA":
        w, src = from_nasa()
    elif source == "PVGIS":
        w, src = from_pvgis()
    elif source == "auto":
        try:
            w, src = from_pvgis()
        except Exception as err:
            print(f"PVGIS not available ({type(err).__name__}); using NASA POWER ...")
            w, src = from_nasa()
    else:
        raise ValueError('WEATHER_SOURCE must be "NASA", "PVGIS" or "auto"')
    w.index = w.index.tz_convert(TZ)
    return w, src


# ---------------- 2-D ground-light model ----------------
def module_edges(tilt, height, width=MODULE_WIDTH):
    """Endpoints (u, z) of one module in the cross-section.
    u is horizontal, positive in the direction the module faces."""
    b = np.radians(tilt)
    du, dz = 0.5 * width * np.cos(b), 0.5 * width * np.sin(b)
    return np.array([[+du, height - dz], [-du, height + dz]])


def sky_view_factor(x, edges, pitch=PITCH, n_rows=30, n_angles=1801):
    """Isotropic-sky view factor of ground points x (2-D, infinite rows).
    A ground strip sees the sky between angles theta1..theta2 (from vertical)
    with view factor 0.5*(sin(theta2) - sin(theta1)); open field = 1."""
    theta = np.linspace(-np.pi / 2, np.pi / 2, n_angles)
    dtheta = theta[1] - theta[0]
    vf = np.empty_like(x)
    for i, xi in enumerate(x):
        blocked = np.zeros_like(theta, dtype=bool)
        for k in range(-n_rows, n_rows + 1):
            ang = np.arctan2(edges[:, 0] + k * pitch - xi, edges[:, 1])
            blocked |= (theta >= ang.min()) & (theta <= ang.max())
        vf[i] = 0.5 * np.sum(np.cos(theta[~blocked])) * dtheta
    return vf


def sunlit_fraction(x, edges, zenith, azimuth, row_azimuth, pitch=PITCH):
    """Boolean array [hours, points]: True where the ground point gets direct sun."""
    zen, az = np.radians(zenith), np.radians(azimuth)
    # sun direction projected into the cross-section plane: (du, dz)
    du = np.sin(zen) * np.cos(az - np.radians(row_azimuth))
    dz = np.cos(zen)
    up = dz > 0.01                                    # sun above horizon
    slope = np.where(up, du / np.where(up, dz, 1), 0)  # du/dz
    # shadow of each module edge on the ground: u_ground = u_edge - z_edge * du/dz
    s = edges[:, 0][None, :] - edges[:, 1][None, :] * slope[:, None]
    s_min, s_max = s.min(axis=1), s.max(axis=1)
    # point x is shaded if (x - s_min) mod pitch < shadow length
    length = s_max - s_min
    length = np.where(length < 1e-9, 0.0, length)   # remove round-off
    rel = np.mod(x[None, :] - s_min[:, None], pitch)
    shaded = rel < length[:, None]
    shaded |= (length[:, None] >= pitch)
    return (~shaded) & up[:, None]


# ---------------- Run ----------------
weather, source = load_weather()
print("Weather data source:", source)
loc = pvlib.location.Location(LAT, LON, tz=TZ, altitude=ALTITUDE)
sp = loc.get_solarposition(weather.index)
ghi, dni, dhi = weather["ghi"], weather["dni"], weather["dhi"]
temp_params = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"]["open_rack_glass_glass"]

x = np.linspace(0, PITCH, round(PITCH / 0.05) + 1)[:-1]   # ground points every 5 cm
season = weather.index.month.isin([4, 5, 6, 7, 8, 9])
open_annual = ghi.sum() / 1000               # kWh/m2, open field
open_season = ghi[season].sum() / 1000

results, profiles = {}, {}
for name, L in LAYOUTS.items():
    # ---- 1. PV energy (pvlib infinite sheds) ----
    irr = infinite_sheds.get_irradiance(
        surface_tilt=L["tilt"], surface_azimuth=L["azimuth"],
        solar_zenith=sp["apparent_zenith"], solar_azimuth=sp["azimuth"],
        gcr=MODULE_WIDTH / PITCH, height=L["height"], pitch=PITCH,
        ghi=ghi, dhi=dhi, dni=dni, albedo=ALBEDO, bifaciality=L["bifaciality"])
    poa = irr["poa_global"].fillna(0)
    t_cell = pvlib.temperature.sapm_cell(poa, weather["temp_air"],
                                         weather["wind_speed"], **temp_params)
    p_dc = pvlib.pvsystem.pvwatts_dc(poa, t_cell, P_DC0, GAMMA_PDC) * (1 - SYSTEM_LOSSES)
    p_ac = pvlib.inverter.pvwatts(p_dc, pdc0=P_DC0, eta_inv_nom=INVERTER_EFF).clip(lower=0)
    yield_kwh_kwp = p_ac.sum() / 1000
    # module area per hectare = GCR * 10000 m2 -> kWp per ha
    kwp_per_ha = (MODULE_WIDTH / PITCH) * 10000 * STC_MODULE_EFF
    mwh_per_ha = yield_kwh_kwp * kwp_per_ha / 1000

    # ---- 2. Light on the ground ----
    edges = module_edges(L["tilt"], L["height"])
    vf = sky_view_factor(x, edges)
    lit = sunlit_fraction(x, edges, sp["apparent_zenith"].values,
                          sp["azimuth"].values, L["azimuth"])
    beam_h = (dni * np.cos(np.radians(sp["apparent_zenith"]))).clip(lower=0).values
    ground = beam_h[:, None] * lit + dhi.values[:, None] * vf[None, :]   # W/m2
    ground = pd.DataFrame(ground, index=weather.index)
    annual_profile = ground.sum() / 1000 / open_annual * 100            # % of open field
    season_profile = ground[season].sum() / 1000 / open_season * 100
    profiles[name] = season_profile.values

    results[name] = {
        "Specific yield (kWh/kWp)": round(yield_kwh_kwp),
        "Energy (MWh/ha/yr)": round(mwh_per_ha),
        "Ground light, annual mean (% open field)": round(annual_profile.mean(), 1),
        "Ground light, Apr-Sep mean (%)": round(season_profile.mean(), 1),
        "Ground light, Apr-Sep min (%)": round(season_profile.min(), 1),
        "Ground light, Apr-Sep max (%)": round(season_profile.max(), 1),
        "Position of max, x (m)": round(x[season_profile.values.argmax()], 1),
        "Spread, max - min (pp)": round(season_profile.max() - season_profile.min(), 1),
    }
    # spatial variation over the cropped area only, for each assumed no-crop strip
    for w in NO_CROP_STRIPS:
        # keep points at least w metres away from the row at x = 0 (and x = PITCH)
        crop = (x >= w - 1e-9) & (x <= PITCH - w + 1e-9)
        prof = season_profile.values[crop]
        results[name][f"Cropped area, strip {w:.2f} m: mean (%)"] = round(prof.mean(), 1)
        results[name][f"Cropped area, strip {w:.2f} m: spread (pp)"] = round(prof.max() - prof.min(), 1)

table = pd.DataFrame(results)
print(f"\nOpen field GHI: {open_annual:.0f} kWh/m2/yr ({open_season:.0f} in Apr-Sep)")
print(f"Row pitch {PITCH} m, module width {MODULE_WIDTH} m, GCR {MODULE_WIDTH/PITCH:.2f}\n")
print(table.to_string())
table.to_csv(f"step2_results_pitch_{PITCH:.1f}.csv")

# ---------------- Plot: light across the row pitch ----------------
fig, ax = plt.subplots(figsize=(8, 4))
for name, prof in profiles.items():
    ax.plot(x, prof, label=name.replace("_", " "))
ax.axhline(100, color="grey", ls="--", lw=0.8, label="open field")
ax.set_xlabel("Position across the row pitch (m)")
ax.set_ylabel("Apr-Sep ground irradiation (% of open field)")
ax.set_title(f"Light reaching the crop between PV rows, pitch {PITCH:.1f} m - Genk ({source})", fontsize=9)
ax.set_ylim(0, 110)
ax.legend()
plt.tight_layout()
plt.savefig(f"step2_ground_light_pitch_{PITCH:.1f}.png", dpi=150)
print(f"\nSaved: step2_results_pitch_{PITCH:.1f}.csv, step2_ground_light_pitch_{PITCH:.1f}.png")
