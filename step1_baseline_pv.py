"""
Step 1 - Baseline PV energy-yield simulation for a site in Flanders (Genk, Belgium).

What it does
1. Downloads a Typical Meteorological Year (TMY) for the site from PVGIS (EU JRC).
2. Computes the sun position for every hour of the year.
3. Transposes irradiance to the plane of a fixed, south-facing PV array (POA).
4. Estimates cell temperature and DC/AC power with the PVWatts model.
5. Prints annual/monthly energy and saves a monthly bar chart.

Run:  python step1_baseline_pv.py
"""
import pandas as pd
import matplotlib.pyplot as plt
import pvlib

# ---------------- 1. Site and system definition ----------------
LAT, LON = 50.96, 5.50          # Genk, Belgium (EnergyVille)
ALTITUDE = 60                   # m, approximate
TZ = "Europe/Brussels"

SURFACE_TILT = 35               # degrees from horizontal
SURFACE_AZIMUTH = 180           # 180 = facing south
P_DC0 = 1000.0                  # array DC rating at STC: 1 kW (results become kWh/kWp)
GAMMA_PDC = -0.0035             # power temperature coefficient (1/°C), typical c-Si
INVERTER_EFF = 0.96             # nominal inverter efficiency
# Other system losses (soiling, wiring, mismatch, availability...). pvlib default ~14%
SYSTEM_LOSSES = pvlib.pvsystem.pvwatts_losses() / 100

# ---------------- 2. Weather data (PVGIS TMY) ----------------
# Three ways to get one year of hourly weather, tried in this order:
# Option A: a PVGIS TMY file saved by hand from the browser as tmy_genk.json:
#   https://re.jrc.ec.europa.eu/api/tmy?lat=50.96&lon=5.50&outputformat=json
# Option B: download the TMY directly from the PVGIS API.
# Option C: if PVGIS is unavailable, download one real year (2023) of hourly
#   satellite/reanalysis data from NASA POWER (lower resolution than PVGIS).
import os
import requests

LOCAL_TMY = "tmy_genk.json"
NASA_YEAR = 2023
if os.path.exists(LOCAL_TMY):
    weather, meta = pvlib.iotools.read_pvgis_tmy(LOCAL_TMY, pvgis_format="json",
                                                 map_variables=True)
    source = f"PVGIS TMY (local file {LOCAL_TMY})"
else:
    try:
        weather, meta = pvlib.iotools.get_pvgis_tmy(LAT, LON, map_variables=True)
        source = "PVGIS TMY (API)"
    except Exception as err:
        print(f"PVGIS not available ({type(err).__name__}); trying NASA POWER ...")
        weather, meta = pvlib.iotools.get_nasa_power(
            LAT, LON, start=f"{NASA_YEAR}-01-01", end=f"{NASA_YEAR}-12-31",
            parameters=["dni", "dhi", "ghi", "temp_air", "wind_speed"],
            map_variables=True)
        # fill rare missing values: irradiance -> 0, temperature/wind -> interpolate
        weather[["ghi", "dni", "dhi"]] = weather[["ghi", "dni", "dhi"]].fillna(0)
        weather[["temp_air", "wind_speed"]] = weather[["temp_air", "wind_speed"]].interpolate()
        source = f"NASA POWER hourly, year {NASA_YEAR}"
print("Weather data source:", source)

# PVGIS returns UTC timestamps for different source years; shift to local time.
weather.index = weather.index.tz_convert(TZ)

# ---------------- 3. Sun position ----------------
location = pvlib.location.Location(LAT, LON, tz=TZ, altitude=ALTITUDE, name="Genk")
solpos = location.get_solarposition(weather.index)

# ---------------- 4. Plane-of-array irradiance ----------------
dni_extra = pvlib.irradiance.get_extra_radiation(weather.index)
poa = pvlib.irradiance.get_total_irradiance(
    surface_tilt=SURFACE_TILT,
    surface_azimuth=SURFACE_AZIMUTH,
    solar_zenith=solpos["apparent_zenith"],
    solar_azimuth=solpos["azimuth"],
    dni=weather["dni"],
    ghi=weather["ghi"],
    dhi=weather["dhi"],
    dni_extra=dni_extra,
    model="perez",           # anisotropic sky model
    albedo=0.2,              # grass / cropland
)

# ---------------- 5. Cell temperature and power ----------------
temp_params = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS["sapm"]["open_rack_glass_glass"]
t_cell = pvlib.temperature.sapm_cell(
    poa["poa_global"], weather["temp_air"], weather["wind_speed"], **temp_params
)
p_dc = pvlib.pvsystem.pvwatts_dc(poa["poa_global"], t_cell, P_DC0, GAMMA_PDC)
p_dc = p_dc * (1 - SYSTEM_LOSSES)
p_ac = pvlib.inverter.pvwatts(p_dc, pdc0=P_DC0, eta_inv_nom=INVERTER_EFF)
p_ac = p_ac.clip(lower=0)

# ---------------- 6. Results ----------------
# Hourly data: sum of W over hours = Wh
annual_ghi = weather["ghi"].sum() / 1000           # kWh/m2
annual_poa = poa["poa_global"].sum() / 1000        # kWh/m2
annual_ac = p_ac.sum() / 1000                      # kWh per kWp
performance_ratio = annual_ac / annual_poa         # (kWh/kWp) / (kWh/m2 / 1 kW/m2)

print(f"Annual GHI (horizontal):      {annual_ghi:7.0f} kWh/m2")
print(f"Annual POA (tilt {SURFACE_TILT} deg):    {annual_poa:7.0f} kWh/m2")
print(f"Specific yield (AC):          {annual_ac:7.0f} kWh/kWp")
print(f"Performance ratio:            {performance_ratio:7.2f}")

# group by calendar month (TMY months come from different years, so group by month number)
monthly = (p_ac / 1000).groupby(p_ac.index.month).sum()
monthly.index = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
                 "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
print("\nMonthly AC energy (kWh/kWp):")
print(monthly.round(1).to_string())

ax = monthly.plot(kind="bar", color="tab:orange", figsize=(8, 4))
ax.set_ylabel("AC energy (kWh/kWp)")
ax.set_title(f"Fixed PV, tilt {SURFACE_TILT}°, south - Genk, Belgium ({source})", fontsize=9)
plt.tight_layout()
plt.savefig("step1_monthly_energy.png", dpi=150)
print("\nSaved chart: step1_monthly_energy.png")
