"""numerical simulation of plant carbon balance"""

from datetime import datetime
from matplotlib.dates import DateFormatter, HourLocator
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import plantbox as pb
from plantbox.functional.phloem_flux import PhloemFluxPython  # |\label{l52:importLib}|
from plantbox.functional.PlantHydraulicParameters import PlantHydraulicParameters
from plantbox.visualisation import figure_style
import plantbox.visualisation.vtk_plot as vp


def getWeatherData(t):
    """get the weather data for time t (days)"""
    diffDt = abs(pd.to_timedelta(weatherData["time"]) - pd.to_timedelta(t % 1, unit="D"))
    line_data = np.where(diffDt == min(diffDt))[0][0]
    return weatherData.iloc[line_data]


# Parameters and variables
plant_age = 7.3  # initial plant age (day)
sim_time = 0.5  # days
dt = 1.0 / 24.0
n_steps = int(sim_time / dt)
depth = 60
p_mean = -600  # mean soil water potential (cm)

# Weather data
path = pb.data_path() + "/functional/climate/"
weatherData = pd.read_csv(path + "Selhausen_weather_data.txt", delimiter="\t")

# Plant
plant = pb.MappedPlant(seednum=2)
path = pb.data_path() + "/structural/plant/"
filename = "Triticum_aestivum_test_2021_shapeType2"  # "Triticum_aestivum_adapted_2023"
plant.readParameters(path + filename + ".xml")

sdf = pb.SDF_PlantBox(np.inf, np.inf, depth)
plant.setGeometry(sdf)
verbose = False
plant.initialize(verbose)
plant.simulate(plant_age, verbose)

# Soil
def picker(_x, _y, z):
    """soil grid cell index for position (_x, _y, z)"""
    return max(int(np.floor(-z)), -1)  # aboveground nodes get index -1


p_bot = p_mean + depth / 2
p_top = p_mean - depth / 2
sx = np.linspace(p_top, p_bot, depth)  # soil water potential per voxel
plant.setSoilGrid(picker)

# Plant functional properties
params = PlantHydraulicParameters()  # |\label{l52:hydraulic}|
params.read_parameters(pb.data_path() + "/functional/plant_hydraulics/wheat_Giraud2023adapted")  # |\label{l52:hydraulic_end}|
hm = PhloemFluxPython(plant, params)  # |\label{l52:phloempy}|
hm.wilting_point = -10000
path = pb.data_path() + "/functional/"
hm.read_photosynthesis_parameters(filename=path + "plant_photosynthesis/photosynthesis_parameters2025")  # |\label{l52:read}|
hm.read_phloem_parameters(filename=path + "plant_sucrose/phloem_parameters2025")  # |\label{l52:read2}|
hm.solver = 32  # KLU (direct sparse solver): faster and more accurate than the default 1 (SPFGMR without preconditioner)
# list_data = hm.get_phloem_data_list() # option of data that can be obtained from the phloem model # |\label{l52:outputOptions}|
# hm.write_phloem_parameters(filename= 'phloem_parameters')  # |\label{l52:read_end}|

time = []
cumulAssimilation = 0.0
cumulTranspiration = 0.0
CSTs, Q_Rm_is, Q_Gr_is, Q_Exud_is, Q_Water_is, hxs = [], [], [], [], [], []

# Simulation loop
for i in range(n_steps):
    # Weather variables
    weatherData_i = getWeatherData(plant_age)  # |\label{l52:weather}|

    # Plant growth
    plant_age += dt
    plant.simulate(dt, False)  # |\label{l52:plant}|

    # Plant transpiration and photosynthesis
    hm.pCO2 = weatherData_i["co2"]  # |\label{l52:pCO2}|
    es = hm.get_es(weatherData_i["Tair"])
    ea = es * weatherData_i["RH"]

    hm.solve(sim_time=plant_age, rsx=sx, cells=True, ea=ea, es=es, PAR=weatherData_i["PAR"] * (24 * 3600) / 1e4, TairC=weatherData_i["Tair"], verbose=0)  # |\label{l52:solve}|

    # Plant inner carbon balance
    hm.Ag4Phloem = np.maximum(hm.Ag4Phloem, 0.0)  # no leaf net respiration (negative net assimilation, e.g. at night)
    hm.solve_phloem_flow(dt)  # |\label{l52:balance}|

    # Post processing
    cumulAssimilation += np.sum(np.maximum(hm.get_net_assimilation(), 0.0)) * dt  #  [mol CO2]
    cumulTranspiration += np.sum(hm.get_transpiration()) * dt  # [cm3]
    C_ST = hm.get_phloem_data(data="sieve tube concentration")
    Q_Rm = hm.get_phloem_data(data="maintenance respiration", doSum=True)  # cumulative
    Q_Exud = hm.get_phloem_data(data="exudation", doSum=True)
    Q_Gr = hm.get_phloem_data(data="growth", doSum=True)
    Q_out = Q_Rm + Q_Exud + Q_Gr
    Q_Rm_i = hm.get_phloem_data(data="maintenance respiration", last=True, doSum=True)  # last time step
    Q_Exud_i = hm.get_phloem_data(data="exudation", last=True, doSum=True)
    Q_Gr_i = hm.get_phloem_data(data="growth", last=True, doSum=True)
    Q_out_i = Q_Rm_i + Q_Exud_i + Q_Gr_i

    n = round(float(i) / float(n_steps - 1) * 100.0)
    print(f"\n[{'*' * n}{' ' * (100 - n)}]")
    print(f"\t\tat {int(np.floor(plant_age))}d {int((plant_age % 1) * 24)}h, PAR: {round(weatherData_i['PAR'] * 1e6)} (mumol m-2 s-1)")
    print(f"cumulative: transpiration {cumulTranspiration:5.2e} (cm3)\tnet assimilation {cumulAssimilation:5.2e} (mol)")
    print(f"sucrose concentration in sieve tube (mmol cm-3):\n\tmean {np.mean(C_ST):.2e}\tmin {min(C_ST):5.2e}\tmax {max(C_ST):5.2e}")
    print(f"aggregated sink repartition at last time step (%):\n\tRm {Q_Rm_i / Q_out_i * 100:5.1f}\tGr {Q_Gr_i / Q_out_i * 100:5.1f}\tExud {Q_Exud_i / Q_out_i * 100:5.1f}")
    print(f"total aggregated sink repartition (%):\n\tRm {Q_Rm / Q_out * 100:5.1f}\tGr {Q_Gr / Q_out * 100:5.1f}\tExud {Q_Exud / Q_out * 100:5.1f}")

    time.append(datetime.strptime(weatherData_i["time"], "%H:%M:%S"))
    Q_Rm_is.append(Q_Rm_i / dt)
    Q_Exud_is.append(Q_Exud_i / dt)
    Q_Gr_is.append(Q_Gr_i / dt)
    CSTs.append(np.mean(C_ST))
    Q_Water_is.append(np.sum(hm.get_transpiration()))
    hx = hm.get_water_potential()
    hxs.append(np.mean(hx))

# Plot results
fig, ax_ = figure_style.subplots11large(3, 2)
ax_[0, 0].plot(time, Q_Water_is, "tab:blue")
ax_[0, 0].set(xlabel="Time (hh:mm)", ylabel="Total transpiration\nrate (cm3 day-1)")
ax_[1, 0].plot(time, hxs, "tab:blue")
ax_[1, 0].set(xlabel="Time (hh:mm)", ylabel="Mean plant water\npotential (cm)")
ax_[2, 0].plot(time, Q_Gr_is, "tab:red")
ax_[2, 0].set(xlabel="Time (hh:mm)", ylabel="Total growth\nrate (mmol day-1)")
ax_[0, 1].plot(time, CSTs, "k")
ax_[0, 1].set(xlabel="Time (hh:mm)", ylabel="Mean phloem sucrose\nconcentration (mmol cm-3)")
ax_[1, 1].plot(time, Q_Rm_is, "k")
ax_[1, 1].set(xlabel="Time (hh:mm)", ylabel="Total respiration\nrate (mmol day-1)")
ax_[2, 1].plot(time, Q_Exud_is, "tab:brown")
ax_[2, 1].set(xlabel="Time (hh:mm)", ylabel="Total exudation\nrate (mmol day-1)")
panel_labels = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)"]
for ax, label in zip(ax_.flatten(), panel_labels):
    ax.text(
        0.02, 0.9, label,
        transform=ax.transAxes,
        fontsize=14,
        fontweight="bold",
        va="top",
        ha="left"
    )
    ax.xaxis.set_major_locator(HourLocator(range(0, 25, 1)))
    ax.xaxis.set_major_formatter(DateFormatter("%H:%M"))
    ax.fmt_xdata = DateFormatter("%H:%M")
    fig.autofmt_xdate()
fig.tight_layout()
plt.savefig("./results/figure5_2_numerical.png", dpi=300, bbox_inches="tight")
plt.show()

ana = pb.SegmentAnalyser(plant.mappedSegments())
ana.addData("[sucrose]\n(mmol/cm3)", C_ST)

vp.plot_plant(ana,p_name = "[sucrose]\n(mmol/cm3)")