
# this is a test file by Erik Kopp to test the alternative implementation of the perirhizal resistances (water) and solute flow

import os

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

import time

import sys; sys.path.append("../.."); sys.path.append("../../src/")
import plantbox as pb
#from plantbox import Perirhizal
from plantbox.functional.Perirhizal import PerirhizalPython
import plantbox.functional.van_genuchten as vg
from plantbox.visualisation import figure_style


# dumux rosi imports
from rosi.richards_flat import RichardsFlatWrapper as RichardsWrapper  # Python part, macroscopic soil model
#from richards import RichardsWrapper  # Python part
from rosi.richards_no_mpi import RichardsNoMPIWrapper  # Python part of cylindrcial
from rosi.rosi_richardsnc_cyl import RichardsNCCylFoam # C++ part (Dumux binding), macroscopic soil model


#numerics
import math
from scipy.optimize import fsolve, root_scalar
from numpy import linalg as LA

def safedivision(a,b):
    tol = 1.e-10
    return ((a*b)/(b*b+tol))


# parameters regarding the scenario

initial_waterpotential_list = [-100, -250, -1000, -10000] # initial waterpotential in [cm]
initial_soluteconcentration_list = [1.6e-6, ] # initial solute ocncentraiton [mol/cm3]
# daily_wateruptake_list = [-0.05, -0.1] # wateruptake per cell surface [cm3/(cm2d)] # TODO: remove this as it is unused
# wateruptake_func_list = [lambda t: 1, lambda t: sin(t*np.pi)+1] # function computing how the wateruptake changes throughout the day [1]
r_root_list = [0.02, 0.03] # root radius [cm]
r_prhiz_list = [0.6, 1.0] #outer radius of the perirhizal zone [cm]
length = 1 #default length of the segment, will not change the outcpme as all variables are assumed constant in this direction [cm]
root_conductivity_list = [1e-4, 1e-3] #[1/d], only used for tests of the perirhizal uptake as otherwise the wateruptake is prescribed

# the first parameter is for ntirate, the second for phosphate
# sources:  #TODO: finish sources
# diffusion constants: David R. Lide, ed., CRC Handbook of Chemistry and Physics, Internet Version 2005, <http://www.hbcpnetbase.com>, C
# nitrate: initial concentration according to TERENO data of april 2015 in Selhausen 
Ds_list = [ 1.902e-5 * (24*3600), 0.6e-5 * (24*3600)]  # diffusion coefficient [cm2/d]
bufferp_list = [0, 0.16]# buffer power []
    #ads = 0.05 L/(g,hr), kdes = 0.05 1/hr
    #b = rho_ Kd according to richards1p2cproblem.hh, but Kd = kdes/kads that does not make sense: increase in kdes should lower the amount of adsorption
    #try b = rho_b k_ads/k_des with a molar mass of 100g/mol, or density 1000g/L of water? probably the water
    #take rho_b = 1.5
V_max_list = [4.0e-11 * (24*3600), ] #Michaelis Menten kinetic parameter, [mol/(cm2d)]
K_m_list = [3*1.5e-7, ] #Michaelis Menten kinetic parameter, [mol/(cm3)]

# vg parameterisations soil
sandy_vg = [0.045, 0.43, 0.15, 2, 1000]  # sand soil , TODO: I changed n from 3 to 2, else there where numerical problems
hydrusloam_vg = [0.078, 0.43, 0.036, 1.56, 24.96]  # hydrus loam soil 


# path for the lookup tables
path = "processing/"
lookup_water_simp = path + "lookup_water_simplified"
lookup_water_general = path + "lookup_water_general"
lookup_sr_simp = path + "lookup_solutessr_simplified"
lookup_sr_general = path + "lookup_solutessr_general"
lookup_solutes_general = path + "lookup_solutes_general"





#what lookup tables should be tested?
# water lookup table:
# 2 lookup tables, one for a single parameterset and another global one

# solute lookup tables:
# 2 lookup tables for simplified steady rate, 1 for general steady rate


# what scenarios can be simulated?

# what global variables should there be?
# soil vg parameters and diffusion coefficients ( plus adsorption), loam + nitrate is default and the only one used for the big lookup table
# root uptake parameters ( both water and different solutes)

#what functions should be implemented?
# a function which simulates the numerical dumux approximation of water and one or more solutes
def axialsymmetrical_simulation_dumux(init_h: float, init_c: float, vg_params: list, r_root: float, r_prhiz: float, kr: np.array, xylempot: np.array,
                                      Ds: float, bufferp: float, Vmax: float, K_m: float, timeseries: np.array, points: np.array, length = 1.):
    global molarMassWater, molarMassSolute
    # inputs: scenario description
    
    # output: n_times * NC np.arrays of waterpotential, watercontent and solute concentration
    # n_times np.arrays of radial water uptake and solute uptake
    
    sp = vg.Parameters(vg_params)
    init_wc = vg.water_content(init_h, sp)
    
    #initilize the space for results
    n_times = len(timeseries)
    n_disc = len(points)
    waterpotentials = np.zeros((n_times, n_disc))
    watercontents = np.zeros((n_times, n_disc))
    concentrations = np.zeros((n_times, n_disc)) 
    wateruptake = np.zeros(n_times)
    soluteuptake = np.zeros(n_times)
    waterpotentials[0,:] = init_h
    watercontents[0,:] = init_wc
    concentrations[0,:] = init_c
    
    print("lengths",len(timeseries), len(xylempot), len(kr))
    print("inith",init_h, init_wc)
    
    s = RichardsWrapper(RichardsNCCylFoam())    
    s.initialize()
    s.createGrid1d(points, length = length/100)  # [m] -> [cm]
    s.setVGParameters([vg_params])
    s.setHomogeneousIC(init_h)  # cm pressure head
    
    time_list = s.dumux_str(list(timeseries))
    time_xylempotential = s.dumux_str(list(xylempot))
    time_conductivity = s.dumux_str(list(kr))
    s.setBotBC("xylempotential",0.5,[timeseries, xylempot, kr])
    s.setTopBC("constantFluxCyl",0.0)  #  [cm/day] "noFlux"
    s.setParameter("Soil.BC.Top.SType", "3")  # [mol/(cm2d)] "noFlux"
    s.setParameter("Soil.BC.Top.CValue", "0.0") 
    s.setParameter("Soil.BC.Bot.SType", "8")  # michaelisMenten=8 (SType = Solute Type)
    s.setParameter("Soil.BC.Bot.CValue", "0.0") #should not matter
    s.setParameter("RootSystem.Uptake.Vmax", s.dumux_str(Vmax*molarMassSolute)) #mol/(cm2d) -> g/(cm2 d) 
    s.setParameter("RootSystem.Uptake.Km", s.dumux_str(K_m*molarMassSolute)) # mol/cm3 -> g/cm3
    s.setParameter("Soil.IC.C", s.dumux_str(init_c*molarMassSolute*init_wc/(init_wc+bufferp)))  # g / L
    s.setParameter("Component.MolarMass", s.dumux_str(molarMassWater/1000)) #g/mol -> kg/mol water
    s.setParameter("1.Component.MolarMass", s.dumux_str(molarMassSolute/1000)) #g/mol -> kg/mol nitrate
    s.setParameter("1.Component.LiquidDiffusionCoefficient", str(Ds *(24*3600)/ 1.e4 )) #cm^2/d -> m^2/s
    s.setParameter("Component.BufferPower", s.dumux_str(bufferp))
    s.initializeProblem(maxDt = 0.01)
    s.ddt = 1.e-4  # days
    
    for i in range(1,n_times):
        curr_time = timeseries[i]
        prev_time = timeseries[i-1]
        
        dt = curr_time - prev_time
        
        print("*****", "#", i, "external time step", dt, " d, simulation time", s.simTime, "d, internal time step", s.ddt, "d")
        s.solve(dt, saveInnerFluxes_ = True)
        
        watercontents[i,:-1] = s.getWaterContent() # cm3
        watercontents[i,-1] = watercontents[i,-2]
        if not (watercontents[i,:]>sp.theta_R).all():
            print("high water", watercontents[i,:], sp.theta_S)
        waterpotentials[i,:] = vg.pressure_head(watercontents[i,:],sp) # cm
        concentrations[i,:-1] = s.getConcentration(1) # mol/cm3
        concentrations[i,-2] = concentrations[i,-1]
        
        wateruptake[i] = s.getInnerFlow(0, length)[0] /(length) # cm2 /d
        soluteuptake[i] = s.getInnerFlow(1, length)[0] /(length) # mol /(cm d)
        
    return waterpotentials, watercontents, concentrations, wateruptake, soluteuptake

def water2mfpfunc(r_root: float, r_prhiz: float, mean_watercontent: float, rootuptake: float, inflow=0., vg_Parameters=hydrusloam_vg):
    global Peri
    rho = r_prhiz/r_root
    #equation [4] in Schroeder2008 doi:10.2136/vzj2007.0114
    #Phi(r)=Phi_outer + (q_root*r_root-q_out*r_prhiz)*(rho**2)/(1-rho**2)*(((r/r_prhiz)**2-1)/2-ln(r/r_prhiz))+q_out*r_prhiz*ln(r/r_prhiz)
    #Assume Phi(0.53r)=Phi(mean water potential)
    #both q_root and q_out are assumed to have positive signs if the water flows to the root
    Phi_soil = vg.mfp([mean_watercontent],[vg_params]) #mfp of the mean soil
    Phi_outer = Phi_soil_nf - (rootuptake*r_root-inflow*r_prhiz)*(rho**2)/(1-rho**2)*(((0.53)**2-1)/2-np.log(0.53))-(inflow*r_prhiz)*r_prhiz*np.log(0.53) #mfp at the outer perirhizal radius
    Phi_func = lambda r: Phi_outer + (rootuptake*r_root-inflow*r_prhiz)*(rho**2)/(1-rho**2)*(((r/r_prhiz)**2-1)/2-np.log(r/r_prhiz))+(inflow*r_prhiz)*r_prhiz*np.log(r/r_prhiz)#mfp function depending on radius
    Phi_root = Phi_func(r_root)#mfp next to the root 
    
    return Phi_soil, Phi_root, Phi_outer, Phi_func

# a function which simulates the analytical approximation of water and one solute
def axialsymmetrical_simulation_sr_simp(init_h: float, init_c: float, vg_params: list, r_root: float, r_prhiz: float, kr: np.array, xylempot: np.array, 
                                      Ds: float, bufferp: float, V_max: float, K_m: float, timeseries: np.array, sr_kind="sr", length = 1.):
    global Peri
    # inputs: scenario description
    
    # output: n_times * NC np.arrays of waterpotential, watercontent and solute concentration
    # n_times np.arrays of radial water uptake and solute uptake
    
    sp_params = vg.Parameters(vg_params)
    
    init_wc = vg.water_content(init_h, sp_params)
    print("input problem", init_h, init_wc, sp_params, vg_params)
    rho = r_prhiz/r_root
    volume = np.pi*(r_prhiz**2-r_root**2)/length
    
    n_times = len(timeseries)
    waterpotentials = np.zeros(n_times)
    watercontents = np.zeros(n_times)
    wateruptake = np.zeros(n_times)
    concentrations = np.zeros(n_times)
    soluteuptake = np.zeros(n_times)
    waterpotentials[0] = init_h
    watercontents[0] = init_wc
    concentrations[0] = init_c
    DS_TR = Ds * pow(watercontents,10/3)/(vg_params[1]**2)
    #mean_wateruptake = np.average(wateruptake)
    E = 0 #minimal solute uptake Tiina Roose #TODO: add citation
    
    for i in range(1,n_times):
        dt = timeseries[i]-timeseries[i-1]
        
        # analytical approximation for the water uptake
        if sr_kind=="uniform":
            h_sr = waterpotentials[i-1]
        else:
            h_sr = Peri.soil_root_interface_potentials(xylempot[i-1], waterpotentials[i-1], 2*np.pi*r_root*kr[i-1], rho, vg_params = np.array([vg_params]))[0]
        wateruptake[i-1] = (h_sr-xylempot[i-1])*(2*np.pi*r_root*kr[i-1])*dt
        watercontents[i] = watercontents[i-1]-wateruptake[i-1]*length/volume
        if watercontents[i]<sp_params.theta_R:
            watercontents[i] = (sp_params.theta_R+watercontents[i-1])/2
            wateruptake[i-1] = (watercontents[i]-watercontents[i-1])*volume/length
            h_sr = -15000 #TODO: do something about this as it may not be accurate
        print("index, watercontent simp simu", i, watercontents[i])
        waterpotentials[i] = vg.pressure_head(watercontents[i], sp_params)
        
        Phi_soil = vg.matric_flux_potential(waterpotentials[i-1], sp_params)
        Phi_root = vg.matric_flux_potential(h_sr, sp_params)
        _, _, Phi = Peri.determine_mfp_function(Phi_root, Phi_soil, rho)
        Phi_outer = Phi(1)
        
        c_root = 0 #where the concentration next to the root is saved to
        
        # analytical approximations for the solute uptake
        match sr_kind:
            case "sr":
                c_root = Peri.soil_root_solutes_steadyrate_simplified_([Phi_root], [Phi_soil], [r_root], [r_prhiz], [concentrations[i-1]*watercontents[i-1]/(watercontents[i-1]+bufferp)], [V_max], [K_m], Ds, [wateruptake[i-1]], Peri.sp, n_approx = 5)
            case "ss":
                vg_params_mod = vg_params.copy()
                scaling = Ds / Peri.Ds0_ref # Ds_i > Ds0 means scaling >1, the region is modeled to be smaller than it actually is
                scalingf = pow(scaling,-10/3)
                vg_params_mod[0] = vg_params_mod[0]*scalingf
                vg_params_mod[1] = vg_params_mod[1]*scalingf
                sp_mod = vg.Parameters(vg_params_mod)
                c_root = Peri.soil_root_solutes_sr([Phi_outer], [wateruptake[i-1]], [0.], [r_root], [r_prhiz], [concentrations[i-1]*watercontents[i-1]/(watercontents[i-1]+bufferp)], [0.], [V_max], [K_m], [Ds], Peri.sp, mode = "ss")[0]
            case "Tiina":
                c_root = Peri.solutesuptake_convdiff_([watercontents[0]], [c0], [V_max], [K_m], DS_TR, [mean(wateruptake[:(i-1)])], [r_root], [E], [timeseries[i]], Peri.sp)
            case "uniform":
                c_root = [concentrations[i-1]]
        c_uptake = V_max * c_root[0]/(K_m+c_root[0])
        soluteuptake[i-1] = c_uptake
        concentrations[i] = (concentrations[i-1]*(watercontents[i-1]+bufferp)-c_uptake*surface2volume*length*dt)/(watercontents[i]+bufferp)
    
    
    return waterpotentials, watercontents, wateruptake, concentrations, soluteuptake

# a function which tests the lookup tables for correctness (input soil vg set and number of trials, maybe scenario)
# or better take multiple functions?
def test_perirhizal_lookups(vg_params = [0.078, 0.43, 0.036, 1.56, 24.96], n_tests=100): #loam test
    
    Peri_temp = PerirhizalPython()
    if not Path(lookup_water_general+"_vg.npz").is_file(): 
        Peri_temp.vg_lookup.open_mfp_global_lookup(lookup_water_general+"_vg")
    else:
        Peri_temp.vg_lookup.create_mfp_global_lookup(lookup_water_general+"_vg")
    Peri_temp2 = PerirhizalPython()
    sp_temp = vg.Parameters(vg_params)
    Peri_temp.set_soil(sp_temp)
    Peri_temp2.set_soil(sp_temp)
    # Peri_temp.create_lookup(path+"temp_lookup_water", sp_temp)
    # Peri_temp.create_integralAdvectionDiffusion_lookup(path+"temp_lookup_solutes", sp_temp)
    
    Peri_temp.open_lookup(path+"temp_lookup_water")
    Peri_temp.open_lookup_solutes_simp(path+"temp_lookup_solutes")
    
    r_root = 0.03 # cm
    
    rng = np.random.default_rng(42)
    
    inner_kr = 10 ** rng.uniform(np.log10(1e-7), np.log10(1e-4), n_tests) # [cm/d]
    rx = -rng.uniform(1.0, 15000.0, n_tests) # [cm]
    sx = -rng.uniform(1.0, 15000.0, n_tests) # [cm]
    mask = rx>sx
    temp = rx[mask]
    rx[mask] = sx[mask]
    sx[mask] = temp
    rho = rng.uniform(20.0, 199.0, n_tests) # [cm/cm]
    
    waterflow = np.zeros(n_tests)
    Phi_soil = np.zeros(n_tests)
    Phi_root = np.zeros(n_tests)
    c_bulk = 10 ** rng.uniform(np.log10(1e-7), np.log10(1e-5), n_tests) # [mol/cm3]
    V_max = 10 ** rng.uniform(np.log10(1e-6), np.log10(1e-3), n_tests) # [mol/(cm2d)]
    K_m = 10 ** rng.uniform(np.log10(1e-7), np.log10(1e-5), n_tests) # [mol/cm3]
    
    Ds = 1. #[cm2/d]
    
    h_sr = np.zeros(n_tests)
    h_sr_lookup = np.zeros(n_tests)
    h_sr_lookup_global = np.zeros(n_tests)
    
    rsc = np.zeros(n_tests)
    rsc_lookup = np.zeros(n_tests)
    rsc_lookup_global = np.zeros(n_tests)
    vg_array = np.array([vg_params])
    
    # default function automatically uses lookup table
    # h_sr = Peri.soil_root_interface_potentials(rx, sx, inner_kr, rho)
    
    for i in range(n_tests):
        
        h_sr[i] = Peri_temp2.soil_root_interface_(rx[i], sx[i], inner_kr[i], rho[i], sp_temp)
        waterflow[i] = (h_sr[i]-rx[i])*2*np.pi*inner_kr[i]
        Phi_soil[i] = Peri_temp.vg_lookup.global_mfp(sx[i],vg_array)
        Phi_root[i] = Peri_temp.vg_lookup.global_mfp(rx[i],vg_array)
        # Peri_temp only has the lookup table for one van Genuchten parameter set
        
        # Peri has the global lookup table, but not the normal lookup table
        #h_sr_lookup_global[i] = Peri.soil_root_interface_potentials(rx[i], sx[i], inner_kr[i], rho[i])[0]#, alt_vg = vg_params)
        
        # default function without lookup table
        #print("normal rsc")
        rsc[i] = Peri_temp2.soil_root_solutes_steadyrate_simplified_(Phi_root[i], Phi_soil[i], r_root, r_prhiz*rho[i], c_bulk[i], V_max[i], K_m[i], Ds, waterflow[i], sp_temp, n_approx = 1)[0]
        #print("lookup  rsc")
        # Peri_temp only has the lookup table for one van Genuchten parameter set
        rsc_lookup[i] = Peri_temp.soil_root_solutes_steadyrate_simplified_(Phi_root[i], Phi_soil[i], r_root, r_prhiz*rho[i], c_bulk[i], V_max[i], K_m[i], Ds, waterflow[i], Peri.sp, n_approx = 1, vg_params = vg_array)[0]
    # Peri has all the lookup tables, explicitly call the function
    h_sr_lookup = Peri_temp.soil_root_interface_potentials_table(rx, sx, inner_kr, rho)
    h_sr_lookup_global = Peri.soil_root_interface_potentials_table_global(rx, sx, inner_kr, rho, np.array([vg_params]))
    rsc_lookup_global = Peri.soil_root_solutes_steadyrate_simplified_(Phi_root, Phi_soil, np.full(n_tests,r_root), r_prhiz*rho, c_bulk, V_max, K_m, Ds, waterflow, Peri.sp, n_approx = 1, vg_params = vg_array)
        
    Phi_soil[0] = -100    
    res1 = (Peri.integral_AdvectionDiffusion_(Phi_soil[0],Peri.sp)-Peri.integral_AdvectionDiffusion_(Phi_soil[1],Peri.sp))     
    res1 = vg.fast_imfp[sp]((Phi_soil[0])*(0.3*sp.Ksat/sp.alpha))    
    res10 = vg.fast_mfp[sp](sx[0])    
    res11 = vg.fast_imfp[sp](res10)    
    #1/(0.3*Peri.sp.Ksat/Peri.sp.alpha)
    #res2 = Peri.integral_AdvectionDiffusion_global(Phi_soil[0], Peri.sp.m, Peri.sp.theta_R/(Peri.sp.theta_S-Peri.sp.theta_R))
    res2 = (Peri.integral_AdvectionDiffusion_global(Phi_soil[0], 1-1/1.56, 0.078/(0.43-0.078))-Peri.integral_AdvectionDiffusion_global(Phi_soil[1], 1-1/1.56, 0.078/(0.43-0.078)))
    theta_rel = 0.078/(0.43-0.078)
    vg_dummy = np.array([[0.4*theta_rel, 0.4+0.4*theta_rel, 0.3, 1.56,1]]) 
    res20 = Peri.vg_lookup.global_mfp(np.array([sx[0]]),vg_dummy)
    Peri.vg_lookup.create_mfp_global_lookup("temp")
    res21 = Peri.vg_lookup.global_imfp_(res20,vg_dummy)
    #(0.3*Peri.sp.Ksat/Peri.sp.alpha)*
    print("test something", Phi_soil[0], sx[0], res1, res2)#1/(0.3*Peri.sp.Ksat/Peri.sp.alpha)*
    
    abs_err_water_lookup = np.abs(h_sr - h_sr_lookup)
    # use |direct| + 1 in the denominator to avoid division by near-zero values
    rel_err_water_lookup = abs_err_water_lookup / (np.abs(h_sr) + 1.0)
    abs_err_water_lookup_global = np.abs(h_sr - h_sr_lookup_global)
    rel_err_water_lookup_global = abs_err_water_lookup_global / (np.abs(h_sr) + 1.0)
    
    abs_err_solute_lookup = np.abs(rsc - rsc_lookup)
    rel_err_solute_lookup = abs_err_water_lookup_global / (np.abs(rsc) + 1.e-6)
    abs_err_solute_lookup_global = np.abs(rsc - rsc_lookup_global)
    rel_err_solute_lookup_global = abs_err_water_lookup_global / (np.abs(rsc) + 1.e-6)
    
    print("-" * 130)
    print(f"{'Sample':>8}  {'rx [cm]':>12}  {'sx [cm]':>12}  {'inner_kr':>12}  {'rho':>6}  {'direct [cm]':>12}  {'table [cm]':>12} {'global table [cm]':>12}  {'|err_lookup| [cm]':>12}")
    print("-" * 130)
    # print the 10 worst cases
    worst = np.argsort(abs_err_water_lookup+abs_err_water_lookup_global)[-10:][::-1]
    for i in worst:
        print(f"{i:>8}  {rx[i]:>12.2f}  {sx[i]:>12.2f}  {inner_kr[i]:>12.2e}  {rho[i]:>6.1f}  {h_sr[i]:>12.4f}  {h_sr_lookup[i]:>12.4f}  {h_sr_lookup_global[i]:>12.4f}  {abs_err_water_lookup[i]:>12.4f}  {abs_err_water_lookup_global[i]:>12.4f}")

    print()
    print("For the water lookup table:")
    print(f"max absolute error : {np.max(abs_err_water_lookup):.4f} cm")
    print(f"mean absolute error: {np.mean(abs_err_water_lookup):.4f} cm")
    print(f"max relative error : {np.max(rel_err_water_lookup):.4e}  (relative to |h_sr| + 1 cm)")
    print(f"mean relative error: {np.mean(rel_err_water_lookup):.4e}")
    print("For the global water lookup table:")
    print(f"max absolute error : {np.max(abs_err_water_lookup_global):.4f} cm")
    print(f"mean absolute error: {np.mean(abs_err_water_lookup_global):.4f} cm")
    print(f"max relative error : {np.max(rel_err_water_lookup_global):.4e}  (relative to |h_sr| + 1 cm)")
    print(f"mean relative error: {np.mean(rel_err_water_lookup_global):.4e}")
    
    print("-" * 170)
    print(f"{'Sample':>8}  {'rx [cm]':>12}  {'sx [cm]':>12}  {'waterflow ':>12}  {'rho':>6}  {'c_bulk ':>12}  {'V_max':>8}  {'K_m ':>8}  {'direct [cm]':>12}  {'table [cm]':>12} {'global table [cm]':>12}  {'|err_lookup| [cm]':>12}")
    print("-" * 170)
    worst = np.argsort(abs_err_solute_lookup+abs_err_solute_lookup_global)[-10:][::-1]
    for i in worst:
        print(f"{i:>8}  {rx[i]:>12.2f}  {sx[i]:>12.2f}  {waterflow[i]:>12.2e}  {rho[i]:>6.1f}  {c_bulk[i]:>12.2e}  {V_max[i]:>6.2e}  {K_m[i]:>6.2e}  {rsc[i]:>12.2e}  {rsc_lookup[i]:>12.2e}  {rsc_lookup_global[i]:>12.2e}  {abs_err_solute_lookup[i]:>12.2e}  {abs_err_solute_lookup_global[i]:>12.2e}")
    
    print()
    print("For the solute lookup table:")
    print(f"max absolute error : {np.max(abs_err_solute_lookup):.4e} mol/cm3")
    print(f"mean absolute error: {np.mean(abs_err_solute_lookup):.4e} mol/cm3")
    print(f"max relative error : {np.max(rel_err_solute_lookup):.4e}  (relative to |rsc| + 1.e-6 mol/cm3)")
    print(f"mean relative error: {np.mean(rel_err_solute_lookup):.4e}")
    print("For the global solute lookup table:")
    print(f"max absolute error : {np.max(abs_err_solute_lookup_global):.4e} mol/cm3")
    print(f"mean absolute error: {np.mean(abs_err_solute_lookup_global):.4e} mol/cm3")
    print(f"max relative error : {np.max(rel_err_solute_lookup_global):.4e}  (relative to |rsc| + 1.e-6 mol/cm3)")
    print(f"mean relative error: {np.mean(rel_err_solute_lookup_global):.4e}")

    return 0


    
# run the dumux implementation of root water and nitrate uptake, later compare it to the analytical approximation


# describe scenarios #TODO: maybe do this below so I can have it after the function definitions when the actual function calls happen

max_time = 1.0 # d
n_times = 100 # number of time discretizations
NC = 10 # number of discretisaitons of the axialsymmetric numerical model. More is a problem for dumux.

molarMassWater = 18 #g/mol 
molarMassSolute = 62 #g/mol, NO3 
rho_b = 1.5 #bulk soil density #TODO: check if this is ever used

dt = max_time / n_times
simtimes = np.linspace(0., max_time, n_times+1)


r_root = r_root_list[0]
r_prhiz = r_prhiz_list[0]
rho = r_prhiz / r_root
surface2volume = (2*np.pi*r_root)/(np.pi*(r_prhiz**2-r_root**2))

#discretisation
lb = 0.5
points = np.logspace(np.log(r_root) / np.log(lb), np.log(r_prhiz) / np.log(lb), NC+1, base = lb) 
CC = np.array([(points[i] + points[i+1])/2 for i in range(NC)])
volumes = np.array([(points[i+1]**2 - points[i]**2)*3.14 for i in range(NC)])
total_volume = np.pi*(r_prhiz**2-r_root**2)*length  





#run dumux

# run analytical approximations (sr and or ss, Tiina should be mentioned but is not really used currently)


# initializations (loam as a default)
soilVG = hydrusloam_vg
vg_params = soilVG.copy()

sp = vg.Parameters(soilVG) #TODO: set soilVG
Peri = PerirhizalPython()
Peri.set_soil(sp)


# create the lookup tables if they do not exist
print("Creating lookup tables for water and solutes. This may take a while if they were not created before.")



# always recreate the simplified lookup tables as those do not take much time #TODO: activate the small lookup tables again, or should I?
# start = time.time()
# Peri.create_lookup(lookup_water_simp, sp)
# end = time.time()
# print("Creating the simplified lookup table for perirhizal water uptake took ", end-start ," seconds.")
# start = time.time()
# Peri.create_integralAdvectionDiffusion_lookup(lookup_sr_simp, sp)
# end = time.time()
# print("Creating the simplified lookup table for perirhizal solute uptake took ", end-start ," seconds.")

if not Path(lookup_water_general+".npz").is_file():
    start = time.time()
    Peri.create_lookup_global(lookup_water_general)
    end = time.time()
    print("Creating the general lookup table for perirhizal water uptake took ", end-start ," seconds.")
    print("Read the general lookup table for perirhizal water uptake from memory.")
else:
    Peri.open_lookup_global(lookup_water_general)
if not Path(lookup_sr_general+".npz").is_file():
    start = time.time()
    Peri.create_integralAdvectionDiffusion_lookup_global(lookup_sr_general)
    end = time.time()
    print("Creating the general lookup table for perirhizal solute uptake took ", end-start ," seconds.")
else:
    Peri.open_lookup_sr_solutes_simp_global(lookup_sr_general)
    print("Read the general lookup table for perirhizal solute uptake from memory.")
# if not Path(lookup_solutes_general).is_file(): #TODO: insert this, or maybe delete it? This is not really testing the lookup and I do not think anyone will use this lookup table, so...
#     start = time.time()
#     Peri.create_solute_sr_lookup(lookup_solutes_general, Peri.sp)
#     end = time.time()
#     print("Creating the lookup table for general steady rate perirhizal solute uptake took ", end-start ," seconds.")
# else:
#     Peri.open_lookup_sr_solutes(lookup_solutes_general)
#     print("Read the lookup table for general steady rate perirhizal solute uptake from memory.")

# test and compare all the lookup tables
# test_perirhizal_lookups() # TODO: insert this again



# run the simulations

# simulate nitrate uptake for 3 different scenarios:
# loam "normal", start at field capacity of 250cm, also include "ss"
# sand with the same waterpotential and similar uptake (or half of that before)
# loam with lowwatr start at 1000cm
# loam with diurnal cycle #TODO: I also need a diurnal cycle for the water simulation
# loam "normal" with Phosphor

#plots:
# 1. comparise water diurnal with a daily approximation, 2 graphics of numerical, analytical hourly and analytically daily for gradient and cumulative uptake
#numerical simulation for 
# 2. compare solute uptake under "normal" conditions numerical, analytical (both sr and ss), analytical hourly, uniform 3 images: gradient, cumulative uptake, ratio to uniform uptkae



Ds = Ds_list[0] #nitrate
bufferp = 0 # no adsorption
V_max = V_max_list[0]
K_m = K_m_list[0]

kr = np.full(n_times+1,1e-3) #[1/d]
xylempot_const = np.array([-14900*(0.5*math.sin(2*np.pi*simtime)+0.5)-100 for simtime in simtimes])
xylempot_var = np.full(n_times+1,-7.5e3)

init_h = initial_waterpotential_list[0]
init_wc = vg.water_content(init_h,vg.Parameters(soilVG))
init_c = initial_soluteconcentration_list[0]
init_m = initial_soluteconcentration_list[0]*molarMassSolute

def mean2disc(wc_mean, c_mean, root_wateruptake, root_soluteuptake, r_root, r_prhiz, r_eval, Ds, sp, vg_params = None):
    global Peri
    n = len(wc_mean)
    m = len(r_eval)
    waterpotentials = np.zeros((n,m))
    watercontents = np.zeros((n,m))
    concentrations = np.zeros((n,m))
    
    # if vg_params:
    #     sp_temp = vg.Parameters(vg_params)
    # else:
    #     sp_temp = sp.copy()
    
    for i in range(n):
        print("index,, watercontent", i, wc_mean[i])
        watercontent, waterpotential, soluteconcentration, soluteconcentration_mean \
        = Peri.watersolutes_disc(wc_mean[i], root_wateruptake[i], 0., r_root, r_prhiz, r_eval, Ds, c_mean[i], root_soluteuptake[i], 0., sp, vg_params = vg_params)
        waterpotentials[i,:] = waterpotential
        watercontents[i,:] = watercontent
        concentrations[i,:] = soluteconcentration
    
    return waterpotentials, watercontents, concentrations

r_eval = points.copy()

waterpotentials_constrate, watercontents_constrate, concentrations_constrate, wateruptake_constrate, soluteuptake_constrate \
 = axialsymmetrical_simulation_dumux(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, points)
    
waterpotentials_diurnal, watercontents_diurnal, concentrations_diurnal, wateruptake_diurnal, soluteuptake_diurnal \
= axialsymmetrical_simulation_dumux(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_var, Ds, bufferp, V_max, K_m, simtimes, points)
      
ana_waterpotentials_constrate, ana_watercontents_constrate, ana_wateruptake_constrate, ana_concentrations_constrate, ana_soluteuptake_constrate \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes)
temp = ana_watercontents_constrate.copy() #save for the steady state
ana_waterpotentials_constrate, ana_watercontents_constrate, ana_concentrations_constrate = mean2disc(ana_watercontents_constrate, ana_concentrations_constrate, ana_wateruptake_constrate, ana_soluteuptake_constrate, r_root, r_prhiz, r_eval, Ds, sp)

_, _, _, ana_concentrations_constrate_ss, ana_soluteuptake_constrate_ss  \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, sr_kind = "ss")
_, _, ana_concentrations_constrate_ss = mean2disc(temp, ana_concentrations_constrate_ss, ana_wateruptake_constrate, ana_soluteuptake_constrate_ss, r_root, r_prhiz, r_eval, Ds, sp)

ana_waterpotentials_constrate_uniform, ana_watercontents_constrate_uniform, ana_wateruptake_constrate_uniform, ana_concentrations_constrate_uniform, ana_soluteuptake_constrate_uniform \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, sr_kind = "uniform")
ana_waterpotentials_constrate_uniform, ana_watercontents_constrate_uniform, ana_concentrations_constrate_uniform = mean2disc(ana_watercontents_constrate_uniform, ana_concentrations_constrate_uniform, ana_wateruptake_constrate_uniform, ana_soluteuptake_constrate_uniform, r_root, r_prhiz, r_eval, Ds, sp)

ana_waterpotentials_diurnal, ana_watercontents_diurnal, ana_wateruptake_diurnal, ana_concentrations_diurnal, ana_soluteuptake_diurnal \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_var, Ds, bufferp, V_max, K_m, simtimes)
ana_waterpotentials_diurnal, ana_watercontents_diurnal, ana_concentrations_diurnal = mean2disc(ana_watercontents_diurnal, ana_concentrations_diurnal, ana_wateruptake_diurnal, ana_soluteuptake_diurnal, r_root, r_prhiz, r_eval, Ds, sp)


#read out the simulations and compute the cumulative uptakes
final_num_watergradient_constrate = waterpotentials_constrate[-1,:]
final_num_watergradient_diurnal = waterpotentials_diurnal[-1,:]
final_num_solutegradient_constrate = concentrations_constrate[-1,:]
final_num_solutegradient_diurnal = concentrations_diurnal[-1,:] 

mean_concentrations_constrate = np.average(concentrations_constrate[:,:], axis = 1, weights = points)
mean_concentrations_diurnal = np.average(concentrations_diurnal[:,:], axis = 1, weights = points)

final_ana_watergradient_constrate = ana_waterpotentials_constrate[-1,:]
final_ana_watergradient_diurnal = ana_waterpotentials_diurnal[-1,:]
final_ana_solutegradient_constrate = ana_concentrations_constrate[-1,:]
final_ana_solutegradient_diurnal = ana_concentrations_diurnal[-1,:]

cumulative_num_wateruptake_constrate = np.array([np.sum(wateruptake_constrate[:i]) for i in range(len(simtimes))])
cumulative_num_wateruptake_diurnal = np.array([np.sum(wateruptake_diurnal[:i]) for i in range(len(simtimes))])
cumulative_ana_wateruptake_constrate = np.array([np.sum(ana_wateruptake_constrate[:i]) for i in range(len(simtimes))])
cumulative_ana_wateruptake_diurnal = np.array([np.sum(ana_wateruptake_diurnal[:i]) for i in range(len(simtimes))])

cumulative_num_soluteuptake_constrate = np.array([np.sum(soluteuptake_constrate[:i]) for i in range(len(simtimes))])
cumulative_num_soluteuptake_diurnal = np.array([np.sum(soluteuptake_diurnal[:i]) for i in range(len(simtimes))])
cumulative_ana_soluteuptake_constrate = np.array([np.sum(ana_soluteuptake_constrate[:i]) for i in range(len(simtimes))])
cumulative_ana_soluteuptake_diurnal = np.array([np.sum(ana_soluteuptake_diurnal[:i]) for i in range(len(simtimes))])

#ratio of wateruptake to how big the wateruptake would be for a constant water potential
ratio_num_wateruptake_constrate = np.array([safedivision(wateruptake_constrate[i],(waterpotentials_constrate[i]-xylempot_const[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_ana_wateruptake_constrate = np.array([safedivision(ana_wateruptake_constrate[i],(ana_waterpotentials_constrate[i]-xylempot_const[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_num_wateruptake_diurnal = np.array([safedivision(wateruptake_diurnal[i],(waterpotentials_diurnal[i]-xylempot_var[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_ana_wateruptake_diurnal = np.array([safedivision(ana_wateruptake_diurnal[i],(ana_waterpotentials_diurnal[i]-xylempot_var[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_num_soluteuptake_constrate = np.array([safedivision(soluteuptake_constrate[i],V_max/(K_m/mean_concentrations_constrate[i]+1)) for i in range(n_times+1)])
ratio_ana_soluteuptake_constrate = np.array([safedivision(ana_soluteuptake_constrate[i],V_max/(K_m/ana_concentrations_constrate[i]+1)) for i in range(n_times+1)])
ratio_num_soluteuptake_diurnal = np.array([safedivision(soluteuptake_diurnal[i],V_max/(K_m/mean_concentrations_diurnal[i]+1)) for i in range(n_times+1)])
ratio_ana_soluteuptake_diurnal = np.array([safedivision(ana_soluteuptake_diurnal[i],V_max/(K_m/ana_concentrations_diurnal[i]+1)) for i in range(n_times+1)])


fig, ax1 = plt.subplots(nrows=2, ncols=3) 

ax1[0,0].plot(points, final_num_watergradient_constrate, "b", linestyle = "-", label = "constrate_num")
ax1[0,0].plot(points, final_ana_watergradient_constrate, "b", linestyle = "--", label = "constrate_ana")
ax1[0,0].plot(points, final_num_watergradient_diurnal, "c", linestyle = "-", label = "diurnal_num")
ax1[0,0].plot(points, final_ana_watergradient_diurnal, "c", linestyle = "--", label = "diurnal_ana")

ax1[0,0].set_xlabel("distance to root [cm]")
ax1[0,0].set_ylabel("waterpotential [cm]")

ax1[0,1].plot(simtimes, cumulative_num_wateruptake_constrate, "b", linestyle = "-", label = "constrate_num")
ax1[0,1].plot(simtimes, cumulative_ana_wateruptake_constrate, "b", linestyle = "--", label = "constrate_ana")
ax1[0,1].plot(simtimes, cumulative_num_wateruptake_diurnal, "c", linestyle = "-", label = "diurnal_num")
ax1[0,1].plot(simtimes, cumulative_ana_wateruptake_diurnal, "c", linestyle = "--", label = "diurnal_ana")

ax1[0,1].set_xlabel("time [d]")
ax1[0,1].set_ylabel("cumulative water uptake [cm3/cm]")

ax1[0,2].plot(simtimes, ratio_num_wateruptake_constrate, "b", linestyle = "-", label = "constrate_num")
ax1[0,2].plot(simtimes, ratio_ana_wateruptake_constrate, "b", linestyle = "--", label = "constrate_ana")
ax1[0,2].plot(simtimes, ratio_num_wateruptake_diurnal, "c", linestyle = "-", label = "diurnal_num")
ax1[0,2].plot(simtimes, ratio_ana_wateruptake_diurnal, "c", linestyle = "--", label = "diurnal_ana")

ax1[0,2].set_xlabel("time [d]")
ax1[0,2].set_ylabel("ratio water uptake to the uniform case [-]")

ax1[1,0].plot(points, final_num_solutegradient_constrate, "m", linestyle = "-", label = "constrate_num")
ax1[1,0].plot(points, final_ana_solutegradient_constrate, "m", linestyle = "--", label = "constrate_ana")
ax1[1,0].plot(points, final_num_solutegradient_diurnal, "o", linestyle = "-", label = "diurnal_num")
ax1[1,0].plot(points, final_ana_solutegradient_diurnal, "o", linestyle = "--", label = "diurnal_ana")

ax1[1,0].set_xlabel("distance to root [cm]")
ax1[1,0].set_ylabel("soluteconcentration [mol/cm3]")

ax1[1,1].plot(simtimes, cumulative_num_soluteuptake_constrate, "m", linestyle = "-", label = "constrate_num")
ax1[1,1].plot(simtimes, cumulative_ana_soluteuptake_constrate, "m", linestyle = "--", label = "constrate_ana")
ax1[1,1].plot(simtimes, cumulative_num_soluteuptake_diurnal, "o", linestyle = "-", label = "diurnal_num")
ax1[1,1].plot(simtimes, cumulative_ana_soluteuptake_diurnal, "o", linestyle = "--", label = "diurnal_ana")

ax1[1,1].set_xlabel("time [d]")
ax1[1,1].set_ylabel("cumulative solute uptake [mol/cm]")

ax1[1,1].plot(simtimes, ratio_num_soluteuptake_constrate, "m", linestyle = "-", label = "constrate_num")
ax1[1,1].plot(simtimes, ratio_ana_soluteuptake_constrate, "m", linestyle = "--", label = "constrate_ana")
ax1[1,1].plot(simtimes, ratio_num_soluteuptake_diurnal, "o", linestyle = "-", label = "diurnal_num")
ax1[1,1].plot(simtimes, ratio_ana_soluteuptake_diurnal, "o", linestyle = "--", label = "diurnal_ana")

ax1[1,1].set_xlabel("time [d]")
ax1[1,1].set_ylabel("ratio of solute uptake to uniform case [-]")

#ax1[0].legend(["solute uptake mol/cm2d"], loc="upper left")
figure = plt.gcf() # get current figure

figure.set_size_inches(8, 6)
strFile = "results/compare_fieldcapacity_loam.png"
if os.path.isfile(strFile):
   os.remove(strFile)
plt.tight_layout()
plt.savefig(strFile, bbox_inches='tight')
#plt.show()




# 3. lowwater in sand, also include the uniform concentration

vg_params = sandy_vg.copy()
sp_sand = vg.Parameters(sandy_vg)

# Ds = Ds_list[0] #nitrate
# bufferp = 0 # no adsorption
# r_root = r_root_list[0]
# r_prhiz = r_prhiz_list[0]
# rho = r_prhiz / r_root
# surface2volume = (2*np.pi*r_root)/(np.pi*(r_prhiz**2-r_root**2))
# V_max = V_max_list[0]
# K_m = K_m_list[0]
# 
# kr = np.full(1e-3,n_times+1) #[1/d]
# xylempot_const = np.array([-14900*sin(2*np.pi*simtime)-100 for simtime in simtimes])
# xylempot_var = np.full(7.5e-3,n_times+1)

init_h = initial_waterpotential_list[0]
init_wc = vg.water_content(init_h, sp_sand)
init_c = initial_soluteconcentration_list[0]
init_m = initial_soluteconcentration_list[0]*molarMassSolute

# run the simulaitons for the sand

waterpotentials_sand, watercontents_sand, concentrations_sand, wateruptake_sand, soluteuptake_sand \
 = axialsymmetrical_simulation_dumux(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, points)
        
ana_waterpotentials_sand, ana_watercontents_sand, ana_wateruptake_sand, ana_concentrations_sand, ana_soluteuptake_sand \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes)
ana_waterpotentials_sand, ana_watercontents_sand, ana_concentrations_sand = mean2disc(ana_watercontents_sand, ana_concentrations_sand, ana_wateruptake_sand, ana_soluteuptake_sand, r_root, r_prhiz, r_eval, Ds, sp, vg_params = vg_params)

ana_waterpotentials_sand_uniform, ana_watercontents_sand_uniform, ana_wateruptake_sand_uniform, ana_concentrations_sand_uniform, ana_soluteuptake_sand_uniform \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, sr_kind = "uniform")
final_uniform_solutegradient_sand = np.full(NC+1,ana_concentrations_sand_uniform[-1])
ana_waterpotentials_sand_uniform, ana_watercontents_sand_uniform, ana_concentrations_sand_uniform = mean2disc(ana_watercontents_sand_uniform, ana_concentrations_sand_uniform, ana_wateruptake_sand_uniform, ana_soluteuptake_sand_uniform, r_root, r_prhiz, r_eval, Ds, sp, vg_params = vg_params)

#read out the simulations and compute the cumulative uptakes
final_num_watergradient_sand = waterpotentials_sand[-1,:]
final_num_solutegradient_sand = concentrations_sand[-1,:]
mean_concentrations_sand = np.average(concentrations_sand[:,:], axis = 1, weights = points)

final_ana_watergradient_sand = ana_waterpotentials_sand[-1,:]
final_ana_solutegradient_sand = ana_concentrations_sand[-1,:]



cumulative_num_wateruptake_sand = np.array([np.sum(wateruptake_sand[:i]) for i in range(len(simtimes))])
cumulative_ana_wateruptake_sand = np.array([np.sum(ana_wateruptake_sand[:i]) for i in range(len(simtimes))])

cumulative_num_soluteuptake_sand = np.array([np.sum(soluteuptake_sand[:i]) for i in range(len(simtimes))])
cumulative_ana_soluteuptake_sand = np.array([np.sum(ana_soluteuptake_sand[:i]) for i in range(len(simtimes))])
cumulative_uniform_soluteuptake_sand = np.array([np.sum(ana_soluteuptake_sand_uniform[:i]) for i in range(len(simtimes))])

#ratio of wateruptake to how big the wateruptake would be for a constant water potential
ratio_num_wateruptake_sand = np.array([safedivision(wateruptake_sand[i],(waterpotentials_sand[i]-xylempot_const[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_ana_wateruptake_sand = np.array([safedivision(ana_wateruptake_sand[i],(ana_waterpotentials_sand[i]-xylempot_const[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_num_soluteuptake_sand = np.array([safedivision(soluteuptake_sand[i],V_max/(K_m/mean_concentrations_sand[i]+1)) for i in range(n_times+1)])
ratio_ana_soluteuptake_sand = np.array([safedivision(ana_soluteuptake_sand[i],V_max/(K_m/ana_concentrations_sand[i]+1)) for i in range(n_times+1)])


fig, ax1 = plt.subplots(nrows=1, ncols=3)

ax1[0].plot(points, final_num_watergradient_sand, "b", linestyle = "-", label = "num")
ax1[0].plot(points, final_ana_watergradient_sand, "b", linestyle = "--", label = "ana")

ax1[0].set_xlabel("distance to root [cm]")
ax1[0].set_ylabel("waterpotential [cm]")

ax1[1].plot(points, final_num_solutegradient_sand, "m", linestyle = "-", label = "num")
ax1[1].plot(points, final_ana_solutegradient_sand, "m", linestyle = "--", label = "ana")
ax1[1].plot(points, final_uniform_solutegradient_sand, "r", linestyle = "--", label = "uniform")

ax1[1].set_xlabel("distance to root [cm]")
ax1[1].set_ylabel("concentration [mol/cm3]")

ax1[2].plot(simtimes, cumulative_num_soluteuptake_sand, "m", linestyle = "-", label = "num")
ax1[2].plot(simtimes, cumulative_ana_soluteuptake_sand, "m", linestyle = "--", label = "ana")
ax1[2].plot(simtimes, cumulative_uniform_soluteuptake_sand, "r", linestyle = "--", label = "uniform")

ax1[2].set_xlabel("time [d]")
ax1[2].set_ylabel("cumulative solute uptake [mol/cm]")


figure = plt.gcf() # get current figure

figure.set_size_inches(8, 6)
strFile = "results/compare_fieldcapacity_sand.png"
if os.path.isfile(strFile):
   os.remove(strFile)
plt.tight_layout()
plt.savefig(strFile, bbox_inches='tight')
#plt.show()

# 4. compare for phosphor in loam

soilVG = hydrusloam_vg
vg_params = soilVG.copy()

Ds = Ds_list[1] #nitrate
bufferp = bufferp_list[1] # no adsorption
# r_root = r_root_list[0]
# r_prhiz = r_prhiz_list[0]
# rho = r_prhiz / r_root
# surface2volume = (2*np.pi*r_root)/(np.pi*(r_prhiz**2-r_root**2))
V_max = V_max_list[0] #TODO: add parameters for phosphate
K_m = K_m_list[0]


# run the simulaitons for the phosphor

waterpotentials_phosphate, watercontents_phosphate, concentrations_phosphate, wateruptake_phosphate, soluteuptake_phosphate \
 = axialsymmetrical_simulation_dumux(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, points)
        
ana_waterpotentials_phosphate, ana_watercontents_phosphate, ana_wateruptake_phosphate, ana_concentrations_phosphate, ana_soluteuptake_phosphate \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes)
ana_waterpotentials_phosphate, ana_watercontents_phosphate, ana_concentrations_phosphate = mean2disc(ana_watercontents_phosphate, ana_concentrations_phosphate, ana_wateruptake_phosphate, ana_soluteuptake_phosphate, r_root, r_prhiz, r_eval, Ds, sp)

ana_waterpotentials_phosphate_uniform, ana_watercontents_phosphate_uniform, ana_wateruptake_phosphate_uniform, ana_concentrations_phosphate_uniform, ana_soluteuptake_phosphate_uniform \
= axialsymmetrical_simulation_sr_simp(init_h, init_c, vg_params, r_root, r_prhiz, kr, xylempot_const, Ds, bufferp, V_max, K_m, simtimes, sr_kind = "uniform")
final_uniform_solutegradient_phosphate = np.full(NC+1,ana_concentrations_phosphate_uniform[-1])
ana_waterpotentials_phosphate_uniform, ana_watercontents_phosphate_uniform, ana_concentrations_phosphate_uniform = mean2disc(ana_watercontents_phosphate_uniform, ana_concentrations_phosphate_uniform, ana_wateruptake_phosphate_uniform, ana_soluteuptake_phosphate_uniform, r_root, r_prhiz, r_eval, Ds, sp)


#read out the simulations and compute the cumulative uptakes
final_num_watergradient_phosphate = waterpotentials_phosphate[-1,:]
final_num_solutegradient_phosphate = concentrations_phosphate[-1,:]
mean_concentrations_phosphate = np.average(concentrations_phosphate[:,:], axis = 1, weights = points)

final_ana_watergradient_phosphate = ana_waterpotentials_phosphate[-1,:]
final_ana_solutegradient_phosphate = ana_concentrations_phosphate[-1,:]

cumulative_num_wateruptake_phosphate = np.array([np.sum(wateruptake_phosphate[:i]) for i in range(len(simtimes))])
cumulative_ana_wateruptake_phosphate = np.array([np.sum(ana_wateruptake_phosphate[:i]) for i in range(len(simtimes))])

cumulative_num_soluteuptake_phosphate = np.array([np.sum(soluteuptake_phosphate[:i]) for i in range(len(simtimes))])
cumulative_ana_soluteuptake_phosphate = np.array([np.sum(ana_soluteuptake_phosphate[:i]) for i in range(len(simtimes))])
cumulative_uniform_soluteuptake_phosphate = np.array([np.sum(ana_soluteuptake_phosphate_uniform[:i]) for i in range(len(simtimes))])

#ratio of wateruptake to how big the wateruptake would be for a constant water potential
ratio_num_wateruptake_phosphate = np.array([safedivision(wateruptake_phosphate[i],(waterpotentials_phosphate[i]-xylempot_const[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_ana_wateruptake_phosphate = np.array([safedivision(ana_wateruptake_phosphate[i],(ana_waterpotentials_phosphate[i]-xylempot_const[i])*(2*np.pi*kr[i])) for i in range(n_times+1)])
ratio_num_soluteuptake_phosphate = np.array([safedivision(soluteuptake_phosphate[i],V_max/(K_m/mean_concentrations_phosphate[i]+1)) for i in range(n_times+1)])
ratio_ana_soluteuptake_phosphate = np.array([safedivision(ana_soluteuptake_phosphate[i],V_max/(K_m/ana_concentrations_phosphate[i]+1)) for i in range(n_times+1)])



fig, ax1 = plt.subplots(nrows=1, ncols=3)

ax1[0].plot(points, final_num_watergradient_phosphate, "b", linestyle = "-", label = "num")
ax1[0].plot(points, final_ana_watergradient_phosphate, "b", linestyle = "--", label = "ana")

ax1[0].set_xlabel("distance to root [cm]")
ax1[0].set_ylabel("waterpotential [cm]")

ax1[1].plot(points, final_num_solutegradient_phosphate, "m", linestyle = "-", label = "num")
ax1[1].plot(points, final_ana_solutegradient_phosphate, "m", linestyle = "--", label = "ana")
ax1[1].plot(points, final_uniform_solutegradient_phosphate, "r", linestyle = "--", label = "uniform")

ax1[1].set_xlabel("distance to root [cm]")
ax1[1].set_ylabel("concentration [mol/cm3]")

ax1[2].plot(simtimes, cumulative_num_soluteuptake_phosphate, "m", linestyle = "-", label = "num")
ax1[2].plot(simtimes, cumulative_ana_soluteuptake_phosphate, "m", linestyle = "--", label = "ana")
ax1[2].plot(simtimes, cumulative_uniform_soluteuptake_phosphate, "r", linestyle = "--", label = "uniform")

ax1[2].set_xlabel("time [d]")
ax1[2].set_ylabel("cumulative solute uptake [mol/cm]")


figure = plt.gcf() # get current figure

figure.set_size_inches(8, 6)
strFile = "results/compare_fieldcapacity_phosphate_loam.png"
if os.path.isfile(strFile):
   os.remove(strFile)
plt.tight_layout()
plt.savefig(strFile, bbox_inches='tight')
#plt.show()

########################## below this line is the old code ###################









"""



if do_computation:
    # initialise the dumux models for the scenarios
    
    
       
        
    for r in range(1,len(simtimes)):
        

        
        #determine means 
        #for the explicit Euler method of the timesteps
        
        # f_prhiz = Ds_CPlantBox* pow(0.25,13/3)/(0.4**2)*(2*np.pi*r_prhiz)/(np.pi*(r_prhiz**2-r_root**2)) #only have diffusion on the outside for now, assume water content of 0.25, saturated watercontent of 0.4


        

        def mean_watercontent_simp(Phi_root, Phi_soil, r_root, r_prhiz, CC, volumes):
            #this function determines the mean watercontent for a given steady rate parameterisation of the perirhizal zone
            #Phi_root and Phi_soil are the parameters corresponding to the matrix flux potential at r_root and 0.53*r_prhiz, CC is the discretisation
            
            #determine the "real" parameterisation
            Phi_A, Phi_C = peri.determine_mfp_function(Phi_root, Phi_soil, r_prhiz/r_root)
            Phi = lambda s : Phi_A * (s**2 - 2 * np.log(s)) + Phi_C
            
            #determine the water contents
            watercontents = np.array([vg.water_content(vg.fast_imfp[peri.sp](Phi(pos/r_prhiz)),peri.sp) for pos in CC])

            #determine the mean watercontent
            mean_watercontent = np.average(watercontents, weights=CC)
            return mean_watercontent
        

        #compute the analytical approximations for the solute uptake
        #case of dumux no flux outer BC
        Phi_root_nf = vg.fast_mfp[peri.sp](values[wp_num,nf_idx,r,3])
        Phi_outer_nf = Phi_nf(r_prhiz)
        Phi_root_d = vg.fast_mfp[peri.sp](values[wp_num,d_idx,r,3])
        Phi_outer_d = Phi_d(r_prhiz)

        # determine Phi_soil such that the mean watercontent is accurate
        #case nf
        Phi_soil_min = Phi_nf(r_root)
        Phi_soil_max = Phi_outer_nf
        for ind_bis in range(10):
            Phi_soil_current = (Phi_soil_min+Phi_soil_max)/2
            test_watercontent = mean_watercontent_simp(Phi_root_nf, Phi_soil_current, r_root, r_prhiz, CC, volumes)
            if test_watercontent < mean_watercontent_nf:
                Phi_soil_min = Phi_soil_current
            else:
                Phi_soil_max = Phi_soil_current
        Phi_soil_nf = Phi_soil_current
        print("results bisection nf", Phi_nf(r_root), Phi_outer_nf, Phi_soil_nf)

        Phi_A_nf, Phi_C_nf = peri.determine_mfp_function(Phi_root_nf, Phi_soil_nf, r_prhiz/r_root)
        Phi_simp_nf = lambda radius: Phi_A_nf * ((radius/r_prhiz)**2 - 2 * np.log(radius/r_prhiz)) + Phi_C_nf#mfp function depending on radius

"""



