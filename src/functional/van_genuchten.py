#
# Mualem - van Genuchten model, equations from van Genuchten, MT 1980
#
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy import optimize
from scipy import integrate
from scipy import interpolate
import matplotlib.pyplot as plt


def pa2head(pa_, pnref = 1.e5, g = 9.81):
    """ pascal to pressure head, converts a numpy array """
    h = np.zeros(len(pa_))
    for i, p in enumerate(pa_):
        h[i] = (p - pnref) * 100. / 1000. / g
    return h


def head2pa(h_, pnref = 1.e5, g = 9.81):
    """ pressure to pascal, converts a numpy array """
    pa = np.zeros(len(h_))
    for i, h in enumerate(h_):
        pa[i] = pnref + h / 100.*1000.*g
    return pa


class Parameters:
    """ class containing the van genuchten parameters """

    def __init__(self, p):
        self.theta_R = p[0]
        self.theta_S = p[1]
        self.alpha = p[2]  # [1/cm]
        self.alpha_0 = 0.3 # upper bound for alpha, same value as in Perirhizal.py
        self.n = p[3]
        self.m = 1. - 1. / self.n
        self.Ksat = p[4]
        


    def __iter__(self):  # for conversion to list with list(soil)
        return (i for i in [self.theta_R, self.theta_S, self.alpha, self.n, self.Ksat])


def plot_retention_curve(param, label_ = ""):
    """ plots the retention curve """
    y_ = np.logspace(1., 4., 100)
    x_ = water_content(-y_, param)
    plt.plot(x_, y_, label = label_)
    plt.xlabel("water content [1]")
    plt.ylabel("- matric potential [cm]")
    plt.yscale('log')

def plot_hydraulic_conductivity(param, label_ = ""):
    """ plots the matric flux potential"""
    y_ = np.logspace(1., 4., 100)
    x_ = hydraulic_conductivity(-y_, param)
    plt.plot(y_, x_, label = label_)
    plt.ylabel("hydraulic_conductivity [cm/day]")
    plt.xlabel("- matric potential [cm]")
    plt.xscale('log')
    
def plot_matric_flux_potential(param, label_ = ""):
    """ plots the matric flux potential"""
    y_ = np.logspace(1., 4., 100)
    x_ =[ matric_flux_potential(-y__, param) for y__ in y_]
    plt.plot(y_, x_, label = label_)
    plt.ylabel("matric flux potential [cm2/day]")
    plt.xlabel("- matric potential [cm]")
    plt.xscale('log')

def pressure_head(theta, sp):
    """ returns pressure head at a given volumetric water content according to the van genuchten model """
    try:
        if isinstance(theta, (type(list()), type(np.array([])))):
            assert (theta > sp.theta_R).all()
            assert (theta <= sp.theta_S).all()
        else:
            assert theta > sp.theta_R
            assert theta <= sp.theta_S
    except:
        print('theta <= sp.theta_R or theta > sp.theta_S', theta, sp.theta_R, sp.theta_S)
        raise Exception
    theta = np.minimum(theta, sp.theta_S)  # saturated water conent is the maximum
    return -pow(pow((sp.theta_S - sp.theta_R) / (theta - sp.theta_R), (1. / sp.m)) - 1., 1. / sp.n) / sp.alpha


def specific_moisture_storage(h, sp):  # soil water retention function (Cw(h))
    """ returns the specific moisture storage according to the van genuchten model """
#     h = np.minimum(h, np.zeros(h.shape))
#     h = np.maximum(h, np.ones(h.shape) * -30000.)
    C = -sp.alpha * sp.n * np.sign(h) * (1. / sp.n - 1.) * pow(sp.alpha * abs(h), sp.n - 1.) * (sp.theta_R - sp.theta_S) * pow(pow(sp.alpha * abs(h), sp.n) + 1., 1. / sp.n - 2.)
    return C


def water_diffusivity(TH, theta_i, theta_sur, sp):
    """ returns the water diffusivity (Eqn 11) """
    theta = TH * (theta_i - theta_sur) + theta_sur
    Se = (theta - sp.theta_R) / (sp.theta_S - sp.theta_R)
    m = sp.m
    D = (1 - m) * sp.Ksat / (sp.alpha * m * (sp.theta_S - sp.theta_R)) * pow(Se, 0.5 - 1. / m) * (pow(1 - pow(Se, 1. / m), -m) + pow(1 - pow(Se, 1 / m), m) - 2)
    return D


def water_content(h, sp):
    """ returns the volumetric water content [1] at a given matric potential [cm] according to the VanGenuchten model (Eqn 21) """
    try:
        if isinstance(h, (type(list()), type(np.array([])))):
            assert (h <= 0).all()
            assert (h > -np.inf).all()
        else:
            assert h <= 0
            assert h > -np.inf
    except:
        print('water_content, sp out of range', h)
        raise Exception
    return sp.theta_R + (sp.theta_S - sp.theta_R) / pow(1. + pow(sp.alpha * abs(h), sp.n), sp.m)


def effective_saturation(h, sp):
    """ returns the effective saturation [1] at a given matric potential [cm] according to the VanGenuchten model (dimensionless water content, Eqn 2) """
    # h = min(h, 0)  # pressure head is negative, zero the maximum
    theta = water_content(h, sp)
    se = (theta - sp.theta_R) / (sp.theta_S - sp.theta_R)
    return se


def hydraulic_conductivity(h, sp):
    """ returns the hydraulic conductivity [cm/day] at a given matric potential [cm] according to the van genuchten model (Eqn 8) """
    se = effective_saturation(h, sp)
    K = sp.Ksat * (se ** 0.5) * ((1. - pow(1. - pow(se, 1. / sp.m), sp.m)) ** 2)
    return K


def matric_flux_potential(h, sp):
    """ returns the matric flux potential [cm2/day] for a matric potential [cm]"""
    hmin = -16000*(sp.Ksat*sp.alpha/sp.alpha_0) #make integral lower bound independent of van Genuchten parameter set
    K = lambda h: hydraulic_conductivity(h, sp)  # integrand
    MFP, _ = integrate.quad(K, hmin, h)
    return MFP


def matric_potential_mfp(mfp, sp):
    """ returns the matric potential [cm] from the matric flux potential [cm2/day]"""
    hmin = -16000*(sp.Ksat*sp.alpha/sp.alpha_0)  # needed to make hmin larger or else brent did not find a solution
    mfp_ = lambda psi: matric_flux_potential(psi, sp) - mfp
    h = optimize.brentq(mfp_, hmin, 0)
    return h


fast_mfp = {}
""" fast_mfp[sp](h):returns the matric flux potential [cm2/day] for a matric potential [cm], 
    call create_mfp_lookup first, once for each soil parameter @param sp"""

fast_imfp = {}
""" fast_imfp[sp](mfp): returns the matric potential [cm] from the matric flux potential [cm2/day], 
    call create_mfp_lookup first, once for each soil parameter @param sp"""


def create_mfp_lookup(sp, wilting_point = -16000, n = 16001, verbose = True):
    """ initializes the look up tables for soil parameter to use fast_mfp, and fast_imfp """
    if verbose:
        print("initializing mfp look up tables")
    global fast_mfp
    global fast_imfp

    h_ = -np.logspace(np.log10(1.), np.log10(np.abs(wilting_point)), n)
    h_ = h_ + np.ones((n,))

    mfp = np.zeros(h_.shape)
    for i, h in enumerate(h_):
        mfp[i] = matric_flux_potential(h, sp)
    fast_mfp[sp] = interpolate.interp1d(h_, mfp, bounds_error = False, fill_value = (mfp[0], mfp[-1]))  #
#     print("Table")
#     print(h_[0], h_[-1])
#     print(mfp[0], mfp[-1])

    imfp = np.zeros(h_.shape)
    for i, _ in enumerate(mfp):
        imfp[i] = h_[i]
    fast_imfp[sp] = interpolate.interp1d(mfp, imfp, bounds_error = False, fill_value = (imfp[0], imfp[-1]))  #

    if verbose:
        print("done")


# location where lookup tables for the matrix flux potential and its inverse can be saved for all van genuchten parameter
class global_lookup:
    def __init__(self):
        self.global_mfp_red = None
        self.global_imfp = None
        
        self.alpha_0 = 0.3 # upper bound for van Genuchten parameter alpha, same value as in van_genuchten.py
    
    def test_init(self):
        bool_initialized = False
        if self.global_mfp_red and self.global_imfp:
            bool_initialized = True
        return bool_initialized
        
    def open_mfp_global_lookup(self, filename: str):
        """ loads lookup tables for all van Genuchten parameters to use global_mfp, global_imfp """
        npzfile = np.load(filename + ".npz")
        mfp_values, imfp_values = npzfile["mfp_values"], npzfile["imfp_values"] #mfp values and the inverse
        h_, vg_m_, mfp_simp_ = npzfile["h_"], npzfile["vg_m_"], npzfile["mfp_simp_"] # pressure head, van-Genuchten parameter m, mfp_simp = alpha/(alpha_0 K_sat) mfp
        self.global_mfp_red = RegularGridInterpolator((h_, vg_m_), mfp_values)  # method = "nearest" fill_value = None , bounds_error=False
        self.global_imfp = RegularGridInterpolator((mfp_simp_, vg_m_), imfp_values)  # method = "nearest" fill_value = None , bounds_error=False
    
        
    def create_mfp_global_lookup(self, filename: str, verbose = True):
        """ creates lookup tables for all van Genuchten parameters to use global_mfp, global_imfp """
        if verbose:
            print("initializing general mfp look up tables")
            
        h_int = [-15000.0*1.0, -0.1*0.01] # the factor 0.01 stems from differences in alpha as here alpha/alpha0*h is inputed, assume 0.01<alpha/alpha0<=1
        vg_m_int = [0.01,0.99]
        mfp_simp_int = [1.0e-12, 500]
        
        h_n = 200
        vg_m_n = 100
        mfp_simp_n = 200
        
        h_ = -np.logspace(np.log10(abs(h_int[1])), np.log10(abs(h_int[0])), h_n)
        vg_m_ = np.logspace(np.log10(vg_m_int[0]), np.log10(vg_m_int[1]), vg_m_n)
        mfp_simp_ = np.logspace(np.log10(mfp_simp_int[0]), np.log10(mfp_simp_int[1]), mfp_simp_n)
        
        mfp_values = np.zeros((h_n, vg_m_n))
        imfp_values = np.zeros((mfp_simp_n, vg_m_n))
        
        for i, vg_m in enumerate(vg_m_):
            # create a dummy van Genuchten parameter set
            sp_dummy = Parameters([0.1,0.4,self.alpha_0,1./(1.-vg_m),1.])
            max_mfp = sp_dummy.alpha/(sp_dummy.Ksat*self.alpha_0)*matric_flux_potential(-0.1, sp_dummy)
            for j, h in enumerate(h_):
                mfp_values[j, i] = sp_dummy.alpha/(sp_dummy.Ksat*self.alpha_0)*matric_flux_potential(h, sp_dummy)#sp_dummy.alpha/(sp_dummy.Ksat*self.alpha_0)*matric_flux_potential(h, sp_dummy)
            for k, mfp_simp in enumerate(mfp_simp_):
                if  max_mfp <= mfp_simp:
                    imfp_values[k, i] = -0.1
                else:
                    imfp_values[k, i] = matric_potential_mfp(sp_dummy.Ksat*self.alpha_0/sp_dummy.alpha*mfp_simp, sp_dummy)
        self.global_mfp_red = RegularGridInterpolator((h_, vg_m_), mfp_values)  # method = "nearest" fill_value = None , bounds_error=False
        self.global_imfp = RegularGridInterpolator((mfp_simp_, vg_m_), imfp_values)
        
        np.savez(filename, mfp_values=mfp_values, imfp_values=imfp_values, vg_m_=vg_m_, h_=h_, mfp_simp_=mfp_simp_)
        
        if verbose:
            print("done")
            
    
    def global_mfp(self, h_, vg_parameters_):
        """ 
        This method returns the mfp for arbitrary van genuchten parameters
        h_             : array of size n_inputs containing the water potential in cm
        vg_parameters_ : array of size (n_inputs,5) containing the 5 van Genuchten parameters in each line. 
        A single van Genuchten parameter set (array size [1,5]) is also allowed. In that case h_ is a single number
        """
        
        #TODO: test all the functions in here and compare them to the standalone ones
        # that is a good opporunity to give  atutorial on them
        
        if not self.global_mfp_red:
            print("Error in file van_genuchten.py, the lookup table global_mfp needs to be constructed before using the method global_mfp.")
        
        #different_vg = False # are there different van Genuchten parameters?
        # print("h_", h_)
        # print("h interval", np.min(h_), np.max(h_), np.min(vg_parameters_[0,2]/self.alpha_0*h_), np.max(vg_parameters_[0,2]/self.alpha_0*h_[:])) 
        # print("m interval",  1-1/vg_parameters_[0,3], vg_parameters_[0,3]) 
        if np.size(vg_parameters_,axis = 0)==1:
            #print("Something happened I guess", vg_parameters_[0,2],vg_parameters_[0,3], 1-1/vg_parameters_[0,3],vg_parameters_[0,4])
            #different_vg = False
            #mfp_func = lambda i: vg_parameters_[0,4]*self.alpha_0/vg_parameters_[0,2]*self.global_mfp_red((h_[i],1-1/vg_parameters_[0,3])) #Ksat * alpha_0/alpha *mfp_red
            print("abc",vg_parameters_[0,2]/self.alpha_0,h_[0],1-1/vg_parameters_[0,3])
            mfp = np.array(vg_parameters_[0,4]*self.alpha_0/vg_parameters_[0,2]*self.global_mfp_red((vg_parameters_[0,2]/self.alpha_0*h_[0],1-1/vg_parameters_[0,3])))
            # print("Something happened I guess", h_[1],mfp[1], vg_parameters_[0,4]*self.alpha_0/vg_parameters_[0,2]*self.global_mfp_red(([vg_parameters_[0,2]/self.alpha_0*h_[1]],1-1/vg_parameters_[0,3])), matric_flux_potential(h_[1], Parameters(vg_parameters_[0,:])))
        else:
            assert len(h_) == np.size(vg_parameters_,0), "h_ and vg_parameters_ must have the same length"
            #mfp_func = lambda i: vg_parameters_[i,4]*self.alpha_0/vg_parameters_[i,2]*self.global_mfp_red((h_[i],1-1/vg_parameters_[i,3]))
            mfp = np.array(vg_parameters_[:,4]*self.alpha_0/vg_parameters_[:,2]*self.global_mfp_red((vg_parameters_[:,2]/self.alpha_0*h_[:],1-1/vg_parameters_[:,3])))
        
        #n_inputs = len(h_)
        #mfp = np.zeros(n_inputs)
        #mfp = np.array([mfp_func(i) for i in range(n_inputs)])
        # print("outputs?", h_[1:9], mfp[1:9])
        return mfp
    
    def global_imfp_(self, mfp_, vg_parameters_):
        """ 
        This method returns the mfp for arbitrary van genuchten parameters
        mfp_           : array of size n_inputs containing the matrix flux potential in cm2/d
        vg_parameters_ : array of size (n_inputs,5) containing the 5 van Genuchten parameters in each line. 
        A single van Genuchten parameter set (array size [1,5]) is also allowed.
        """
        
        if not self.global_imfp:
            print("Error in file van_genuchten.py, the lookup table global_imfp needs to be constructed before using the method global_imfp.")
        
        #multiple_vg = False # are there multiple van Genuchten parameters?
        if np.size(vg_parameters_, axis = 0)==1:
            #multiple_vg = False
            # imfp_func = lambda i: self.global_imfp((vg_parameters_[0,2]/(self.alpha_0*vg_parameters_[0,4])*mfp_[i],1-1/vg_parameters_[0,3])) #mfp_red_inv(alpha/(alpha_0 * Ksat) * mfp)
            imfp = self.global_imfp((vg_parameters_[0,2]/(self.alpha_0*vg_parameters_[0,4])*mfp_[:],1-1/vg_parameters_[0,3])) #mfp_red_inv(alpha/(alpha_0 * Ksat) * mfp)
        else:
            assert len(mfp_) == np.size(vg_parameters_,axis = 0), "h_ and vg_parameters_ must have the same length"
            #imfp_func = lambda i: self.global_imfp((vg_parameters_[i,2]/(self.alpha_0*vg_parameters_[i,4])*mfp_[i],1-1/vg_parameters_[i,3]))
            imfp = self.global_imfp((vg_parameters_[:,2]/(self.alpha_0*vg_parameters_[:,4])*mfp_[:],1-1/vg_parameters_[:,3]))
        
        n_inputs = len(mfp_)
        #imfp = np.zeros(n_inputs)
        # a,b = vg_parameters_[0,2]/(alpha_0*vg_parameters_[0,4])*mfp_[0],1-1/vg_parameters_[0,3]
        # print("mfp",mfp_[0], vg_parameters_, a,b)
        # print("imfp_func(i)",self.global_imfp((a,b)))
        # print("imfp_func(i)",imfp_func(0))
        # imfp = np.array([imfp_func(i) for i in range(n_inputs)])
        return imfp
        
    def water_content_(self, h_, vg_parameters_):
        """ 
        This method returns the watercontent for differing van Genuchten parametersets
        h_             : array of size n_inputs containing the water potential in cm
        vg_parameters_ : array of size (n_inputs,5) containing the 5 van Genuchten parameters in each line. 
        A single van Genuchten parameter set (array size [5]) is also allowed.
        """
        
        h_ = np.clip(h_,-np.inf,-0.0)
        
        multiple_vg = False # are there multiple van Genuchten parameters?
        if np.size(vg_parameters_, axis = 0)==5:
            multiple_vg = False
            watercontent_func = lambda i: vg_parameters_[0] + (vg_parameters_[1] - vg_parameters_[0]) / pow(1. + pow(vg_parameters_[2] * abs(h_[i]), vg_parameters_[3]), 1-1/vg_parameters_[3]) # theta_R + (theta_S - theta_R) / (pow(1+pow(alpha*h,n),m)
        else:
            assert len(h_) == np.size(vg_parameters_,axis=0), "h_ and vg_parameters_ must have the same length"
            watercontent_func = lambda i: vg_parameters_[i,0] + (vg_parameters_[i,1] - vg_parameters_[i,0]) / pow(1. + pow(vg_parameters_[i,2] * abs(h_[i]), vg_parameters_[i,3]), 1-1/vg_parameters_[i,3]) # theta_R + (theta_S - theta_R) / (pow(1+pow(alpha*h,n),m)
       
        n_inputs = len(h_)
        water_content_ = np.array([watercontent_func(i) for i in range(n_inputs)])
        return water_content_ 
    
    def pressure_head_(self, wc_, vg_parameters_):
        """ 
        This method returns the watercontent for differing van Genuchten parametersets
        wc_             : array of size n_inputs containing the water content in cm3/cm3
        vg_parameters_ : array of size (n_inputs,5) containing the 5 van Genuchten parameters in each line. 
        A single van Genuchten parameter set (array size [5]) is also allowed.
        """
        if not hasattr(wc_, "__len__"):
            wc_ = [wc_]
        multiple_vg = False # are there multiple van Genuchten parameters?
        if np.size(vg_parameters_)==5:
            multiple_vg = False
            wc_ = np.clip(wc_, vg_parameters_[0], vg_parameters_[1])
            print("wc_[i] - vg_parameters_[0]",wc_[0] , vg_parameters_[0])
            pressure_head_func = lambda i: -pow(pow((vg_parameters_[1] - vg_parameters_[0]) / (wc_[i] - vg_parameters_[0]), 1 / (1. - 1/vg_parameters_[3])) - 1., 1. / vg_parameters_[3]) / vg_parameters_[2] # -pow(pow((theta_S - theta_R) / (theta - theta_R), (1. / m)) - 1., 1. / n) / alpha; 1-n = (1. / m)
        else:
            assert len(wc_) == size(vg_parameters_,0), "wc_ and vg_parameters_ must have the same length"
            wc_ = np.clip(wc_, vg_parameters_[:,0], vg_parameters_[:,1])
            pressure_head_func = lambda i: -pow(pow((vg_parameters_[i,1] - vg_parameters_[i,0]) / (wc_[i] - vg_parameters_[i,0]), 1 / (1. - 1/vg_parameters_[i,3])) - 1., 1. / vg_parameters_[i,3]) / vg_parameters_[i,2] # -pow(pow((theta_S - theta_R) / (theta - theta_R), (1. / m)) - 1., 1. / n) / alpha; 1-n = (1. / m)
       
        n_inputs = len(wc_)
        pressure_head_ = np.array([pressure_head_func(i) for i in range(n_inputs)])
        return pressure_head_


# fast_specific_moisture_storage = {}
# fast_water_content = {}
# fast_hydraulic_conductivity = {}
#
#
# def create_lookups(sp, wilting_point=-15000, n=15001):
#     """ good luck with that..."""
#     global fast_specific_moisture_storage
#     global fast_water_content
#     global fast_hydraulic_conductivity
#
#     h_ = -np.logspace(np.log10(1.), np.log10(np.abs(wilting_point)), n)
#     h_ = h_ + np.ones((n,))
#     print("Creating Van Genuchten Look Up Tables")
#     print("Table")
#     print(h_[0], h_[-1])
#
#     sms = np.zeros(h_.shape)
#     theta = np.zeros(h_.shape)
#     k = np.zeros(h_.shape)
#     for i, h in enumerate(h_):
#         sms[i] = specific_moisture_storage(h, sp)
#         theta[i] = water_content(h, sp)
#         k[i] = water_content(h, sp)
#     fast_specific_moisture_storage[sp] = interpolate.interp1d(h_, sms, bounds_error=False, fill_value=(sms[0], sms[-1]))
#     fast_water_content[sp] = interpolate.interp1d(h_, theta, bounds_error=False, fill_value=(theta[0], theta[-1]))  #
#     fast_hydraulic_conductivity[sp] = interpolate.interp1d(h_, k, bounds_error=False, fill_value=(k[0], k[-1]))  #
#     input()

