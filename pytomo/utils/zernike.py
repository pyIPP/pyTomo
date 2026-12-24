"""
Module defining the Zernike polynomials
"""

import numpy as np
#from pyoptools.misc.Poly2D import *

def polar_array(Rmax=1.,DS=0.1, pr=1.):
    """Return radius and angle arrays for a square grid.

    Rmax sets the grid extent, DS the spacing and pr the normalization radius.
    """

    X,Y= np.mgrid[-Rmax:Rmax+DS:DS,-Rmax:Rmax+DS:DS]/pr
    r = np.sqrt(X**2+Y**2)
    th= np.arccos(X/r).T
    th= np.where(th<2*np.pi,th,0)
    th= np.where(X<0,2*np.pi-th,th)
    return r,th



#plot(vrnm(50,0,linspace(0,1,1000))
     
     
def rnm(n,m, rho):
    """Evaluate the radial Zernike polynomial of order n and azimuthal index m on rho.

    Return zeros when n and |m| have different parity.
    """
    m = abs(m)
    if (np.mod(n-m, 2) == 1):
        return rho*0.0
    
    def Un(x,n):
        t = np.arccos(x)
        t[abs(t)<1e-6] = 1e-6
        return np.sin((n+1)*t)/np.sin(t)
    
    N = 2*n+1
    

    
    Rmn = np.zeros_like(rho)
    
    for k in range(N):
        Rmn +=  Un( rho*np.cos(2*np.pi/N*k),n)* np.cos(2*np.pi/N*m*k)
    Rmn/= N
    
    return Rmn











def zernike(n,m,rho,theta,N):
    """Evaluate the normalized real Zernike mode at rho and theta by interpolation.

    Positive m uses cosine and negative m uses sine. The N argument is unused.
    Interpolation clamps coordinates to the sampled radial and angular ranges.
    """

    
    rho_ = np.linspace(0,1,100)
    theta_ = np.linspace(-np.pi,np.pi,40)
    

    NC=np.sqrt(2*(n+1))
    Rnm=rnm(n,m,rho_)*NC

        
    if m>0:
        Zmn_t = np.cos(m*theta_)
    elif m<0:
        Zmn_t = np.sin(m*theta_)
    else:
        Zmn_t = np.sqrt(0.5)*np.ones_like(theta_)

    #trick to speed up the computation
    Zmn = np.interp(rho,rho_,Rnm)*np.interp(theta,theta_,Zmn_t)

        
    return Zmn





from scipy.special import jn, jn_zeros

def bessel(n,m,rho,theta,N):
    #http://www.cl.cam.ac.uk/~jrh13/papers/bessel.pdf!!!!
    #large numerical errors!

    #faster version
    rho_ = np.linspace(0,1,100)
    theta_ = np.linspace(-np.pi,np.pi,40)

    if m>0:
        Bmn_r = jn(m,rho_*jn_zeros(m,n+1)[-1])
        Bmn_t = np.cos(m*theta_)
    elif m<0:
        Bmn_r = jn(-m,rho_*jn_zeros(-m,n+1)[-1])
        Bmn_t = np.sin(m*theta_)
    else:
        Bmn_r = jn(m,rho_*jn_zeros(m,n+1)[-1])
        Bmn_t = np.ones_like(theta_)


    Bmn = np.interp(rho,rho_,Bmn_r)*np.interp(theta,theta_,Bmn_t)

    

    return Bmn


def polynom(n,m,rho,theta,N):

        
    if n > 0:
        coeff = np.exp(-rho**2*n)
    else :
        coeff = np.ones_like(rho)
        
    if m > 0:
        coeff*= rho**abs(m)*np.cos(m*theta)
    elif m < 0:
        coeff*= rho**abs(m)*np.sin(m*theta)

    
    coeff[rho>0.96*min(1,rho.max())] *= 0#exp(-rho[rho>1]*20)

    return coeff





        
#from matplotlib.pyplot import *

if __name__ == "__main__":
    r,th = polar_array()
    b = bessel(3,-3,r,th)
    pcolor(b)
    show()
